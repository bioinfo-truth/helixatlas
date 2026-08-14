"""Atomic deterministic sphere observation store encoder, decoder, and validator."""

from __future__ import annotations

import base64
import gzip
import hashlib
import json
import os
import shutil
import uuid
from collections.abc import Iterator
from pathlib import Path
from typing import Any, BinaryIO

from .codec import decode_sequence, encode_sequence, walk_segments
from .errors import IntegrityError, SphereFlowError, ValidationError
from .fastq import FastqRecord, iter_pairs, read_identity
from .schema import IMPLEMENTATION_VERSION, LIBRARY_ORIENTATIONS, STORE_SCHEMA, validate_k

OBSERVATIONS = "observations.jsonl.gz"
MANIFEST = "manifest.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _digest_field(digest: Any, value: str | int) -> None:
    encoded = str(value).encode("ascii") if isinstance(value, int) else value.encode("ascii")
    digest.update(len(encoded).to_bytes(8, "big"))
    digest.update(encoded)


def _update_semantic_digest(digest: Any, ordinal: int, pair_id: str, mates: tuple[FastqRecord, FastqRecord]) -> None:
    _digest_field(digest, ordinal)
    _digest_field(digest, pair_id)
    for mate in mates:
        for value in (mate.header, mate.sequence, mate.plus, mate.quality):
            _digest_field(digest, value)


def _encode_mate(record: FastqRecord, k: int) -> dict[str, Any]:
    return {
        "header": record.header,
        "sequence": encode_sequence(record.sequence),
        "plus": record.plus,
        "quality": base64.b64encode(record.quality.encode("ascii")).decode("ascii"),
        "walk_segments": walk_segments(record.sequence, k),
    }


def _decode_mate(payload: dict[str, Any], k: int) -> FastqRecord:
    try:
        header = payload["header"]
        sequence = decode_sequence(payload["sequence"])
        plus = payload["plus"]
        quality = base64.b64decode(payload["quality"], validate=True).decode("ascii")
        segments = payload["walk_segments"]
    except (KeyError, TypeError, ValueError, UnicodeError) as error:
        raise IntegrityError("invalid observation mate payload") from error
    if not isinstance(header, str) or not header.startswith("@") or not isinstance(plus, str) or not plus.startswith("+"):
        raise IntegrityError("invalid stored FASTQ header or plus line")
    if len(sequence) != len(quality) or any(ord(char) < 33 or ord(char) > 126 for char in quality):
        raise IntegrityError("invalid stored FASTQ quality")
    if segments != walk_segments(sequence, k):
        raise IntegrityError("stored walk coordinates do not match sequence")
    return FastqRecord(header, sequence, plus, quality)


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def _deterministic_gzip(path: Path) -> tuple[BinaryIO, gzip.GzipFile]:
    raw = path.open("wb")
    return raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6)


def _temporary_target(target: Path) -> Path:
    if target.exists():
        raise ValidationError(f"output already exists: {target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    return target.parent / f".{target.name}.tmp-{uuid.uuid4().hex}"


def encode_fastq(
    r1: str | Path,
    r2: str | Path,
    output: str | Path,
    *,
    k: int = 31,
    library_orientation: str = "unknown",
    insert_min: int | None = None,
    insert_max: int | None = None,
    insert_mean: float | None = None,
    max_pairs: int | None = None,
) -> dict[str, Any]:
    validate_k(k)
    if library_orientation not in LIBRARY_ORIENTATIONS:
        raise ValidationError(f"unsupported library orientation: {library_orientation}")
    values = (insert_min, insert_max, insert_mean)
    if any(value is not None and value < 0 for value in values):
        raise ValidationError("insert constraints cannot be negative")
    if insert_min is not None and insert_max is not None and insert_min > insert_max:
        raise ValidationError("insert_min cannot exceed insert_max")
    r1_path, r2_path, target = Path(r1), Path(r2), Path(output)
    temp = _temporary_target(target)
    count = 0
    semantic = hashlib.sha256()
    try:
        temp.mkdir()
        raw, compressed = _deterministic_gzip(temp / OBSERVATIONS)
        try:
            with raw, compressed:
                for ordinal, pair_id, first, second in iter_pairs(r1_path, r2_path, max_pairs):
                    row = {
                        "ordinal": ordinal,
                        "pair_id": pair_id,
                        "multiplicity": 1,
                        "r1": _encode_mate(first, k),
                        "r2": _encode_mate(second, k),
                    }
                    compressed.write(
                        (json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")
                    )
                    _update_semantic_digest(semantic, ordinal, pair_id, (first, second))
                    count += 1
        except (OSError, UnicodeError, json.JSONDecodeError) as error:
            raise ValidationError(f"cannot encode FASTQ: {error}") from error
        if count == 0:
            raise ValidationError("paired FASTQ input contains no records")
        payload = temp / OBSERVATIONS
        manifest = {
            "schema": STORE_SCHEMA,
            "implementation_version": IMPLEMENTATION_VERSION,
            "status": "complete",
            "k": k,
            "pair_count": count,
            "selection": {"method": "prefix" if max_pairs is not None else "all", "max_pairs": max_pairs},
            "pair_constraint": {
                "library_orientation": library_orientation,
                "insert_min": insert_min,
                "insert_max": insert_max,
                "insert_mean": insert_mean,
                "provenance": "declared" if library_orientation != "unknown" or any(v is not None for v in values) else "unknown",
            },
            "sources": {
                "r1": {"path": str(r1_path), "bytes": r1_path.stat().st_size, "sha256": sha256(r1_path)},
                "r2": {"path": str(r2_path), "bytes": r2_path.stat().st_size, "sha256": sha256(r2_path)},
            },
            "payload": {"path": OBSERVATIONS, "bytes": payload.stat().st_size, "sha256": sha256(payload)},
            "semantic_sha256": semantic.hexdigest(),
        }
        _write_json(temp / MANIFEST, manifest)
        os.replace(temp, target)
        return manifest
    except Exception:
        if temp.exists():
            shutil.rmtree(temp)
        raise


def _load_manifest(store: Path) -> dict[str, Any]:
    try:
        manifest = json.loads((store / MANIFEST).read_text())
    except (OSError, json.JSONDecodeError) as error:
        raise IntegrityError(f"cannot load store manifest: {error}") from error
    if manifest.get("schema") != STORE_SCHEMA or manifest.get("status") != "complete":
        raise IntegrityError("unsupported or incomplete sphere observation store")
    try:
        validate_k(manifest["k"])
    except (KeyError, ValueError) as error:
        raise IntegrityError("invalid store k") from error
    return manifest


def iter_observations(store: str | Path) -> Iterator[dict[str, Any]]:
    root = Path(store)
    manifest = _load_manifest(root)
    payload = root / OBSERVATIONS
    if sha256(payload) != manifest.get("payload", {}).get("sha256"):
        raise IntegrityError("observation payload checksum mismatch")
    try:
        with gzip.open(payload, "rt", encoding="ascii", newline="") as handle:
            for line_number, line in enumerate(handle, 1):
                try:
                    row = json.loads(line)
                except json.JSONDecodeError as error:
                    raise IntegrityError(f"invalid observation JSON at line {line_number}") from error
                yield row
    except (OSError, EOFError, UnicodeError) as error:
        raise IntegrityError(f"cannot read observation payload: {error}") from error


def _validated_observation(
    row: dict[str, Any], expected: int, k: int
) -> tuple[str, FastqRecord, FastqRecord]:
    try:
        if row["ordinal"] != expected or row["multiplicity"] != 1 or not isinstance(row["pair_id"], str):
            raise IntegrityError(f"invalid observation identity at ordinal {expected}")
        first, second = _decode_mate(row["r1"], k), _decode_mate(row["r2"], k)
        first_id, first_mate = read_identity(first.header)
        second_id, second_mate = read_identity(second.header)
        if first_id != row["pair_id"] or second_id != row["pair_id"]:
            raise IntegrityError(f"pair identity mismatch at ordinal {expected}")
        if first_mate not in (None, "1") or second_mate not in (None, "2"):
            raise IntegrityError(f"mate identity mismatch at ordinal {expected}")
    except (KeyError, TypeError) as error:
        raise IntegrityError(f"invalid observation at ordinal {expected}") from error
    return row["pair_id"], first, second


def validate_store(store: str | Path) -> dict[str, Any]:
    root = Path(store)
    manifest = _load_manifest(root)
    k = manifest["k"]
    semantic = hashlib.sha256()
    count = 0
    for expected, row in enumerate(iter_observations(root)):
        pair_id, first, second = _validated_observation(row, expected, k)
        _update_semantic_digest(semantic, expected, pair_id, (first, second))
        count += 1
    if count != manifest.get("pair_count") or semantic.hexdigest() != manifest.get("semantic_sha256"):
        raise IntegrityError("store record count or semantic digest mismatch")
    return {
        "valid": True,
        "schema": STORE_SCHEMA,
        "k": k,
        "pair_count": count,
        "semantic_sha256": semantic.hexdigest(),
    }


def _output_handle(path: Path, compressed_output: bool):
    if compressed_output:
        raw, compressed = _deterministic_gzip(path)
        return raw, compressed
    handle = path.open("wb")
    return handle, handle


def decode_store(store: str | Path, r1: str | Path, r2: str | Path) -> dict[str, Any]:
    root, out1, out2 = Path(store), Path(r1), Path(r2)
    if out1.resolve() == out2.resolve():
        raise ValidationError("decoded R1 and R2 targets must differ")
    for path in (out1, out2):
        if path.exists():
            raise ValidationError(f"output already exists: {path}")
        path.parent.mkdir(parents=True, exist_ok=True)
    temp1 = out1.parent / f".{out1.name}.tmp-{uuid.uuid4().hex}"
    temp2 = out2.parent / f".{out2.name}.tmp-{uuid.uuid4().hex}"
    manifest = _load_manifest(root)
    count = 0
    semantic = hashlib.sha256()
    try:
        raw1, writer1 = _output_handle(temp1, out1.suffix == ".gz")
        raw2, writer2 = _output_handle(temp2, out2.suffix == ".gz")
        with raw1, raw2, writer1, writer2:
            for expected, row in enumerate(iter_observations(root)):
                pair_id, first, second = _validated_observation(row, expected, manifest["k"])
                writer1.write((f"{first.header}\n{first.sequence}\n{first.plus}\n{first.quality}\n").encode("ascii"))
                writer2.write((f"{second.header}\n{second.sequence}\n{second.plus}\n{second.quality}\n").encode("ascii"))
                _update_semantic_digest(semantic, expected, pair_id, (first, second))
                count += 1
        if count != manifest.get("pair_count") or semantic.hexdigest() != manifest.get("semantic_sha256"):
            raise IntegrityError("decoded record count or semantic digest mismatch")
        os.replace(temp1, out1)
        os.replace(temp2, out2)
        return {"pair_count": count, "r1": str(out1), "r2": str(out2)}
    except Exception:
        for path in (temp1, temp2):
            if path.exists():
                path.unlink()
        # These targets did not exist on entry and can only be partial products
        # published by this invocation.
        if out1.exists() and not out2.exists():
            out1.unlink()
        raise
