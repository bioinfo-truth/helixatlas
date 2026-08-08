"""Frozen production caller and strict paired-FASTQ boundary validation."""

from __future__ import annotations

import gzip
import hashlib
import json
from collections.abc import Iterator
from pathlib import Path
from typing import Any, TextIO

import numpy as np
from numba import njit


RELEASE_VERSION = "1.0.0"
SCHEMA_VERSION = "1.0"
CALLER_ID = "sparse_o8_t8_c050"
MARKER_K = 31
READ_LENGTH = 150
PACKAGE_DATA = Path(__file__).with_name("data")
DEFAULT_MARKER_DATABASE = PACKAGE_DATA / "marker_database.json.gz"
DEFAULT_RELEASE_SPEC = PACKAGE_DATA / "release_spec.json"


class InputValidationError(ValueError):
    """The FASTQ pair is malformed and no scientific result can be emitted."""


class ReleaseIntegrityError(RuntimeError):
    """A frozen release artifact is missing, changed, or internally inconsistent."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _open_text(path: Path) -> TextIO:
    with path.open("rb") as probe:
        compressed = probe.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt", encoding="ascii", newline="") if compressed else path.open(
        "rt", encoding="ascii", newline=""
    )


def _read_record(handle: TextIO, path: Path, record_number: int) -> tuple[str, str] | None:
    lines = [handle.readline() for _ in range(4)]
    if not lines[0]:
        if any(lines[1:]):
            raise InputValidationError(f"{path}: trailing data after FASTQ EOF")
        return None
    if not all(lines):
        raise InputValidationError(f"{path}: truncated FASTQ record {record_number}")
    header, sequence, plus, quality = (value.rstrip("\r\n") for value in lines)
    if not header.startswith("@") or not plus.startswith("+"):
        raise InputValidationError(f"{path}: malformed FASTQ record {record_number}")
    if not sequence or len(sequence) != len(quality):
        raise InputValidationError(
            f"{path}: sequence/quality length mismatch at record {record_number}"
        )
    try:
        sequence.encode("ascii")
        quality.encode("ascii")
    except UnicodeEncodeError as error:
        raise InputValidationError(
            f"{path}: non-ASCII FASTQ content at record {record_number}"
        ) from error
    if any(ord(value) < 33 or ord(value) > 126 for value in quality):
        raise InputValidationError(
            f"{path}: invalid FASTQ quality character at record {record_number}"
        )
    invalid = set(sequence.upper()) - set("ACGTN")
    if invalid:
        raise InputValidationError(
            f"{path}: invalid bases {''.join(sorted(invalid))} at record {record_number}"
        )
    return header, sequence.upper()


def _read_identity(header: str) -> tuple[str, str | None]:
    fields = header[1:].split()
    token = fields[0]
    whitespace_mate = fields[1][0] if len(fields) > 1 and len(fields[1]) > 1 and fields[1][0] in "12" and fields[1][1] == ":" else None
    if token.endswith("/1"):
        return token[:-2], "1" if whitespace_mate in (None, "1") else "invalid"
    if token.endswith("/2"):
        return token[:-2], "2" if whitespace_mate in (None, "2") else "invalid"
    return token, whitespace_mate


def _iter_fastq_pairs(
    r1_path: Path, r2_path: Path, batch_size: int = 4096
) -> Iterator[list[tuple[str, str]]]:
    with _open_text(r1_path) as left, _open_text(r2_path) as right:
        batch: list[tuple[str, str]] = []
        record_number = 1
        while True:
            first = _read_record(left, r1_path, record_number)
            second = _read_record(right, r2_path, record_number)
            if first is None and second is None:
                break
            if first is None or second is None:
                raise InputValidationError(
                    f"R1/R2 record count mismatch at record {record_number}"
                )
            first_id, first_mate = _read_identity(first[0])
            second_id, second_mate = _read_identity(second[0])
            if first_id != second_id:
                raise InputValidationError(
                    f"R1/R2 read identifiers differ at record {record_number}"
                )
            if first_mate not in (None, "1") or second_mate not in (None, "2"):
                raise InputValidationError(
                    f"R1/R2 mate suffixes are invalid at record {record_number}"
                )
            batch.append((first[1], second[1]))
            if len(batch) >= batch_size:
                yield batch
                batch = []
            record_number += 1
        if batch:
            yield batch


_BASE_CODES = np.full(256, 255, dtype=np.uint8)
for _base, _code in ((ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3)):
    _BASE_CODES[_base] = _code


@njit(cache=True)
def _canonical_codes_and_positions(data: np.ndarray, kmer: int):
    possible = max(0, len(data) - kmer + 1)
    codes = np.empty(possible, dtype=np.uint64)
    positions = np.empty(possible, dtype=np.int64)
    mask = (np.uint64(1) << np.uint64(2 * kmer)) - np.uint64(1)
    high_shift = np.uint64(2 * (kmer - 1))
    forward = np.uint64(0)
    reverse = np.uint64(0)
    valid = 0
    used = 0
    for index in range(len(data)):
        base = _BASE_CODES[data[index]]
        if base > 3:
            forward = np.uint64(0)
            reverse = np.uint64(0)
            valid = 0
            continue
        value = np.uint64(base)
        forward = ((forward << np.uint64(2)) | value) & mask
        reverse = (reverse >> np.uint64(2)) | ((np.uint64(3) - value) << high_shift)
        valid += 1
        if valid >= kmer:
            codes[used] = forward if forward <= reverse else reverse
            positions[used] = index - kmer + 1
            used += 1
    return codes[:used], positions[:used]


def _marker_index(database: dict[str, Any]):
    rows: list[tuple[int, int, int]] = []
    anchor_keys: list[tuple[str, str]] = []
    for label in sorted(database["signatures"]):
        for anchor in database["signatures"][label]:
            anchor_index = len(anchor_keys)
            anchor_keys.append((label, anchor["anchor_id"]))
            rows.extend(
                (int(marker["code"]), anchor_index, int(marker["island_index"]))
                for marker in anchor["markers"]
            )
    rows.sort()
    codes = np.asarray([row[0] for row in rows], dtype=np.uint64)
    if len(np.unique(codes)) != len(codes):
        raise ReleaseIntegrityError("marker codes are not uniquely assigned")
    return (
        codes,
        np.asarray([row[1] for row in rows], dtype=np.int32),
        np.asarray([row[2] for row in rows], dtype=np.int16),
        anchor_keys,
    )


def _scan_pairs(
    pairs: list[tuple[str, str]],
    marker_codes: np.ndarray,
    marker_anchor: np.ndarray,
    marker_island: np.ndarray,
    anchor_count: int,
) -> np.ndarray:
    if not pairs:
        return np.zeros(anchor_count, dtype=np.int64)
    segment_length = 2 * READ_LENGTH + 2
    sequence = "".join(r1 + "N" + r2 + "N" for r1, r2 in pairs)
    data = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
    codes, positions = _canonical_codes_and_positions(data, MARKER_K)
    indexes = np.searchsorted(marker_codes, codes)
    valid = indexes < len(marker_codes)
    matched = valid.copy()
    matched[valid] = marker_codes[indexes[valid]] == codes[valid]
    if not matched.any():
        return np.zeros(anchor_count, dtype=np.int64)
    marker_indexes = indexes[matched]
    pair_indexes = positions[matched] // segment_length
    group = pair_indexes * anchor_count + marker_anchor[marker_indexes]
    island_base = int(marker_island.max()) + 1
    distinct = np.unique(group * island_base + marker_island[marker_indexes])
    groups, island_counts = np.unique(distinct // island_base, return_counts=True)
    supported = groups[island_counts >= 2] % anchor_count
    return np.bincount(supported, minlength=anchor_count).astype(np.int64)


def _evidence_metrics(values: np.ndarray) -> dict[str, int | float | None]:
    positive = values[values > 0]
    total = int(values.sum())
    occupied = int(len(positive))
    return {
        "anchors_with_any_phased_fragment": occupied,
        "anchors_with_repeated_support": int((values >= 2).sum()),
        "total_phased_fragments": total,
        "maximum_single_anchor_fraction": float(positive.max() / total) if total else None,
        "effective_anchor_count": float(total * total / np.square(positive).sum()) if total else 0.0,
        "occupied_anchor_bandwidth_cv": float(np.std(positive) / np.mean(positive)) if occupied else None,
        "median_occupied_anchor_support": float(np.median(positive)) if occupied else 0.0,
    }


def _raw_calls(evidence: dict[str, dict[str, int | float | None]], caller: dict) -> list[str]:
    output = []
    for label in sorted(evidence):
        metrics = evidence[label]
        concentration = metrics["maximum_single_anchor_fraction"]
        if (
            metrics["anchors_with_any_phased_fragment"] >= caller["minimum_occupied_anchors"]
            and metrics["total_phased_fragments"] >= caller["minimum_total_phased_fragments"]
            and concentration is not None
            and concentration <= caller["maximum_single_anchor_fraction"]
        ):
            output.append(label)
    return output


def _load_json(path: Path) -> dict[str, Any]:
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as error:
        raise ReleaseIntegrityError(f"cannot load release artifact {path}: {error}") from error


def _load_database(path: Path) -> dict[str, Any]:
    try:
        with gzip.open(path, "rt") as handle:
            return json.load(handle)
    except (OSError, json.JSONDecodeError) as error:
        raise ReleaseIntegrityError(f"cannot load marker database {path}: {error}") from error


def validate_release(
    marker_database: str | Path = DEFAULT_MARKER_DATABASE,
    release_spec: str | Path = DEFAULT_RELEASE_SPEC,
) -> dict[str, Any]:
    marker_path, spec_path = Path(marker_database), Path(release_spec)
    spec = _load_json(spec_path)
    if spec.get("release_version") != RELEASE_VERSION or spec.get("caller", {}).get("candidate_id") != CALLER_ID:
        raise ReleaseIntegrityError("release version or caller identity mismatch")
    observed = _sha256(marker_path)
    expected = spec.get("artifacts", {}).get("marker_database_sha256")
    if observed != expected:
        raise ReleaseIntegrityError("marker database checksum mismatch")
    sibling_artifacts = {
        "caller_source_sha256": Path(__file__),
        "cli_source_sha256": Path(__file__).with_name("cli.py"),
        "monitoring_source_sha256": Path(__file__).with_name("monitoring.py"),
        "output_schema_sha256": Path(__file__).with_name("data") / "output_schema.json",
        "monitoring_spec_sha256": Path(__file__).with_name("data") / "monitoring_spec.json",
    }
    for key, path in sibling_artifacts.items():
        if _sha256(path) != spec.get("artifacts", {}).get(key):
            raise ReleaseIntegrityError(f"release artifact checksum mismatch: {path.name}")
    database = _load_database(marker_path)
    if database.get("release_version") != RELEASE_VERSION or database.get("marker_k") != MARKER_K:
        raise ReleaseIntegrityError("marker database metadata mismatch")
    _marker_index(database)
    return {
        "valid": True,
        "release_version": RELEASE_VERSION,
        "caller_id": CALLER_ID,
        "marker_database_sha256": observed,
        "labels": sorted(database["signatures"]),
        "anchors": sum(len(value) for value in database["signatures"].values()),
        "markers": sum(
            len(anchor["markers"])
            for value in database["signatures"].values()
            for anchor in value
        ),
    }


def _envelope_reasons(
    contract: dict[str, Any],
    *,
    read_lengths: set[int],
    reporting_target_depth: float | None,
    estimated_substitution_error: float | None,
    estimated_insert_size: int | None,
    context: str | None,
) -> list[str]:
    reasons = []
    if read_lengths != {contract["read_length"]}:
        reasons.append("read_length_outside_validated_envelope")
    if reporting_target_depth is None:
        reasons.append("reporting_target_depth_missing")
    elif reporting_target_depth < contract["minimum_target_depth"]:
        reasons.append("reporting_target_depth_below_validated_minimum")
    if estimated_substitution_error is None:
        reasons.append("substitution_error_missing")
    elif estimated_substitution_error < 0 or estimated_substitution_error > contract["maximum_substitution_error"]:
        reasons.append("substitution_error_outside_validated_envelope")
    if estimated_insert_size is None:
        reasons.append("insert_size_missing")
    elif estimated_insert_size not in contract["supported_insert_sizes"]:
        reasons.append("insert_size_outside_validated_envelope")
    if context is None:
        reasons.append("context_missing")
    elif context not in contract["supported_contexts"]:
        reasons.append("context_outside_validated_envelope")
    return reasons


def analyze_fastq(
    r1: str | Path,
    r2: str | Path,
    *,
    reporting_target_depth: float | None = None,
    estimated_substitution_error: float | None = None,
    estimated_insert_size: int | None = None,
    context: str | None = None,
    marker_database: str | Path = DEFAULT_MARKER_DATABASE,
    release_spec: str | Path = DEFAULT_RELEASE_SPEC,
) -> dict[str, Any]:
    """Analyze PE150 FASTQ and suppress calls outside the frozen V17 envelope.

    The reporting target-depth floor, substitution error, insert size, and
    context are declared upstream metadata. The depth field is the abundance
    threshold at which the operator wants a report, not an estimate of the
    unknown organism's actual abundance. This caller validates these fields'
    bounds but does not infer them.
    """
    r1_path, r2_path = Path(r1), Path(r2)
    if not r1_path.is_file() or not r2_path.is_file():
        raise InputValidationError("both R1 and R2 FASTQ paths must exist")
    if r1_path.resolve() == r2_path.resolve():
        raise InputValidationError("R1 and R2 must be distinct files")
    integrity = validate_release(marker_database, release_spec)
    spec = _load_json(Path(release_spec))
    database = _load_database(Path(marker_database))
    marker_codes, marker_anchor, marker_island, anchor_keys = _marker_index(database)
    counts = np.zeros(len(anchor_keys), dtype=np.int64)
    read_lengths: set[int] = set()
    pair_count = 0
    scanner_eligible = True
    try:
        for pairs in _iter_fastq_pairs(r1_path, r2_path):
            pair_count += len(pairs)
            for first, second in pairs:
                read_lengths.update((len(first), len(second)))
            if scanner_eligible and read_lengths == {READ_LENGTH}:
                counts += _scan_pairs(
                    pairs, marker_codes, marker_anchor, marker_island, len(anchor_keys)
                )
            else:
                scanner_eligible = False
    except (OSError, UnicodeError) as error:
        raise InputValidationError(f"cannot decode paired FASTQ: {error}") from error
    if pair_count == 0:
        raise InputValidationError("paired FASTQ input is empty")
    if not scanner_eligible:
        counts[:] = 0

    evidence = {}
    anchor_counts = {}
    for label in sorted(database["signatures"]):
        indexes = [index for index, key in enumerate(anchor_keys) if key[0] == label]
        values = counts[indexes]
        evidence[label] = _evidence_metrics(values)
        anchor_counts[label] = {
            anchor_keys[index][1]: int(counts[index]) for index in indexes if counts[index]
        }
    raw_calls = _raw_calls(evidence, spec["caller"]) if scanner_eligible else []
    reasons = _envelope_reasons(
        spec["operating_envelope"],
        read_lengths=read_lengths,
        reporting_target_depth=reporting_target_depth,
        estimated_substitution_error=estimated_substitution_error,
        estimated_insert_size=estimated_insert_size,
        context=context,
    )
    status = "abstain_unsupported" if reasons else "complete"
    return {
        "schema_version": SCHEMA_VERSION,
        "release_version": RELEASE_VERSION,
        "caller_id": CALLER_ID,
        "status": status,
        "calls": raw_calls if status == "complete" else [],
        "raw_candidate_calls": raw_calls,
        "evidence": evidence,
        "nonzero_anchor_counts": anchor_counts,
        "qc": {
            "paired_records": pair_count,
            "observed_read_lengths": sorted(read_lengths),
            "r1_sha256": _sha256(r1_path),
            "r2_sha256": _sha256(r2_path),
            "release_integrity_valid": integrity["valid"],
            "scanner_eligible": scanner_eligible,
            "metadata_provenance": "operator_declared_not_inferred",
            "declared": {
                "reporting_target_depth": reporting_target_depth,
                "estimated_substitution_error": estimated_substitution_error,
                "estimated_insert_size": estimated_insert_size,
                "context": context,
            },
            "unsupported_reasons": reasons,
        },
    }
