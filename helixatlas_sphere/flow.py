"""Sparse streaming indexes over observed oriented sphere walks."""

from __future__ import annotations

import json
import os
import shutil
import uuid
from pathlib import Path
from typing import Any

import numpy as np
from numba import njit

from .codec import decode_sequence
from .errors import IntegrityError, ValidationError
from .schema import FLOW_SCHEMA, IMPLEMENTATION_VERSION, PAIR_SENTINEL
from .store import MANIFEST, _load_manifest, iter_observations, sha256, validate_store

_BASE_CODES = np.full(256, 255, dtype=np.uint8)
for _base, _code in ((ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3)):
    _BASE_CODES[_base] = _code


@njit(cache=True)
def _oriented_codes(data: np.ndarray, width: int) -> np.ndarray:
    possible = max(0, len(data) - width + 1)
    output = np.empty(possible, dtype=np.uint64)
    if width == 32:
        mask = np.uint64(0xFFFFFFFFFFFFFFFF)
    else:
        mask = (np.uint64(1) << np.uint64(2 * width)) - np.uint64(1)
    code = np.uint64(0)
    valid = 0
    used = 0
    for index in range(len(data)):
        base = _BASE_CODES[data[index]]
        if base > 3:
            code = np.uint64(0)
            valid = 0
            continue
        code = ((code << np.uint64(2)) | np.uint64(base)) & mask
        valid += 1
        if valid >= width:
            output[used] = code
            used += 1
    return output[:used]


@njit(cache=True)
def _merge_counts(
    left_ids: np.ndarray,
    left_counts: np.ndarray,
    right_ids: np.ndarray,
    right_counts: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    ids = np.empty(len(left_ids) + len(right_ids), dtype=np.uint64)
    counts = np.empty(len(ids), dtype=np.uint64)
    i = j = used = 0
    while i < len(left_ids) and j < len(right_ids):
        if left_ids[i] < right_ids[j]:
            ids[used], counts[used] = left_ids[i], left_counts[i]
            i += 1
        elif right_ids[j] < left_ids[i]:
            ids[used], counts[used] = right_ids[j], right_counts[j]
            j += 1
        else:
            ids[used], counts[used] = left_ids[i], left_counts[i] + right_counts[j]
            i += 1
            j += 1
        used += 1
    while i < len(left_ids):
        ids[used], counts[used] = left_ids[i], left_counts[i]
        i += 1
        used += 1
    while j < len(right_ids):
        ids[used], counts[used] = right_ids[j], right_counts[j]
        j += 1
        used += 1
    return ids[:used], counts[:used]


def direct_oriented_codes(sequence: str, width: int) -> list[int]:
    """Small transparent oracle used by tests and downstream compatibility checks."""
    code_map = {"A": 0, "C": 1, "G": 2, "T": 3}
    output = []
    for start in range(max(0, len(sequence) - width + 1)):
        window = sequence[start : start + width]
        if all(base in code_map for base in window):
            code = 0
            for base in window:
                code = (code << 2) | code_map[base]
            output.append(code)
    return output


def _write_count_chunk(directory: Path, prefix: str, index: int, codes: np.ndarray) -> tuple[Path, Path]:
    ids, counts = np.unique(codes, return_counts=True)
    ids_path = directory / f"{prefix}-{index:06d}-ids.npy"
    counts_path = directory / f"{prefix}-{index:06d}-counts.npy"
    np.save(ids_path, ids.astype(np.uint64, copy=False), allow_pickle=False)
    np.save(counts_path, counts.astype(np.uint64, copy=False), allow_pickle=False)
    return ids_path, counts_path


def _merge_chunk_level(directory: Path, prefix: str, chunks: list[tuple[Path, Path]]) -> tuple[Path, Path]:
    if not chunks:
        ids_path, counts_path = directory / f"{prefix}-empty-ids.npy", directory / f"{prefix}-empty-counts.npy"
        np.save(ids_path, np.empty(0, dtype=np.uint64), allow_pickle=False)
        np.save(counts_path, np.empty(0, dtype=np.uint64), allow_pickle=False)
        return ids_path, counts_path
    level = 0
    while len(chunks) > 1:
        merged: list[tuple[Path, Path]] = []
        for offset in range(0, len(chunks), 2):
            if offset + 1 == len(chunks):
                merged.append(chunks[offset])
                continue
            left, right = chunks[offset], chunks[offset + 1]
            ids, counts = _merge_counts(
                np.load(left[0], allow_pickle=False),
                np.load(left[1], allow_pickle=False),
                np.load(right[0], allow_pickle=False),
                np.load(right[1], allow_pickle=False),
            )
            ids_path = directory / f"{prefix}-merge-{level:03d}-{offset // 2:06d}-ids.npy"
            counts_path = directory / f"{prefix}-merge-{level:03d}-{offset // 2:06d}-counts.npy"
            np.save(ids_path, ids, allow_pickle=False)
            np.save(counts_path, counts, allow_pickle=False)
            for path in (*left, *right):
                path.unlink()
            merged.append((ids_path, counts_path))
        chunks = merged
        level += 1
    return chunks[0]


def _finalize_chunks(temp: Path, prefix: str, chunks: list[tuple[Path, Path]]) -> tuple[Path, Path]:
    ids, counts = _merge_chunk_level(temp, prefix, chunks)
    final_ids, final_counts = temp / f"{prefix}_ids.npy", temp / f"{prefix}_counts.npy"
    os.replace(ids, final_ids)
    os.replace(counts, final_counts)
    return final_ids, final_counts


def build_flow(store: str | Path, output: str | Path, *, batch_pairs: int = 8192) -> dict[str, Any]:
    if isinstance(batch_pairs, bool) or not isinstance(batch_pairs, int) or batch_pairs <= 0:
        raise ValidationError("batch_pairs must be a positive integer")
    root, target = Path(store), Path(output)
    validated = validate_store(root)
    store_manifest = _load_manifest(root)
    if target.exists():
        raise ValidationError(f"output already exists: {target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    temp = target.parent / f".{target.name}.tmp-{uuid.uuid4().hex}"
    node_chunks: list[tuple[Path, Path]] = []
    edge_chunks: list[tuple[Path, Path]] = []
    try:
        temp.mkdir()
        links = np.lib.format.open_memmap(
            temp / "pair_links.npy", mode="w+", dtype=np.uint64, shape=(validated["pair_count"], 4)
        )
        links[:] = np.uint64(PAIR_SENTINEL)
        sequences: list[str] = []
        batch_start = 0
        total_nodes = total_edges = 0
        for row in iter_observations(root):
            ordinal = row["ordinal"]
            first = decode_sequence(row["r1"]["sequence"])
            second = decode_sequence(row["r2"]["sequence"])
            sequences.extend((first, second))
            first_segments, second_segments = row["r1"]["walk_segments"], row["r2"]["walk_segments"]
            if first_segments:
                links[ordinal, 0], links[ordinal, 1] = first_segments[0][2], first_segments[-1][3]
            if second_segments:
                links[ordinal, 2], links[ordinal, 3] = second_segments[0][2], second_segments[-1][3]
            if len(sequences) == 2 * batch_pairs or ordinal + 1 == validated["pair_count"]:
                data = np.frombuffer(("N".join(sequences) + "N").encode("ascii"), dtype=np.uint8)
                nodes = _oriented_codes(data, store_manifest["k"])
                edges = _oriented_codes(data, store_manifest["k"] + 1)
                total_nodes += len(nodes)
                total_edges += len(edges)
                node_chunks.append(_write_count_chunk(temp, "node", batch_start, nodes))
                edge_chunks.append(_write_count_chunk(temp, "edge", batch_start, edges))
                sequences.clear()
                batch_start += 1
        links.flush()
        del links
        node_ids, node_counts = _finalize_chunks(temp, "node", node_chunks)
        edge_ids, edge_counts = _finalize_chunks(temp, "edge", edge_chunks)
        node_unique = int(len(np.load(node_ids, mmap_mode="r", allow_pickle=False)))
        edge_unique = int(len(np.load(edge_ids, mmap_mode="r", allow_pickle=False)))
        files = {}
        for path in (node_ids, node_counts, edge_ids, edge_counts, temp / "pair_links.npy"):
            files[path.name] = {"bytes": path.stat().st_size, "sha256": sha256(path)}
        manifest = {
            "schema": FLOW_SCHEMA,
            "implementation_version": IMPLEMENTATION_VERSION,
            "status": "complete",
            "k": store_manifest["k"],
            "pair_count": validated["pair_count"],
            "source_store": {
                "manifest_sha256": sha256(root / MANIFEST),
                "semantic_sha256": store_manifest["semantic_sha256"],
            },
            "counts": {
                "node_observations": total_nodes,
                "edge_observations": total_edges,
                "unique_nodes": node_unique,
                "unique_edges": edge_unique,
                "pair_links": validated["pair_count"],
            },
            "files": files,
        }
        (temp / MANIFEST).write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        os.replace(temp, target)
        return manifest
    except Exception:
        if temp.exists():
            shutil.rmtree(temp)
        raise


def validate_flow(flow: str | Path, store: str | Path | None = None) -> dict[str, Any]:
    root = Path(flow)
    try:
        manifest = json.loads((root / MANIFEST).read_text())
    except (OSError, json.JSONDecodeError) as error:
        raise IntegrityError(f"cannot load flow manifest: {error}") from error
    if manifest.get("schema") != FLOW_SCHEMA or manifest.get("status") != "complete":
        raise IntegrityError("unsupported or incomplete sphere flow index")
    for name, metadata in manifest.get("files", {}).items():
        path = root / name
        if not path.is_file() or path.stat().st_size != metadata.get("bytes") or sha256(path) != metadata.get("sha256"):
            raise IntegrityError(f"flow payload checksum mismatch: {name}")
    try:
        node_ids = np.load(root / "node_ids.npy", mmap_mode="r", allow_pickle=False)
        node_counts = np.load(root / "node_counts.npy", mmap_mode="r", allow_pickle=False)
        edge_ids = np.load(root / "edge_ids.npy", mmap_mode="r", allow_pickle=False)
        edge_counts = np.load(root / "edge_counts.npy", mmap_mode="r", allow_pickle=False)
        links = np.load(root / "pair_links.npy", mmap_mode="r", allow_pickle=False)
    except (OSError, ValueError) as error:
        raise IntegrityError(f"cannot load flow arrays: {error}") from error
    expected = manifest["counts"]
    if (
        node_ids.dtype != np.uint64
        or node_counts.dtype != np.uint64
        or edge_ids.dtype != np.uint64
        or edge_counts.dtype != np.uint64
        or links.dtype != np.uint64
        or node_ids.ndim != 1
        or edge_ids.ndim != 1
        or node_counts.shape != node_ids.shape
        or edge_counts.shape != edge_ids.shape
        or links.shape != (manifest["pair_count"], 4)
        or (len(node_ids) > 1 and not np.all(node_ids[1:] > node_ids[:-1]))
        or (len(edge_ids) > 1 and not np.all(edge_ids[1:] > edge_ids[:-1]))
        or int(node_counts.sum(dtype=np.uint64)) != expected["node_observations"]
        or int(edge_counts.sum(dtype=np.uint64)) != expected["edge_observations"]
        or len(node_ids) != expected["unique_nodes"]
        or len(edge_ids) != expected["unique_edges"]
    ):
        raise IntegrityError("flow array structure or counts mismatch")
    if store is not None:
        store_root = Path(store)
        source = _load_manifest(store_root)
        if (
            sha256(store_root / MANIFEST) != manifest["source_store"]["manifest_sha256"]
            or source["semantic_sha256"] != manifest["source_store"]["semantic_sha256"]
        ):
            raise IntegrityError("flow index does not belong to supplied store")
    return {"valid": True, "schema": FLOW_SCHEMA, "k": manifest["k"], **expected}
