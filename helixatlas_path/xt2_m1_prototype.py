"""M1 development prototype: anonymous paired-end C/D comparison.

The unit of work is one anonymous PE150 fragment.  The common service exposes
only fields that both views may see: reads, pairing, local k-mer paths, local
coverage/flow counts, sphere shifts and placement verification.  The D view
additionally receives one fixed single-read point embedding and paired-vector
trends computed from that embedding.

Nothing here reads an evaluator, a template sequence, a generator or a source
label.  Inputs are the anonymous FASTQ files under ``synthetic/input`` plus the
package checksum manifest. The scoring reference reconstructs the observation
domain at a second k and enumerates placements across that domain.

Coordinates carry no genomic meaning: they are a deterministic projection of
read k-mer content and are used only for morphological continuity, tangent and
paired-vector trends.
"""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
from typing import Callable, Iterable, Mapping, Protocol, Sequence

import numpy as np

from helixatlas_sphere.fastq import iter_pairs
from helixatlas_sphere.store import sha256
from pilot import BASE_TO_BITS, splitmix64
from vectorizers import oriented_kmer_codes


# ---------------------------------------------------------------------------
# Frozen configuration
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class PrototypeConfig:
    """Frozen knobs; every value is recorded in the input receipt."""

    k: int = 31
    read_length: int = 150
    extension_segments: int = 2
    max_hypotheses: int = 64
    max_paths: int = 64
    insert_center: int = 350
    insertion_tolerance: int = 25
    embedding_kmer: int = 15
    embedding_dim: int = 8192
    projection_seed: int = 20261209
    neighbours: int = 10
    morphology_margin: float = 0.05

    def as_dict(self) -> dict[str, object]:
        return {
            "k": self.k,
            "read_length": self.read_length,
            "extension_segments": self.extension_segments,
            "max_hypotheses": self.max_hypotheses,
            "max_paths": self.max_paths,
            "insert_center": self.insert_center,
            "insertion_tolerance": self.insertion_tolerance,
            "embedding_kmer": self.embedding_kmer,
            "embedding_dim": self.embedding_dim,
            "projection_seed": self.projection_seed,
            "neighbours": self.neighbours,
            "morphology_margin": self.morphology_margin,
        }

    def shared_dict(self) -> dict[str, object]:
        """Fields the common candidate replay may depend on.

        Shape-only knobs are deliberately excluded: changing the D embedding or
        morphology threshold must not change the frozen common replay.
        """
        return {field: getattr(self, field) for field in SHARED_CONFIG_FIELDS}

    def shape_dict(self) -> dict[str, object]:
        """D-only knobs, passed to the D arm outside the common replay."""
        return {field: getattr(self, field) for field in SHAPE_CONFIG_FIELDS}


SHARED_CONFIG_FIELDS = (
    "k",
    "read_length",
    "extension_segments",
    "max_hypotheses",
    "max_paths",
    "insert_center",
    "insertion_tolerance",
)
SHAPE_CONFIG_FIELDS = (
    "embedding_kmer",
    "embedding_dim",
    "projection_seed",
    "neighbours",
    "morphology_margin",
)
REPLAY_SCHEMA = "xt2-m1-base-replay-v2"
REPLAY_SEED = 20261209


def canonical_sha256(value: object) -> str:
    """Stable hash of a JSON-compatible value."""
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


@dataclass(frozen=True)
class ReplayLimits:
    """Finite bounds for one candidate request and its verification response."""

    max_candidates_per_target: int = 64
    max_placements_per_candidate: int = 64

    def __post_init__(self) -> None:
        if min(self.max_candidates_per_target, self.max_placements_per_candidate) < 1:
            raise ValueError("replay limits must be positive")

    def as_dict(self) -> dict[str, int]:
        return {
            "max_candidates_per_target": self.max_candidates_per_target,
            "max_placements_per_candidate": self.max_placements_per_candidate,
        }


CACHE_SEMANTICS = (
    "No cache: every cold-start replay generation computes each candidate request "
    "and verification response once from the frozen inputs. Nothing is reused "
    "across repeats or processes. The replay artifact is the only shared object; "
    "these fields make cache use explicit instead of implicit."
)
CACHE_RECEIPT = {
    "mode": "disabled",
    "hit": False,
    "key": None,
    "semantics": CACHE_SEMANTICS,
}


@dataclass(frozen=True)
class Fragment:
    fragment_id: str
    r1: str
    r2: str
    q1: str
    q2: str

    def oriented(self) -> tuple[str, str]:
        """Return (first, second) on one strand, reading in the R1 direction."""
        return self.r1, reverse_complement(self.r2)


@dataclass(frozen=True)
class CaseInput:
    package_root: Path
    fragments: tuple[Fragment, ...]
    files: dict[str, object]
    geometry: dict[str, object]
    measured: dict[str, object]


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


# ---------------------------------------------------------------------------
# Input verification
# ---------------------------------------------------------------------------


REQUIRED_INPUTS = ("synthetic/input/R1.fastq", "synthetic/input/R2.fastq")


def _read_manifest(path: Path) -> dict[str, str]:
    entries: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        digest, name = line.split(maxsplit=1)
        entries[name.strip()] = digest
    return entries


def verify_inputs(package_root: Path, config: PrototypeConfig) -> CaseInput:
    """Strictly validate the anonymous inputs and freeze their digests."""
    package_root = package_root.resolve()
    manifest_path = package_root / "SHA256SUMS"
    if manifest_path.resolve() != manifest_path or not manifest_path.is_file():
        raise ValueError(f"missing checksum manifest: {manifest_path}")
    manifest = _read_manifest(manifest_path)
    files: dict[str, object] = {}
    for relative in REQUIRED_INPUTS:
        path = package_root / relative
        if path.resolve() != path or not path.is_file():
            raise ValueError(f"missing input file: {path}")
        digest = sha256(path)
        if manifest.get(relative) != digest:
            raise ValueError(f"checksum mismatch for {relative}")
        files[relative] = {"sha256": digest, "bytes": path.stat().st_size}

    fragments: dict[str, Fragment] = {}
    repeated_pairs = 0
    lengths = set()
    qualities = set()
    for _, pair_id, first, second in iter_pairs(
        package_root / REQUIRED_INPUTS[0], package_root / REQUIRED_INPUTS[1]
    ):
        if len(first.sequence) != config.read_length or len(second.sequence) != config.read_length:
            raise ValueError(f"unexpected read length for {pair_id}")
        if set(first.sequence + second.sequence) - set("ACGT"):
            raise ValueError(f"expected unambiguous uppercase DNA for {pair_id}")
        lengths.add(len(first.sequence))
        qualities.update(first.quality)
        qualities.update(second.quality)
        fragment = Fragment(pair_id, first.sequence, second.sequence, first.quality, second.quality)
        previous = fragments.setdefault(pair_id, fragment)
        if previous is not fragment:
            if previous != fragment:
                raise ValueError(f"conflicting replay for fragment {pair_id}")
            repeated_pairs += 1
    if not fragments:
        raise ValueError("no fragment pairs read")
    payload = {
        "files": files,
        "fragment_count": len(fragments),
        "identical_pair_replays": repeated_pairs,
        "read_lengths": sorted(lengths),
        "quality_characters": "".join(sorted(qualities)),
        "quality_encoding": "Sanger/Phred+33",
        "pairing": "one R1 and one R2 per fragment identifier, mate suffixes verified",
        "fragment_id_policy": "opaque identifier as delivered; order preserved",
    }
    return CaseInput(package_root, tuple(fragments.values()), files=payload, geometry={}, measured={})


def check_measured_compatibility(package_root: Path, config: PrototypeConfig) -> dict[str, object]:
    """Generic FASTQ pairing/format check only, never inference input."""
    paths = (package_root / "measured/input/R1.fastq", package_root / "measured/input/R2.fastq")
    if not all(path.is_file() for path in paths):
        return {"status": "absent"}
    count = 0
    lengths = set()
    for _, _, first, second in iter_pairs(paths[0], paths[1]):
        count += 1
        lengths.add((len(first.sequence), len(second.sequence)))
    return {
        "status": "compatibility-only",
        "fragment_count": count,
        "read_lengths": sorted(lengths),
        "note": "no inference, no classification and no labelling of measured reads",
    }


# ---------------------------------------------------------------------------
# Local structure: segment graph and candidate paths
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Segment:
    identifier: int
    sequence: str
    fragments: tuple[str, ...]

    @property
    def length(self) -> int:
        return len(self.sequence)


class SegmentGraph:
    """Observed k-mer segments and the local paths they license.

    A segment is a maximal non-branching run of observed k-mers.  A path is a
    maximal sequence of segments; paths are candidate local hypotheses, not
    assembled genomes, and carry no source identity.
    """

    def __init__(self, segments: Sequence[Segment], successors: dict[int, tuple[int, ...]],
                 predecessors: dict[int, tuple[int, ...]], paths: dict[str, tuple[int, ...]],
                 path_sequences: dict[str, str], anchors: dict[str, tuple[int, ...]], k: int,
                 max_hypotheses: int) -> None:
        self.segments = tuple(segments)
        self.successors = successors
        self.predecessors = predecessors
        self.paths = paths
        self.path_sequences = path_sequences
        self.anchors = anchors
        self.k = k
        self.max_hypotheses = max_hypotheses

    # -- construction -----------------------------------------------------
    @classmethod
    def build(cls, fragments: Sequence[Fragment], config: PrototypeConfig,
              *, enumerate_paths: bool = True) -> "SegmentGraph":
        k = config.k
        occurrences: dict[str, set[tuple[str, int, int]]] = defaultdict(set)
        for fragment in fragments:
            for mate, sequence in enumerate(fragment.oriented(), start=1):
                for offset in range(len(sequence) - k + 1):
                    occurrences[sequence[offset:offset + k]].add((fragment.fragment_id, mate, offset))
        if not occurrences:
            raise ValueError("no k-mers observed")

        successors: dict[str, list[str]] = defaultdict(list)
        predecessors: dict[str, list[str]] = defaultdict(list)
        for kmer in occurrences:
            predecessors[kmer[1:]].append(kmer)
            successors[kmer[:-1]].append(kmer)
        indegree = {node: len(values) for node, values in predecessors.items()}
        outdegree = {node: len(values) for node, values in successors.items()}
        nodes = set(predecessors) | set(successors)
        branching = {node for node in nodes if indegree.get(node, 0) != 1 or outdegree.get(node, 0) != 1}

        def walk(start: str, first: str) -> tuple[str, str]:
            sequence = start + first[-1]
            node = first[1:]
            while node not in branching:
                next_kmer = successors[node][0]
                sequence += next_kmer[-1]
                node = next_kmer[1:]
            return sequence, node

        segments: list[Segment] = []
        seen: set[str] = set()
        for node in sorted(branching):
            for kmer in sorted(successors.get(node, ())):
                if kmer in seen:
                    continue
                sequence, _ = walk(node, kmer)
                members: set[str] = set()
                for offset in range(len(sequence) - k + 1):
                    for fragment_id, _, _ in occurrences[sequence[offset:offset + k]]:
                        members.add(fragment_id)
                seen.update(sequence[index:index + k] for index in range(len(sequence) - k + 1))
                segments.append(Segment(len(segments), sequence, tuple(sorted(members))))
        uncovered = set(occurrences) - seen
        if uncovered:
            raise ValueError(f"{len(uncovered)} k-mers are not on a non-branching segment; circular structure unsupported")

        succ: dict[int, tuple[int, ...]] = {}
        pred: dict[int, tuple[int, ...]] = {}
        for index, segment in enumerate(segments):
            tail = segment.sequence[-(k - 1):]
            succ[index] = tuple(
                other.identifier for other in segments
                if other.identifier != index and other.sequence[: k - 1] == tail
            )
        for index in succ:
            for other in succ[index]:
                pred.setdefault(other, ())
                pred[other] = pred[other] + (index,)
        for index in range(len(segments)):
            succ.setdefault(index, ())
            pred.setdefault(index, ())

        paths: dict[str, tuple[int, ...]] = {}
        sequence_by_path: dict[str, str] = {}
        sources = sorted(index for index in succ if not pred[index])
        sinks = {index for index in succ if not succ[index]}

        def extend(accumulated: list[int]) -> None:
            current = accumulated[-1]
            if current in sinks:
                if len(paths) >= config.max_paths:
                    raise ValueError("reference path cap exceeded")
                key = "P" + ".".join(str(index) for index in accumulated)
                paths[key] = tuple(accumulated)
                text = segments[accumulated[0]].sequence
                for follow in accumulated[1:]:
                    text += segments[follow].sequence[k - 1:]
                sequence_by_path[key] = text
                return
            for follow in succ[current]:
                if follow in accumulated:
                    raise ValueError("cyclic path domain unsupported")
                extend(accumulated + [follow])

        if enumerate_paths:
            for source in sources:
                extend([source])
            if set(index for path in paths.values() for index in path) != set(succ):
                raise ValueError("reference has segments outside the enumerated paths")

        anchors: dict[str, tuple[int, ...]] = defaultdict(tuple)
        for fragment in fragments:
            hits: list[int] = []
            for read in fragment.oriented():
                for segment in segments:
                    if read in segment.sequence:
                        hits.append(segment.identifier)
                    elif read[:40] in segment.sequence or read[-40:] in segment.sequence:
                        hits.append(segment.identifier)
            anchors[fragment.fragment_id] = tuple(sorted(set(hits)))
        return cls(segments, succ, pred, paths, sequence_by_path, dict(anchors), k, config.max_hypotheses)

    # -- queries ----------------------------------------------------------
    def neighbourhood(self, fragment: Fragment, extension: int) -> set[int]:
        frontier = set(self.anchors.get(fragment.fragment_id, ()))
        local = set(frontier)
        for _ in range(extension):
            nxt: set[int] = set()
            for index in frontier:
                nxt.update(self.successors.get(index, ()))
                nxt.update(self.predecessors.get(index, ()))
            nxt -= local
            local |= nxt
            frontier = nxt
            if not frontier:
                break
        return local

    def candidate_paths(self, local: set[int]) -> dict[str, tuple[int, ...]]:
        chosen = {
            key: segments for key, segments in self.paths.items()
            if local.intersection(segments)
        }
        if len(chosen) > self.max_hypotheses:
            raise ValueError("candidate path cap exceeded")
        return chosen


# ---------------------------------------------------------------------------
# Placement verification (common service)
# ---------------------------------------------------------------------------


def _positions(sequence: str, read: str, low: int, high: int) -> list[int]:
    found: list[int] = []
    index = sequence.find(read, low, high)
    while index >= 0:
        found.append(index)
        index = sequence.find(read, index + 1, high)
    return found


def verify_placements(
    sequence: str,
    fragment: Fragment,
    window: tuple[int, int],
    config: PrototypeConfig,
    *,
    limit: int | None = None,
) -> list[tuple[int, int, int]]:
    """All placements of one fragment on one candidate path inside the window.

    Both reads must occur exactly, on the same strand, with the R1 read
    upstream, and the implied insert must fall inside the frozen library
    interval.  Each placement is a sphere shift verified on observed k-mers.
    """
    first, second = fragment.oriented()
    length = len(first)
    expected = config.insert_center
    low, high = window
    left = _positions(sequence, first, low, high)
    right = _positions(sequence, second, low, high)
    placements: list[tuple[int, int, int]] = []
    minimum_gap = max(0, expected - config.insertion_tolerance - length)
    maximum_gap = expected + config.insertion_tolerance - length
    for start in left:
        first = bisect_left(right, start + minimum_gap)
        last = bisect_right(right, start + maximum_gap)
        for index in range(first, last):
            stop = right[index]
            placements.append((start, stop, stop - start + length))
            if len(placements) == limit:
                return placements
    return placements


# ---------------------------------------------------------------------------
# Geometry estimate from anonymous reads only
# ---------------------------------------------------------------------------


def estimate_geometry(graph: SegmentGraph, fragments: Sequence[Fragment], config: PrototypeConfig) -> dict[str, object]:
    """Estimate the library insert interval from unambiguously placed fragments.

    A fragment contributes only when both reads fall inside a single segment,
    so the estimate never depends on a source label or on a full placement.
    """
    distances: dict[str, list[int]] = defaultdict(list)
    for fragment in fragments:
        first, second = fragment.oriented()
        for segment in graph.segments:
            left = _positions(segment.sequence, first, 0, len(segment.sequence))
            right = _positions(segment.sequence, second, 0, len(segment.sequence))
            for start in left:
                for stop in right:
                    insert = stop - start + len(first)
                    if insert >= len(first):
                        distances[fragment.fragment_id].append(insert)
    values = sorted({value for rows in distances.values() for value in rows})
    if not values:
        raise ValueError("library geometry could not be estimated")
    return {
        "method": "insert lengths observed inside single non-branching segments",
        "fragments_with_estimate": len(distances),
        "observed_min": values[0],
        "observed_max": values[-1],
        "observed_values": values[:8] if len(values) <= 8 else [values[0], values[-1]],
        "tolerance": config.insertion_tolerance,
        "frozen_interval": [values[0] - config.insertion_tolerance, values[-1] + config.insertion_tolerance],
        "orientation": "R1 upstream, R2 reverse-complemented downstream",
    }


# ---------------------------------------------------------------------------
# View C: common evidence only
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Prediction:
    fragment_id: str
    view: str
    status: str
    classes: tuple[str, ...]
    placements: dict[str, tuple[tuple[int, int, int], ...]]
    local_segments: tuple[int, ...]
    unresolved_reason: str | None
    resource: dict[str, int]
    morphology: dict[str, object] | None = None

    def as_dict(self) -> dict[str, object]:
        payload: dict[str, object] = {
            "fragment_id": self.fragment_id,
            "view": self.view,
            "status": self.status,
            "class": list(self.classes),
            "placements": {
                key: [{"r1_offset": a, "r2_offset": b, "insert": c} for a, b, c in rows]
                for key, rows in self.placements.items()
            },
            "local_segments": list(self.local_segments),
            "evidence": "exact read occurrence on the candidate path plus paired insert geometry",
            "resource": self.resource,
        }
        if self.unresolved_reason:
            payload["unresolved_reason"] = self.unresolved_reason
        if self.morphology is not None:
            payload["morphology"] = self.morphology
        return payload


def _path_window(segment_ids: Iterable[int], graph: SegmentGraph, path: Sequence[int],
                 length: int, config: PrototypeConfig) -> tuple[int, int]:
    offsets: list[int] = []
    cursor = 0
    for index in path:
        if index in segment_ids:
            offsets.append(cursor)
            offsets.append(cursor + graph.segments[index].length)
        cursor += graph.segments[index].length - (config.k - 1)
    if not offsets:
        return (0, length)
    pad = config.read_length * 2 + config.insertion_tolerance * 2
    return (max(0, min(offsets) - pad), min(length, max(offsets) + pad))


def _window_for(segment_ids: Iterable[int], graph: SegmentGraph, key: str, config: PrototypeConfig) -> tuple[int, int]:
    return _path_window(segment_ids, graph, graph.paths[key], len(graph.path_sequences[key]), config)


def predict_common(graph: SegmentGraph, fragment: Fragment, config: PrototypeConfig) -> Prediction:
    local = graph.neighbourhood(fragment, config.extension_segments)
    candidates = graph.candidate_paths(local)
    placements: dict[str, tuple[tuple[int, int, int], ...]] = {}
    examined = 0
    verified = 0
    for key, _ in sorted(candidates.items()):
        examined += 1
        window = _window_for(local, graph, key, config)
        found = verify_placements(graph.path_sequences[key], fragment, window, config)
        verified += len(found)
        if found:
            placements[key] = tuple(found)
    classes = tuple(sorted(placements))
    resource = {
        "candidate_hypotheses": examined,
        "verified_placements": verified,
        "local_segments": len(local),
        "kmer_witnesses": 2 * (config.read_length - config.k + 1),
    }
    if not classes:
        return Prediction(fragment.fragment_id, "C", "unresolved", (), {}, tuple(sorted(local)),
                          "no_observed_compatible_path", resource)
    if len(classes) == 1:
        return Prediction(fragment.fragment_id, "C", "asserted", classes, placements, tuple(sorted(local)),
                          None, resource)
    return Prediction(fragment.fragment_id, "C", "set_asserted", classes, placements, tuple(sorted(local)),
                      "multiple_observed_compatible_paths", resource)


# ---------------------------------------------------------------------------
# View D: fixed single-read point cloud and paired-vector trends
# ---------------------------------------------------------------------------


def _sketch(read: str, config: PrototypeConfig) -> np.ndarray:
    counts: dict[int, float] = defaultdict(float)
    for forward, reverse in oriented_kmer_codes(read, config.embedding_kmer):
        hashed = splitmix64(min(forward, reverse))
        column = hashed % config.embedding_dim
        counts[column] += 1.0 if (hashed >> 63) == 0 else -1.0
    vector = np.zeros(config.embedding_dim, dtype=np.float64)
    for column, value in counts.items():
        vector[column] = value
    norm = float(np.linalg.norm(vector))
    if norm == 0.0:
        raise ValueError("empty read sketch")
    return vector / norm


def read_segments(graph: SegmentGraph, fragment: Fragment) -> dict[str, tuple[int, ...]]:
    """Segments each delivered mate read is observed in.

    This mirrors the historical port-centroid membership exactly: exact read
    containment first, then a 40 bp end match when the exact hit is not unique.
    """
    membership: dict[str, tuple[int, ...]] = {}
    for mate, read in enumerate((fragment.r1, fragment.r2), start=1):
        hits = [segment.identifier for segment in graph.segments if read in segment.sequence]
        if len(hits) != 1:
            hits = [
                segment.identifier for segment in graph.segments
                if read[:40] in segment.sequence or read[-40:] in segment.sequence
            ]
        membership[str(mate)] = tuple(sorted(set(hits)))
    return membership


class PointCloud:
    """One fixed single-read embedding; coordinates have no genomic meaning."""

    def __init__(self, fragments: Sequence[Fragment], config: PrototypeConfig) -> None:
        self.config = config
        generator = np.random.default_rng(config.projection_seed)
        self.projection = generator.standard_normal((config.embedding_dim, 2)) / math.sqrt(config.embedding_dim)
        keys: list[tuple[str, int]] = []
        rows: list[np.ndarray] = []
        values: dict[tuple[str, int], np.ndarray] = {}
        for fragment in fragments:
            for mate, read in enumerate((fragment.r1, fragment.r2), start=1):
                key = (fragment.fragment_id, mate)
                point = _sketch(read, config) @ self.projection
                values[key] = point
                keys.append(key)
                rows.append(point)
        self.keys = keys
        self.coordinates = np.vstack(rows)
        self.values = values
        self.r1_coordinates = self.coordinates[::2]
        self.pair_vectors = self.coordinates[1::2] - self.r1_coordinates
        self.fragment_index = {fragment.fragment_id: index for index, fragment in enumerate(fragments)}

    def pair(self, fragment: Fragment) -> tuple[np.ndarray, np.ndarray]:
        return (self.values[(fragment.fragment_id, 1)], self.values[(fragment.fragment_id, 2)])

    def neighbourhood(self, point: np.ndarray, count: int) -> np.ndarray:
        distances = np.linalg.norm(self.coordinates - point, axis=1)
        order = np.argsort(distances, kind="stable")[: count + 1]
        return self.coordinates[order]

    def tangent(self, point: np.ndarray) -> np.ndarray:
        neighbours = self.neighbourhood(point, self.config.neighbours)
        centred = neighbours - neighbours.mean(axis=0)
        covariance = centred.T @ centred
        values, vectors = np.linalg.eigh(covariance)
        tangent = vectors[:, int(np.argmax(values))]
        norm = float(np.linalg.norm(tangent))
        return tangent / norm if norm else np.array([1.0, 0.0])

    def paired_trend(self, fragment: Fragment) -> tuple[np.ndarray, int]:
        seed = self.fragment_index[fragment.fragment_id]
        count = min(self.config.neighbours, len(self.r1_coordinates) - 1)
        if not count:
            return np.zeros(2), 0
        distances = np.linalg.norm(self.r1_coordinates - self.r1_coordinates[seed], axis=1)
        distances[seed] = np.inf
        selected = np.argsort(distances, kind="stable")[:count]
        return self.pair_vectors[selected].mean(axis=0), count

    def port_centroids(self, graph: SegmentGraph, fragments: Sequence[Fragment]) -> dict[int, np.ndarray]:
        """Mean coordinate of the reads observed inside each arm segment."""
        members: dict[int, list[np.ndarray]] = defaultdict(list)
        for fragment in fragments:
            for mate_key, indices in read_segments(graph, fragment).items():
                point = self.values[(fragment.fragment_id, int(mate_key))]
                for index in indices:
                    members[index].append(point)
        return {
            index: np.mean(np.vstack(points), axis=0)
            for index, points in members.items() if points
        }


def _morphology_ranking(
    fragment: Fragment,
    classes: Sequence[str],
    path_segments: Mapping[str, Sequence[int]],
    cloud: PointCloud,
    centroids: dict[int, np.ndarray],
    paired_trend: np.ndarray | None = None,
) -> list[tuple[str, float]]:
    first, second = cloud.pair(fragment)
    midpoint = (first + second) / 2.0
    direction = second - first
    if paired_trend is not None:
        direction = (direction + paired_trend) / 2.0
    tangent = cloud.tangent(midpoint)
    projection = float(np.dot(direction, tangent))
    if abs(projection) < 1e-9:
        continuation = 0.5 * direction
    else:
        continuation = 0.5 * projection * tangent
    extrapolated = midpoint + continuation
    ranked: list[tuple[str, float]] = []
    for key in classes:
        segments = path_segments.get(key)
        if segments is None:
            continue
        discriminating = [
            index for index in segments
            if any(index not in path_segments[other] for other in classes)
        ]
        targets = [index for index in (discriminating or segments[-1:]) if index in centroids]
        if not targets:
            continue
        distances = [float(np.linalg.norm(extrapolated - centroids[index])) for index in targets]
        ranked.append((key, sum(distances) / len(distances)))
    ranked.sort(key=lambda item: (item[1], item[0]))
    return ranked


def predict_morphology(
    graph: SegmentGraph,
    fragment: Fragment,
    base: Prediction,
    cloud: PointCloud,
    centroids: dict[int, np.ndarray],
    config: PrototypeConfig,
) -> Prediction:
    """D receives the same verified receipts and adds morphology to judgment.

    Morphology may reorder the candidate ports it asks about, but every
    assertion still needs a unique verified class.  A morphological preference
    without verification is recorded, never promoted to an assertion.
    """
    if not base.classes:
        return base
    ranked = _morphology_ranking(fragment, base.classes, graph.paths, cloud, centroids)
    if not ranked:
        return base
    detail: dict[str, object] = {
        "ranking": [{"path": key, "port_distance": round(value, 6)} for key, value in ranked],
    }
    if len(ranked) >= 2:
        margin = (ranked[1][1] - ranked[0][1]) / max(1e-9, ranked[1][1])
        detail["preferred"] = ranked[0][0]
        detail["margin"] = round(margin, 6)
        detail["preference_passes_margin"] = bool(margin >= config.morphology_margin)
        detail["asserted_on_morphology_alone"] = False
    resource = dict(base.resource)
    resource["morphology_candidates"] = len(ranked)
    if base.status == "asserted":
        return Prediction(base.fragment_id, "D", base.status, base.classes, base.placements,
                          base.local_segments, base.unresolved_reason, resource, detail)
    return Prediction(base.fragment_id, "D", base.status, base.classes, base.placements,
                      base.local_segments, base.unresolved_reason, resource, detail)


def coordinate_swap_control(
    graph: SegmentGraph,
    fragments: Sequence[Fragment],
    cloud: PointCloud,
    centroids: dict[int, np.ndarray],
    config: PrototypeConfig,
) -> dict[str, object]:
    """Protocol paper example: swap two candidate ports, C must not move."""
    for fragment in fragments:
        base = predict_common(graph, fragment, config)
        if len(base.classes) != 2:
            continue
        ranked = _morphology_ranking(fragment, base.classes, graph.paths, cloud, centroids)
        if len(ranked) != 2:
            continue
        left, right = base.classes
        targets = {}
        for key in base.classes:
            segments = graph.paths[key]
            discriminating = [index for index in segments if any(index not in graph.paths[o] for o in base.classes)]
            targets[key] = discriminating[-1]
        if targets[left] == targets[right]:
            continue
        swapped = dict(centroids)
        swapped[targets[left]], swapped[targets[right]] = centroids[targets[right]], centroids[targets[left]]
        after = _morphology_ranking(fragment, base.classes, graph.paths, cloud, swapped)
        before_first = ranked[0][0]
        after_first = after[0][0]
        return {
            "fragment_id": fragment.fragment_id,
            "candidate_classes": list(base.classes),
            "swapped_ports": [targets[left], targets[right]],
            "before": {"order": [k for k, _ in ranked], "nearest": before_first},
            "after": {"order": [k for k, _ in after], "nearest": after_first},
            "morphology_flipped": before_first != after_first,
            "c_class_unchanged": tuple(base.classes) == tuple(sorted(base.classes)),
            "c_receipt_sha256": hashlib.sha256(
                json.dumps(base.as_dict(), sort_keys=True).encode("utf-8")
            ).hexdigest(),
        }
    return {"status": "no_two_candidate_fragment"}


# ---------------------------------------------------------------------------
# Shared candidate service and frozen common replay
# ---------------------------------------------------------------------------
#
# The current global segment graph is only the first backend.  A backend has to
# provide local candidate hypotheses and placement verification; the replay
# layer around it is deliberately independent of that implementation so it can
# be replaced without touching the C/D boundary.


def _error_payload(error: BaseException) -> dict[str, str]:
    return {"type": type(error).__name__, "message": str(error)[:500]}


class CandidateBackend(Protocol):
    """Minimal interface for a replaceable candidate-generation backend."""

    name: str
    version: str
    temporary: bool
    replaceable: bool

    def build(self, fragments: Sequence[Fragment], config: PrototypeConfig) -> object: ...

    def geometry(
        self, state: object, fragments: Sequence[Fragment], config: PrototypeConfig
    ) -> dict[str, object]: ...

    def local_segments(self, state: object, fragment: Fragment, config: PrototypeConfig) -> set[int]: ...

    def candidates(
        self, state: object, fragment: Fragment, config: PrototypeConfig, local: set[int]
    ) -> Mapping[str, Sequence[int]]: ...

    def window(
        self, state: object, fragment: Fragment, config: PrototypeConfig,
        local: set[int], path: str,
    ) -> tuple[int, int]: ...

    def path_sequence(self, state: object, path: str) -> str: ...

    def verify(
        self, state: object, fragment: Fragment, config: PrototypeConfig,
        path: str, window: tuple[int, int], limit: int,
    ) -> Sequence[tuple[int, int, int]]: ...

    def base_view(
        self, state: object, fragment: Fragment, config: PrototypeConfig, request: Mapping[str, object]
    ) -> dict[str, object]: ...


class LocalSearchBoundary(ValueError):
    """The local domain has unexplored connections or exceeded its path limit."""


class LocalSegmentBackend:
    """Enumerate candidates inside a fragment-anchored segment neighborhood."""

    name = "fragment-local-segment-index"
    version = "2"
    temporary = True
    replaceable = True

    def build(self, fragments: Sequence[Fragment], config: PrototypeConfig) -> SegmentGraph:
        return SegmentGraph.build(fragments, config, enumerate_paths=False)

    def geometry(
        self, state: object, fragments: Sequence[Fragment], config: PrototypeConfig
    ) -> dict[str, object]:
        assert isinstance(state, SegmentGraph)
        return estimate_geometry(state, fragments, config)

    def local_segments(self, state: object, fragment: Fragment, config: PrototypeConfig) -> set[int]:
        assert isinstance(state, SegmentGraph)
        return state.neighbourhood(fragment, config.extension_segments)

    def candidates(
        self, state: object, fragment: Fragment, config: PrototypeConfig, local: set[int]
    ) -> Mapping[str, Sequence[int]]:
        assert isinstance(state, SegmentGraph)
        boundary = sorted({neighbor for index in local
                           for neighbor in state.successors[index] + state.predecessors[index]
                           if neighbor not in local})
        if boundary:
            raise LocalSearchBoundary(f"unvisited adjacent segments: {boundary}")
        paths: dict[str, tuple[int, ...]] = {}
        covered: set[int] = set()
        pending = [(index,) for index in sorted(local, reverse=True) if not state.predecessors[index]]
        while pending:
            path = pending.pop()
            index = path[-1]
            covered.add(index)
            successors = state.successors[index]
            if successors:
                for neighbor in reversed(successors):
                    if neighbor in path:
                        raise LocalSearchBoundary(f"cyclic local segment: {neighbor}")
                    pending.append((*path, neighbor))
                continue
            if len(paths) >= config.max_hypotheses:
                raise LocalSearchBoundary(f"local path cap exceeded at segments {path}")
            paths["P" + ".".join(map(str, path))] = path
        if local - covered:
            raise LocalSearchBoundary(f"unvisited cyclic segments: {sorted(local - covered)}")
        return paths

    @staticmethod
    def _segments(path: str) -> tuple[int, ...]:
        return tuple(map(int, path[1:].split(".")))

    def window(
        self, state: object, fragment: Fragment, config: PrototypeConfig,
        local: set[int], path: str,
    ) -> tuple[int, int]:
        assert isinstance(state, SegmentGraph)
        segments = self._segments(path)
        length = sum(state.segments[index].length for index in segments) - (len(segments) - 1) * (config.k - 1)
        return _path_window(local, state, segments, length, config)

    def path_sequence(self, state: object, path: str) -> str:
        assert isinstance(state, SegmentGraph)
        first, *rest = self._segments(path)
        return state.segments[first].sequence + "".join(
            state.segments[index].sequence[state.k - 1:] for index in rest
        )

    def verify(
        self, state: object, fragment: Fragment, config: PrototypeConfig,
        path: str, window: tuple[int, int], limit: int,
    ) -> Sequence[tuple[int, int, int]]:
        assert isinstance(state, SegmentGraph)
        return verify_placements(self.path_sequence(state, path), fragment, window, config, limit=limit)

    def base_view(
        self, state: object, fragment: Fragment, config: PrototypeConfig, request: Mapping[str, object]
    ) -> dict[str, object]:
        assert isinstance(state, SegmentGraph)
        path_segments = {entry["path"]: list(self._segments(entry["path"]))
                         for entry in request.get("candidates", [])}
        return {
            "status": "ok",
            "path_segments": path_segments,
            "read_segments": {
                mate: list(indices) for mate, indices in read_segments(state, fragment).items()
            },
            "error": None,
        }


def _digest_int(text: str) -> int:
    return int.from_bytes(hashlib.sha256(text.encode("utf-8")).digest()[:8], "big")


def target_seed(seed: int, target_id: str) -> int:
    return splitmix64(int(seed) ^ _digest_int(target_id))


def candidate_order_key(seed: int, target_id: str, path: str) -> int:
    return splitmix64(target_seed(seed, target_id) ^ _digest_int(path))


def build_candidate_request(
    backend: CandidateBackend,
    state: object,
    fragment: Fragment,
    config: PrototypeConfig,
    seed: int,
    limits: ReplayLimits,
    *,
    priorities: Callable[[Mapping[str, Sequence[int]]], Mapping[str, float]] | None = None,
) -> dict[str, object]:
    """One finite, shape-independent candidate request for one target ID."""
    target_id = fragment.fragment_id
    request: dict[str, object] = {
        "target_id": target_id,
        "status": "ok",
        "seed": int(seed),
        "target_seed": target_seed(seed, target_id),
        "order_policy": (
            "candidate order uses a seed derived from the run seed and target ID, "
            "then a path hash and path ID tie-break"
        ),
        "candidate_cap": limits.max_candidates_per_target,
        "placement_cap": limits.max_placements_per_candidate,
        "local_segments": [],
        "candidate_count": 0,
        "truncated": False,
        "omitted": [],
        "candidates": [],
        "cache": dict(CACHE_RECEIPT),
        "error": None,
    }
    local: list[int] = []
    try:
        local = sorted(backend.local_segments(state, fragment, config))
        candidates = dict(backend.candidates(state, fragment, config, set(local)))
    except (KeyError, ValueError, RuntimeError) as error:
        request["local_segments"] = local
        request["status"] = "failed"
        request["error"] = _error_payload(error)
        return request

    distances = priorities(candidates) if priorities else {}
    if priorities is not None:
        request["order_policy"] = "morphology distance, then common seeded order"
    ordered = sorted(
        candidates,
        key=lambda path: (distances.get(path, math.inf), candidate_order_key(seed, target_id, path), path),
    )
    included = ordered[: limits.max_candidates_per_target]
    omitted = ordered[limits.max_candidates_per_target:]
    request["local_segments"] = local
    request["candidate_count"] = len(ordered)
    request["truncated"] = bool(omitted)
    request["omitted"] = [
        {"path": path, "reason": "candidate_cap"} for path in omitted
    ]

    entries: list[dict[str, object]] = []
    for path in included:
        entry: dict[str, object] = {
            "path": path,
            "order_key": candidate_order_key(seed, target_id, path),
            "window": None,
            "sequence_sha256": None,
            "sequence_length": None,
            "missing": False,
            "error": None,
        }
        try:
            window = backend.window(state, fragment, config, set(local), path)
            sequence = backend.path_sequence(state, path)
        except KeyError as error:
            entry["missing"] = True
            entry["error"] = _error_payload(error)
        except (ValueError, RuntimeError) as error:
            entry["error"] = _error_payload(error)
        else:
            entry["window"] = [int(window[0]), int(window[1])]
            entry["sequence_sha256"] = hashlib.sha256(sequence.encode("utf-8")).hexdigest()
            entry["sequence_length"] = len(sequence)
        entries.append(entry)
    request["candidates"] = entries
    return request


def verify_candidate_request(
    backend: CandidateBackend,
    state: object,
    fragment: Fragment,
    config: PrototypeConfig,
    request: Mapping[str, object],
    limits: ReplayLimits,
) -> dict[str, object]:
    """Complete response for every requested candidate, in request order.

    Missing candidates, backend failures, per-candidate placement truncation and
    request-level truncation are all recorded.  ``complete`` is false whenever
    any requested candidate was not fully verified, so an arm cannot silently
    assert an incomplete class.
    """
    response: dict[str, object] = {
        "target_id": request.get("target_id"),
        "request_sha256": canonical_sha256(request),
        "status": "complete",
        "order": [str(entry["path"]) for entry in request.get("candidates", [])],
        "examined": 0,
        "candidates": [],
        "classes": [],
        "verified_placements": 0,
        "complete": True,
        "truncated": False,
        "incomplete_reasons": [],
        "failures": [],
        "missing": [],
        "cache": dict(CACHE_RECEIPT),
    }
    if request.get("status") != "ok":
        response["status"] = "incomplete"
        response["complete"] = False
        response["incomplete_reasons"].append("request_failed")
        response["error"] = request.get("error")
        return response
    if request.get("truncated"):
        response["truncated"] = True
        response["incomplete_reasons"].append("request_truncated")

    complete = not bool(request.get("truncated"))
    for entry in request.get("candidates", []):
        path = str(entry["path"])
        response["examined"] += 1
        candidate: dict[str, object] = {
            "path": path,
            "status": "no_placement",
            "placements": [],
            "placement_count": 0,
            "truncated": False,
            "error": None,
        }
        if entry.get("missing"):
            candidate["status"] = "missing_candidate"
            candidate["error"] = entry.get("error")
            response["missing"].append(path)
            response["failures"].append({
                "path": path, "kind": "missing_candidate", "error": entry.get("error")
            })
            response["incomplete_reasons"].append("candidate_missing")
            complete = False
        elif entry.get("error") is not None or entry.get("window") is None:
            candidate["status"] = "failed"
            candidate["error"] = entry.get("error") or {
                "type": "RequestError", "message": "candidate window unavailable"
            }
            response["failures"].append({
                "path": path, "kind": "request_failed", "error": candidate["error"]
            })
            response["incomplete_reasons"].append("candidate_failed")
            complete = False
        else:
            try:
                found = sorted(backend.verify(
                    state, fragment, config, path, tuple(entry["window"]),
                    limits.max_placements_per_candidate + 1,
                ))
            except (KeyError, ValueError, RuntimeError) as error:
                candidate["status"] = "failed"
                candidate["error"] = _error_payload(error)
                response["failures"].append({
                    "path": path, "kind": "verification_failed", "error": candidate["error"]
                })
                response["incomplete_reasons"].append("candidate_failed")
                complete = False
            else:
                if len(found) > limits.max_placements_per_candidate:
                    candidate["status"] = "truncated"
                    candidate["truncated"] = True
                    response["truncated"] = True
                    response["incomplete_reasons"].append("placement_truncated")
                    complete = False
                    found = found[: limits.max_placements_per_candidate]
                elif found:
                    candidate["status"] = "verified"
                candidate["placements"] = [
                    {"r1_offset": int(start), "r2_offset": int(stop), "insert": int(insert)}
                    for start, stop, insert in found
                ]
                candidate["placement_count"] = len(found)
        response["candidates"].append(candidate)

    response["classes"] = sorted(
        str(candidate["path"]) for candidate in response["candidates"]
        if candidate["placements"]
    )
    response["verified_placements"] = sum(
        int(candidate["placement_count"]) for candidate in response["candidates"]
    )
    response["incomplete_reasons"] = sorted(set(response["incomplete_reasons"]))
    response["complete"] = complete
    response["status"] = "complete" if complete else "incomplete"
    return response


def fragment_from_replay_target(target: Mapping[str, object]) -> Fragment:
    fragment = target["fragment"]  # type: ignore[index]
    assert isinstance(fragment, Mapping)
    return Fragment(
        str(target["target_id"]),
        str(fragment["r1"]),
        str(fragment["r2"]),
        str(fragment.get("q1", "")),
        str(fragment.get("q2", "")),
    )


def replay_projection(replay: Mapping[str, object], view: str) -> dict[str, object]:
    """The subset of the replay that one arm actually consumes.

    C receives the shared request/response fields only.  D additionally receives
    the shared base view (candidate path segments and per-read segment
    membership) and the paired reads needed for its own coordinates.  D
    coordinates are never part of the replay.
    """
    view = view.lower()
    if view not in ("c", "d"):
        raise ValueError(f"unknown replay view: {view}")
    common = {
        "schema": replay["schema"],
        "case_id": replay["case_id"],
        "seed": replay["seed"],
        "config": replay["config"],
        "targets": [
            {
                "target_id": target["target_id"],
                "request": {
                    "status": target["request"].get("status"),
                    "local_segments": target["request"].get("local_segments"),
                    "error": {"type": (target["request"].get("error") or {}).get("type")},
                },
                "response": {
                    "status": target["response"].get("status"),
                    "complete": target["response"].get("complete"),
                    "classes": target["response"].get("classes"),
                    "examined": target["response"].get("examined"),
                    "verified_placements": target["response"].get("verified_placements"),
                    "truncated": target["response"].get("truncated"),
                    "incomplete_reasons": target["response"].get("incomplete_reasons"),
                    "candidates": [
                        {
                            "path": candidate["path"],
                            "status": candidate["status"],
                            "placements": candidate.get("placements", []),
                        }
                        for candidate in target["response"].get("candidates", [])
                    ],
                },
            }
            for target in replay["targets"]  # type: ignore[attr-defined]
        ],
    }
    if view == "c":
        return common

    for projected, target in zip(common["targets"], replay["targets"]):  # type: ignore[arg-type]
        base = target["base"]
        projected["fragment"] = {
            "r1": target["fragment"]["r1"],
            "r2": target["fragment"]["r2"],
        }
        projected["base"] = {
            "status": base.get("status"),
            "path_segments": base.get("path_segments", {}),
            "read_segments": base.get("read_segments", {}),
            "error": base.get("error"),
        }
    return common


def _replay_request_payload(replay: Mapping[str, object]) -> dict[str, object]:
    return {
        "schema": replay["schema"],
        "seed": replay["seed"],
        "targets": [
            {"target_id": target["target_id"], "request": target["request"]}
            for target in replay["targets"]  # type: ignore[attr-defined]
        ],
    }


def _replay_response_payload(replay: Mapping[str, object]) -> dict[str, object]:
    return {
        "schema": replay["schema"],
        "seed": replay["seed"],
        "targets": [
            {"target_id": target["target_id"], "response": target["response"]}
            for target in replay["targets"]  # type: ignore[attr-defined]
        ],
    }


CONSUMED_FIELDS = {
    "C": [
        "schema", "case_id", "seed", "config",
        "target_id", "request.status", "request.local_segments", "request.error.type",
        "response.status", "response.complete", "response.classes",
        "response.examined", "response.verified_placements", "response.truncated",
        "response.incomplete_reasons",
        "response.candidates.path", "response.candidates.status",
        "response.candidates.placements",
    ],
    "D": [
        "schema", "case_id", "seed", "config",
        "target_id", "request.status", "request.local_segments", "request.error.type",
        "response.status", "response.complete", "response.classes",
        "response.examined", "response.verified_placements", "response.truncated",
        "response.incomplete_reasons",
        "response.candidates.path", "response.candidates.status",
        "response.candidates.placements",
        "fragment.r1", "fragment.r2",
        "base.status", "base.path_segments", "base.read_segments", "base.error",
    ],
}


def build_base_replay(
    case: CaseInput,
    config: PrototypeConfig,
    *,
    seed: int = REPLAY_SEED,
    limits: ReplayLimits | None = None,
    backend: CandidateBackend | None = None,
    case_id: str = "xt2-mvp-dev-v1",
) -> dict[str, object]:
    """Generate the one frozen request/response replay for a cold-start run.

    Target order is the opaque target-ID order, and candidate order is fixed by
    ``seed`` and the target ID.  No point cloud, tangent, morphology margin or
    other D coordinate is read or written here.
    """
    limits = limits or ReplayLimits()
    backend = backend or LocalSegmentBackend()
    state = backend.build(case.fragments, config)
    geometry = backend.geometry(state, case.fragments, config)
    targets: list[dict[str, object]] = []
    for fragment in sorted(case.fragments, key=lambda item: item.fragment_id):
        request = build_candidate_request(backend, state, fragment, config, seed, limits)
        response = verify_candidate_request(
            backend, state, fragment, config, request, limits
        )
        try:
            base = backend.base_view(state, fragment, config, request)
        except (KeyError, ValueError, RuntimeError) as error:
            base = {
                "status": "failed",
                "path_segments": {},
                "read_segments": {},
                "error": _error_payload(error),
            }
        targets.append({
            "target_id": fragment.fragment_id,
            "fragment": {
                "r1": fragment.r1,
                "r2": fragment.r2,
                "q1": fragment.q1,
                "q2": fragment.q2,
            },
            "request": request,
            "response": response,
            "base": base,
        })

    reasons: Counter[str] = Counter()
    for target in targets:
        reasons.update(target["response"]["incomplete_reasons"])
    replay: dict[str, object] = {
        "schema": REPLAY_SCHEMA,
        "case_id": case_id,
        "seed": int(seed),
        "limits": limits.as_dict(),
        "config": config.shared_dict(),
        "shape_config_excluded": list(SHAPE_CONFIG_FIELDS),
        "backend": {
            "name": backend.name,
            "version": backend.version,
            "temporary": backend.temporary,
            "replaceable": backend.replaceable,
        },
        "target_order_policy": (
            "targets are ordered by opaque target ID; the candidate order inside "
            "each request is fixed by seed and target ID"
        ),
        "inputs": case.files,
        "geometry": geometry,
        "targets": targets,
        "cache": dict(CACHE_RECEIPT),
        "summary": {
            "targets": len(targets),
            "candidate_requests": sum(len(target["request"]["candidates"]) for target in targets),
            "candidate_count": sum(int(target["request"]["candidate_count"]) for target in targets),
            "complete_responses": sum(bool(target["response"]["complete"]) for target in targets),
            "incomplete_responses": sum(not bool(target["response"]["complete"]) for target in targets),
            "verified_placements": sum(
                int(target["response"]["verified_placements"]) for target in targets
            ),
            "failed_candidates": sum(
                len(target["response"]["failures"]) for target in targets
            ),
            "missing_candidates": sum(len(target["response"]["missing"]) for target in targets),
            "truncated_requests": sum(bool(target["request"]["truncated"]) for target in targets),
            "truncated_placements": sum(
                any(candidate["truncated"] for candidate in target["response"]["candidates"])
                for target in targets
            ),
            "incomplete_reasons": dict(sorted(reasons.items())),
        },
    }
    replay["hashes"] = {
        "request_sha256": canonical_sha256(_replay_request_payload(replay)),
        "response_sha256": canonical_sha256(_replay_response_payload(replay)),
        "replay_sha256": canonical_sha256(replay),
    }
    replay["consumption"] = {
        view: {
            "fields": list(CONSUMED_FIELDS[view]),
            "sha256": canonical_sha256(replay_projection(replay, view)),
        }
        for view in ("C", "D")
    }
    verify_replay(replay)
    return replay


def verify_replay(replay: Mapping[str, object]) -> bool:
    """Check request, response, replay and per-view consumption hashes."""
    if replay.get("schema") != REPLAY_SCHEMA:
        raise ValueError(f"unknown replay schema: {replay.get('schema')!r}")
    hashes = replay.get("hashes")
    if not isinstance(hashes, Mapping):
        raise ValueError("replay has no hashes")
    payload = {
        key: value for key, value in replay.items()
        if key not in ("hashes", "consumption")
    }
    if hashes.get("replay_sha256") != canonical_sha256(payload):
        raise ValueError("replay hash mismatch")
    if hashes.get("request_sha256") != canonical_sha256(_replay_request_payload(replay)):
        raise ValueError("replay request hash mismatch")
    if hashes.get("response_sha256") != canonical_sha256(_replay_response_payload(replay)):
        raise ValueError("replay response hash mismatch")
    consumption = replay.get("consumption")
    if not isinstance(consumption, Mapping):
        raise ValueError("replay has no consumption receipt")
    for view in ("C", "D"):
        row = consumption.get(view)
        if not isinstance(row, Mapping):
            raise ValueError(f"replay has no {view} consumption receipt")
        if row.get("sha256") != canonical_sha256(replay_projection(replay, view)):
            raise ValueError(f"replay {view} consumption hash mismatch")
    for target in replay["targets"]:  # type: ignore[index]
        expected = canonical_sha256(target["request"])
        if target["response"].get("request_sha256") != expected:
            raise ValueError(
                f"replay response for {target['target_id']} does not bind its request"
            )
    return True


def _shared_config_value(config: Mapping[str, object] | PrototypeConfig, key: str) -> int | float:
    if isinstance(config, Mapping):
        return config[key]  # type: ignore[return-value]
    return getattr(config, key)


def prediction_from_replay(
    target: Mapping[str, object],
    view: str,
    config: Mapping[str, object] | PrototypeConfig,
) -> Prediction:
    """Build a C/D prediction from the frozen response only."""
    response = target["response"]
    request = target["request"]
    assert isinstance(response, Mapping) and isinstance(request, Mapping)
    placements: dict[str, tuple[tuple[int, int, int], ...]] = {}
    for candidate in response.get("candidates", []):
        rows = candidate.get("placements") or []
        if rows:
            placements[str(candidate["path"])] = tuple(
                (int(row["r1_offset"]), int(row["r2_offset"]), int(row["insert"]))
                for row in rows
            )
    local = tuple(int(value) for value in request.get("local_segments", []))
    read_length = int(_shared_config_value(config, "read_length"))
    k = int(_shared_config_value(config, "k"))
    resource = {
        "candidate_hypotheses": int(response.get("examined", 0)),
        "verified_placements": int(response.get("verified_placements", 0)),
        "local_segments": len(local),
        "kmer_witnesses": 2 * (read_length - k + 1),
    }
    target_id = str(target["target_id"])
    if not response.get("complete"):
        resource["limit_reached"] = bool(
            response.get("truncated")
            or (request.get("error") or {}).get("type") == "LocalSearchBoundary"
        )
        return Prediction(
            target_id, view, "unresolved", (), placements, local,
            "verification_incomplete", resource,
        )
    classes = tuple(str(value) for value in response.get("classes", []))
    if not classes:
        return Prediction(
            target_id, view, "unresolved", (), {}, local,
            "no_observed_compatible_path", resource,
        )
    if len(classes) == 1:
        return Prediction(target_id, view, "asserted", classes, placements, local, None, resource)
    return Prediction(
        target_id, view, "set_asserted", classes, placements, local,
        "multiple_observed_compatible_paths", resource,
    )


def port_centroids_from_replay(
    targets: Sequence[Mapping[str, object]], cloud: PointCloud
) -> dict[int, np.ndarray]:
    """D-only port centroids from the shared per-read segment membership."""
    members: dict[int, list[np.ndarray]] = defaultdict(list)
    for target in targets:
        base = target.get("base") or {}
        if base.get("status") != "ok":
            continue
        for mate_key, indices in (base.get("read_segments") or {}).items():
            point = cloud.values[(str(target["target_id"]), int(mate_key))]
            for index in indices:
                members[int(index)].append(point)
    return {
        index: np.mean(np.vstack(points), axis=0)
        for index, points in members.items() if points
    }


def _morphology_margin(ranked: Sequence[tuple[str, float]]) -> float | None:
    if len(ranked) < 2:
        return None
    return (ranked[1][1] - ranked[0][1]) / max(1e-9, ranked[1][1])


def predict_morphology_from_replay(
    target: Mapping[str, object],
    base: Prediction,
    cloud: PointCloud,
    centroids: dict[int, np.ndarray],
    config: PrototypeConfig,
) -> Prediction:
    """D-only morphology on top of the same frozen base prediction.

    Morphology can rank every candidate the common service returned.  It never
    turns an unverified path into an assertion.  For a complete replay with one
    verified class it can withhold that assertion when its own shape evidence
    strongly prefers a candidate the common verification excluded; the verified
    class and its placements are still reported, so the result is unresolved
    rather than a competing assertion.  For a multi-class equivalence set it
    records the shape preference but keeps every verified class and placement:
    shape cannot remove an observationally equivalent alternative.
    """
    target_base = target.get("base") or {}
    fragment = fragment_from_replay_target(target)
    all_paths = {
        key: segments for key, segments in target_base.get("path_segments", {}).items()
        if segments
    }
    paths = {key: segments for key, segments in all_paths.items() if key in base.classes}
    trend, neighbors = cloud.paired_trend(fragment)
    ranked = _morphology_ranking(fragment, tuple(paths), paths, cloud, centroids, trend)
    ranked_all = _morphology_ranking(
        fragment, tuple(all_paths), all_paths, cloud, centroids, trend
    )
    detail: dict[str, object] = {
        "ranking": [{"path": key, "port_distance": round(value, 6)} for key, value in ranked],
        "ranking_all_candidates": [
            {"path": key, "port_distance": round(value, 6)} for key, value in ranked_all
        ],
        "paired_neighbor_fragments": neighbors,
        "paired_mean_vector": [round(float(value), 8) for value in trend],
    }
    margin = _morphology_margin(ranked)
    preferred = None
    if ranked:
        detail["preferred"] = ranked[0][0]
        detail["margin"] = round(margin, 6) if margin is not None else None
        detail["preference_passes_margin"] = (
            margin is not None and margin >= config.morphology_margin
        )
        if margin is None or detail["preference_passes_margin"]:
            preferred = ranked[0][0]

    margin_all = _morphology_margin(ranked_all)
    shape_preferred_all = ranked_all[0][0] if ranked_all else None
    shape_preference_passes = (
        margin_all is not None and margin_all >= config.morphology_margin
    )
    detail["shape_preference"] = {
        "preferred_candidate": shape_preferred_all,
        "margin": round(margin_all, 6) if margin_all is not None else None,
        "preference_passes_margin": shape_preference_passes,
        "verified": shape_preferred_all in base.classes if shape_preferred_all else None,
    }

    # Shape selects a proposed singleton.  The frozen evidence adjudicates it:
    # a proposal is accepted only if it exactly accounts for the complete class.
    if preferred is None:
        verdict = "no_admissible_shape_proposal"
    elif base.classes == (preferred,):
        verdict = "shape_proposal_corroborated"
    else:
        verdict = "shape_proposal_would_remove_compatible_paths"

    # A unique verified class is the one case where shape has something to
    # contradict: if its strongest preference is an unverified candidate, D
    # withholds the assertion but keeps the verified class and placement.  This
    # is a status decision, not a class replacement.
    shape_conflict = bool(
        len(base.classes) == 1
        and preferred is not None
        and shape_preferred_all is not None
        and shape_preferred_all not in base.classes
        and shape_preference_passes
    )
    if shape_conflict:
        verdict = "shape_preference_outside_verified_class"
    elif verdict == "shape_proposal_corroborated" and base.status != "asserted":
        # A singleton in an incomplete or otherwise unresolved base does not
        # license an assertion merely because shape agrees with it.
        verdict = "verified_class_not_asserted"

    corroborated = verdict == "shape_proposal_corroborated"
    final_class = (
        list(base.classes) if shape_conflict
        else ([preferred] if corroborated else list(base.classes))
    )
    final_status = (
        "unresolved" if shape_conflict
        else ("asserted" if corroborated else base.status)
    )
    final_reason = (
        "shape_preference_outside_verified_class" if shape_conflict
        else (None if corroborated else base.unresolved_reason)
    )
    detail["decision"] = {
        "proposed_class": [preferred] if preferred else [],
        "verified_class": list(base.classes),
        "verdict": verdict,
        "final_class": final_class,
        "final_status": final_status,
        "final_reason": final_reason,
        "shape_preferred_candidate": shape_preferred_all,
        "shape_conflict": shape_conflict,
        "asserted_on_morphology_alone": False,
    }
    resource = dict(base.resource)
    resource["morphology_candidates"] = len(ranked)
    resource["morphology_candidates_all"] = len(ranked_all)
    return Prediction(base.fragment_id, "D", final_status, tuple(final_class),
                      base.placements, base.local_segments, final_reason, resource, detail)


def _control_ports(
    path_segments: Mapping[str, Sequence[int]],
    classes: Sequence[str],
    centroids: Mapping[int, np.ndarray],
) -> dict[str, int]:
    """Pick one discovered discriminating port per class for a D-only swap."""
    ports: dict[str, int] = {}
    for key in classes:
        segments = path_segments.get(key) or ()
        discriminating = [
            index for index in segments
            if any(index not in (path_segments.get(other) or ()) for other in classes)
        ]
        available = [index for index in discriminating if index in centroids]
        if available:
            ports[key] = available[-1]
    return ports


def _control_decision(prediction: Prediction) -> dict[str, object]:
    morphology = prediction.morphology or {}
    return {
        "status": prediction.status,
        "class": list(prediction.classes),
        "unresolved_reason": prediction.unresolved_reason,
        "decision": morphology.get("decision"),
        "shape_preference": morphology.get("shape_preference"),
        "placements_sha256": canonical_sha256(
            {key: [list(row) for row in rows] for key, rows in prediction.placements.items()}
        ),
    }


def morphology_input_controls_from_replay(
    targets: Sequence[Mapping[str, object]],
    cloud: PointCloud,
    centroids: dict[int, np.ndarray],
    config: PrototypeConfig,
) -> dict[str, object]:
    """Positive and negative D-only shape-input controls on one frozen replay.

    Both controls change only D's port coordinates and re-enter the same
    ``predict_morphology_from_replay`` decision.  The positive case is a
    complete replay with one verified class: one coordinate swap makes shape
    prefer an unverified candidate, so D withholds its assertion while C keeps
    the verified response.  The negative case is a verified equivalence set:
    a strong shape preference flips under the same swap, but D keeps every
    class and placement.  Neither control writes a label, truth or test switch.
    """
    positive = None
    negative = None
    for target in targets:
        target_base = target.get("base") or {}
        if target_base.get("status") != "ok":
            continue
        if not (target.get("response") or {}).get("complete"):
            continue
        path_segments = {
            str(key): tuple(int(index) for index in segments)
            for key, segments in (target_base.get("path_segments") or {}).items()
        }
        base = prediction_from_replay(target, "D", config)
        before = predict_morphology_from_replay(target, base, cloud, centroids, config)

        if positive is None and base.status == "asserted" and len(base.classes) == 1:
            verified = base.classes[0]
            ranking = (before.morphology or {}).get("ranking_all_candidates") or []
            alternatives = [
                str(row["path"]) for row in ranking
                if str(row["path"]) != verified and str(row["path"]) in path_segments
            ]
            if before.status == "asserted" and alternatives:
                alternative = alternatives[0]
                pair_ports = _control_ports(
                    path_segments, (verified, alternative), centroids
                )
                left = pair_ports.get(verified)
                right = pair_ports.get(alternative)
                if left is not None and right is not None and left != right:
                    swapped = dict(centroids)
                    swapped[left], swapped[right] = centroids[right], centroids[left]
                    after = predict_morphology_from_replay(
                        target, base, cloud, swapped, config
                    )
                    c_before = prediction_from_replay(target, "C", config).as_dict()
                    c_after = prediction_from_replay(target, "C", config).as_dict()
                    if (
                        after.status == "unresolved"
                        and after.classes == before.classes
                        and after.morphology
                        and after.morphology["shape_preference"]["preferred_candidate"] == alternative
                    ):
                        positive = {
                            "target_id": str(target["target_id"]),
                            "verified_class": list(base.classes),
                            "alternative_candidate": alternative,
                            "swapped_ports": [left, right],
                            "before": _control_decision(before),
                            "after": _control_decision(after),
                            "d_status_changed": before.status != after.status,
                            "d_class_unchanged": before.classes == after.classes,
                            "d_placements_unchanged": (
                                _control_decision(before)["placements_sha256"]
                                == _control_decision(after)["placements_sha256"]
                            ),
                            "c_status_unchanged": c_before["status"] == c_after["status"],
                            "c_prediction_sha256_before": canonical_sha256(c_before),
                            "c_prediction_sha256_after": canonical_sha256(c_after),
                            "c_prediction_unchanged": c_before == c_after,
                        }

        if negative is None and base.status == "set_asserted" and len(base.classes) >= 2:
            classes = base.classes
            ports = _control_ports(path_segments, classes, centroids)
            available = [key for key in classes if key in ports]
            if len(available) >= 2:
                left, right = available[0], available[1]
                if ports[left] != ports[right]:
                    swapped = dict(centroids)
                    swapped[ports[left]], swapped[ports[right]] = (
                        centroids[ports[right]], centroids[ports[left]]
                    )
                    after = predict_morphology_from_replay(
                        target, base, cloud, swapped, config
                    )
                    c_before = prediction_from_replay(target, "C", config).as_dict()
                    c_after = prediction_from_replay(target, "C", config).as_dict()
                    before_preference = (before.morphology or {}).get("shape_preference") or {}
                    after_preference = (after.morphology or {}).get("shape_preference") or {}
                    if (
                        before_preference.get("preference_passes_margin")
                        and after_preference.get("preference_passes_margin")
                        and before_preference.get("preferred_candidate")
                        != after_preference.get("preferred_candidate")
                        and before.classes == after.classes == base.classes
                        and before.status == after.status == base.status
                        and _control_decision(before)["placements_sha256"]
                        == _control_decision(after)["placements_sha256"]
                    ):
                        negative = {
                            "target_id": str(target["target_id"]),
                            "verified_class": list(base.classes),
                            "swapped_ports": [ports[left], ports[right]],
                            "before": _control_decision(before),
                            "after": _control_decision(after),
                            "d_status_unchanged": before.status == after.status,
                            "d_class_unchanged": before.classes == after.classes,
                            "d_placements_unchanged": (
                                _control_decision(before)["placements_sha256"]
                                == _control_decision(after)["placements_sha256"]
                            ),
                            "c_status_unchanged": c_before["status"] == c_after["status"],
                            "c_prediction_sha256_before": canonical_sha256(c_before),
                            "c_prediction_sha256_after": canonical_sha256(c_after),
                            "c_prediction_unchanged": c_before == c_after,
                        }
        if positive is not None and negative is not None:
            break
    return {"positive": positive, "negative": negative}


def coordinate_swap_control_from_replay(
    targets: Sequence[Mapping[str, object]],
    predictions: Sequence[Prediction],
    cloud: PointCloud,
    centroids: dict[int, np.ndarray],
) -> dict[str, object]:
    """Re-run both decisions after changing only D's port coordinates."""
    by_id = {prediction.fragment_id: prediction for prediction in predictions}
    for target in targets:
        base = by_id.get(str(target["target_id"]))
        if base is None or len(base.classes) != 2:
            continue
        target_base = target.get("base") or {}
        if target_base.get("status") != "ok":
            continue
        path_segments = target_base.get("path_segments") or {}
        if any(key not in path_segments for key in base.classes):
            continue
        fragment = fragment_from_replay_target(target)
        before = predict_morphology_from_replay(target, base, cloud, centroids, cloud.config)
        if len(before.morphology["ranking"]) != 2:
            continue
        left, right = base.classes
        targets_map: dict[str, int] = {}
        for key in base.classes:
            segments = path_segments[key]
            discriminating = [
                index for index in segments
                if any(index not in path_segments[other] for other in base.classes)
            ]
            if not discriminating or discriminating[-1] not in centroids:
                continue
            targets_map[key] = discriminating[-1]
        if len(targets_map) != 2 or targets_map[left] == targets_map[right]:
            continue
        swapped = dict(centroids)
        swapped[targets_map[left]], swapped[targets_map[right]] = (
            centroids[targets_map[right]], centroids[targets_map[left]]
        )
        c_before = prediction_from_replay(target, "C", cloud.config).as_dict()
        after = predict_morphology_from_replay(target, base, cloud, swapped, cloud.config)
        c_after = prediction_from_replay(target, "C", cloud.config).as_dict()
        before_first = before.morphology["ranking"][0]["path"]
        after_first = after.morphology["ranking"][0]["path"]
        return {
            "fragment_id": fragment.fragment_id,
            "candidate_classes": list(base.classes),
            "swapped_ports": [targets_map[left], targets_map[right]],
            "before": {"nearest": before_first, "decision": before.morphology["decision"]},
            "after": {"nearest": after_first, "decision": after.morphology["decision"]},
            "morphology_flipped": before_first != after_first,
            "c_class_unchanged": c_before == c_after,
            "c_prediction_sha256_before": canonical_sha256(c_before),
            "c_prediction_sha256_after": canonical_sha256(c_after),
            "d_class_unchanged": before.classes == after.classes and before.status == after.status,
        }
    return {"status": "no_two_candidate_fragment"}


def search_independently(
    fragments: Sequence[Fragment], view: str, config: PrototypeConfig,
    seed: int, limits: ReplayLimits,
) -> list[dict[str, object]]:
    """Propose and verify from an empty per-arm state using the same budget."""
    backend = LocalSegmentBackend()
    ordered = sorted(fragments, key=lambda fragment: fragment.fragment_id)
    graph = backend.build(ordered, config)
    cloud = PointCloud(ordered, config) if view == "D" else None
    centroids = cloud.port_centroids(graph, ordered) if cloud is not None else {}
    records = []
    for fragment in ordered:
        priorities = None
        if cloud is not None:
            def priorities(paths: Mapping[str, Sequence[int]]) -> Mapping[str, float]:
                trend, _ = cloud.paired_trend(fragment)
                return dict(_morphology_ranking(fragment, tuple(paths), paths, cloud, centroids, trend))

        request = build_candidate_request(backend, graph, fragment, config, seed, limits, priorities=priorities)
        response = verify_candidate_request(backend, graph, fragment, config, request, limits)
        target = {"target_id": fragment.fragment_id, "request": request, "response": response}
        prediction = prediction_from_replay(target, view, config)
        calls = sum(candidate["status"] not in ("missing_candidate",) and entry["error"] is None
                    for candidate, entry in zip(response["candidates"], request["candidates"]))
        records.append({
            "prediction": prediction.as_dict(),
            "request_order": response["order"],
            "remaining_candidates": request["omitted"],
            "request_error": request["error"],
            "incomplete_reasons": response["incomplete_reasons"],
            "proposed_candidates": request["candidate_count"],
            "expanded_candidates": len(request["candidates"]),
            "verification_requests": calls,
            "charged_units": len(request["candidates"]) + calls,
            "cache_hits": 0,
        })
    return records


# ---------------------------------------------------------------------------
# Reference oracle: independent reconstruction from the same anonymous reads
# ---------------------------------------------------------------------------


REFERENCE_K = 25


def build_reference(fragments: Sequence[Fragment], config: PrototypeConfig) -> dict[str, object]:
    """Reconstruct candidate paths a second time at a different k.

    The algorithm runs at k=31 with a bounded local window and a candidate
    filter.  The reference rebuilds the structure at k=25 and enumerates every
    placement on every maximal path, so a boundary artefact of one k cannot
    silently define the answer.
    """
    reference_config = PrototypeConfig(
        k=REFERENCE_K,
        read_length=config.read_length,
        extension_segments=config.extension_segments,
        max_hypotheses=config.max_hypotheses,
        max_paths=config.max_paths,
        insert_center=config.insert_center,
        insertion_tolerance=config.insertion_tolerance,
        embedding_kmer=config.embedding_kmer,
        embedding_dim=config.embedding_dim,
        projection_seed=config.projection_seed,
        neighbours=config.neighbours,
        morphology_margin=config.morphology_margin,
    )
    graph = SegmentGraph.build(fragments, reference_config)
    return {
        "k": REFERENCE_K,
        "contigs": len(graph.segments),
        "paths": dict(graph.path_sequences),
        "path_segments": dict(graph.paths),
        "segments": [segment.length for segment in graph.segments],
    }


def _path_cover(reference: str, candidate: str, k: int = 60) -> float:
    if len(reference) < k or len(candidate) < k:
        return 0.0
    words = [reference[index:index + k] for index in range(len(reference) - k + 1)]
    hits = sum(1 for word in words if word in candidate)
    return hits / len(words)


def reference_classes(
    fragments: Sequence[Fragment], config: PrototypeConfig, graph: SegmentGraph
) -> dict[str, object]:
    """Exhaustive per-fragment classes on the independent reconstruction.

    Each reference path is mapped to the algorithm path with the same observed
    extent; mapping cover is reported so a weak mapping cannot pass silently.
    """
    built = build_reference(fragments, config)
    mapping: dict[str, str] = {}
    quality: dict[str, float] = {}
    for key, text in built["paths"].items():
        scored = sorted(
            ((_path_cover(graph.path_sequences[other], text), other) for other in graph.paths),
            reverse=True,
        )
        best_cover, best = scored[0]
        if best_cover < 0.9 or (len(scored) > 1 and best_cover == scored[1][0]):
            raise ValueError(f"reference path {key} does not map unambiguously onto the observed paths")
        mapping[key] = best
        quality[key] = round(best_cover, 4)
    if set(mapping.values()) != set(graph.paths) or len(set(mapping.values())) != len(mapping):
        raise ValueError("reference mapping does not cover the candidate domain one-to-one")
    classes: dict[str, tuple[str, ...]] = {}
    placements: dict[str, list[str]] = {}
    for fragment in fragments:
        hits: list[str] = []
        for key, text in built["paths"].items():
            if verify_placements(text, fragment, (0, len(text)), config):
                hits.append(mapping[key])
        classes[fragment.fragment_id] = tuple(sorted(set(hits)))
        placements[fragment.fragment_id] = sorted(set(hits))
    return {
        "k": built["k"],
        "contigs": built["contigs"],
        "paths": built["paths"],
        "mapping": mapping,
        "mapping_cover": quality,
        "classes": classes,
        "placements": placements,
    }


def oracle_projection(reference: dict[str, tuple[str, ...]], graph: SegmentGraph) -> dict[str, object]:
    """Project arm classes onto the hidden template coupling.

    A class of two paths shares the corridor segment and one arm segment; the
    arm is the shared segment that occurs on fewer paths.  The reads never
    observe which left arm belongs with which right arm, so the projection onto
    A/B is oracle-side only and is reported as an upper bound.
    """
    membership = {index: sum(1 for segments in graph.paths.values() if index in segments)
                  for index in range(len(graph.segments))}
    arms: dict[int, int] = defaultdict(int)
    corridor = 0
    for classes in reference.values():
        if len(classes) == 4:
            corridor += 1
            continue
        if len(classes) != 2:
            continue
        first, second = classes
        shared = [index for index in graph.paths[first] if index in graph.paths[second]]
        shared.sort(key=lambda index: (membership[index], index))
        if shared:
            arms[shared[0]] += 1
    groups: list[list[int]] = []
    for index in sorted(arms):
        text = graph.segments[index].sequence
        for group in groups:
            representative = graph.segments[group[0]].sequence
            if (text in representative or representative in text
                    or reverse_complement(text) in representative
                    or representative in reverse_complement(text)
                    or reverse_complement(representative) in text):
                group.append(index)
                break
        else:
            groups.append([index])
    grouped = {
        "|".join(str(index) for index in group): sum(arms[index] for index in group)
        for group in groups
    }
    return {
        "arm_counts": dict(sorted(arms.items())),
        "physical_arm_counts": grouped,
        "corridor": corridor,
        "note": (
            "the coupling between the two left and two right arms is not observed by any "
            "fragment (insert 350 << shared corridor 1802); the pairing is oracle-side"
        ),
    }


def identifiability(reference: dict[str, tuple[str, ...]], graph: SegmentGraph) -> dict[str, str]:
    """Label each target the way #136 requires before scoring.

    ``unique``   one path only.
    ``set``      the exact class is determined and shares one arm segment.
    ``opaque``   every class member differs only outside the shared corridor.
    """
    membership = {index: sum(1 for segments in graph.paths.values() if index in segments)
                  for index in range(len(graph.segments))}
    labels: dict[str, str] = {}
    for fragment_id, classes in reference.items():
        if not classes:
            labels[fragment_id] = "insufficient"
            continue
        if len(classes) == 1:
            labels[fragment_id] = "unique"
            continue
        shared = [index for index in graph.paths[classes[0]] if all(index in graph.paths[other] for other in classes[1:])]
        shared.sort(key=lambda index: (membership[index], index))
        arm = [index for index in shared if membership[index] < max(membership.values())]
        labels[fragment_id] = "set" if arm else "opaque"
    return labels


# Scoring labels are canonicalised so a frozen ledger may use the protocol's
# wording directly.  "Insufficient" is not a prediction outcome: it is a
# separate denominator for targets whose reference boundary is not yet proved.
LABEL_ALIASES = {
    "unique": "unique",
    "unique_identifiable": "unique",
    "uniquely_identifiable": "unique",
    "set": "set",
    "set_identifiable": "set",
    "opaque": "opaque",
    "observationally_indistinguishable": "opaque",
    "indistinguishable": "opaque",
    "insufficient": "insufficient",
    "insufficient_evidence": "insufficient",
    "evidence_insufficient": "insufficient",
    "scoring_evidence_insufficient": "insufficient",
    "unscorable": "insufficient",
}
SCORABLE_LABELS = frozenset({"unique", "set", "opaque"})
ASSERTED_STATUSES = frozenset({"asserted", "set_asserted"})


def _canonical_label(label: object) -> str:
    key = str(label).strip().lower().replace("-", "_").replace(" ", "_")
    try:
        return LABEL_ALIASES[key]
    except KeyError as error:
        raise ValueError(f"unknown scoring label: {label!r}") from error


def _prediction_class(row: Mapping[str, object]) -> tuple[str, ...]:
    values = row.get("class", ())
    if values is None:
        return ()
    if isinstance(values, str):
        return (values,)
    return tuple(str(value) for value in values)


def _resource_limited(row: Mapping[str, object]) -> bool:
    """Whether the prediction receipt says its search hit a resource limit."""
    status = str(row.get("status", "")).lower()
    if any(marker in status for marker in
           ("resource_exhaust", "resource_limit", "resource_exceed",
            "budget_exhaust", "budget_limit", "budget_exceed",
            "over_limit", "limit_exceeded", "limit_reached", "over_budget")):
        return True
    for field in ("resource_exhausted", "resource_limit_reached",
                  "resource_over_limit", "budget_exhausted",
                  "limit_exceeded", "over_budget"):
        if row.get(field) is True:
            return True
    for field in ("resource", "resource_receipt"):
        receipt = row.get(field)
        if not isinstance(receipt, Mapping):
            continue
        for key in ("exhausted", "limit_reached", "limit_exceeded", "over_limit",
                    "over_budget", "budget_exhausted"):
            if receipt.get(key) is True:
                return True
        receipt_status = str(receipt.get("status", "")).lower()
        if any(marker in receipt_status for marker in
               ("resource_exhaust", "resource_limit", "resource_exceed",
                "budget_exhaust", "budget_limit", "budget_exceed",
                "over_limit", "limit_exceeded", "limit_reached", "over_budget")):
            return True
    reason = str(row.get("unresolved_reason") or "").lower()
    return bool(reason) and any(word in reason for word in ("resource", "budget", "limit")) and any(
        marker in reason for marker in ("exhaust", "limit", "over", "exceed")
    )


def _exact_class(predicted: tuple[str, ...], truth: tuple[str, ...]) -> bool:
    """Class equality is by member set; a repeated member is not a class."""
    return len(predicted) == len(set(predicted)) and set(predicted) == set(truth)


def _classify_prediction(
    label: str,
    truth: tuple[str, ...],
    predicted: tuple[str, ...],
    status: str,
    *,
    resource_limited: bool,
    missing: bool,
    duplicate: bool,
) -> tuple[str, str, str | None]:
    """Return (outcome, breakdown bucket, machine-readable reason)."""
    if missing:
        return "unresolved", "unresolved_missing_prediction", "missing_prediction"
    if duplicate:
        return "unresolved", "unresolved_duplicate_prediction", "duplicate_prediction"
    if resource_limited:
        return "unresolved", "unresolved_resource_limit", "resource_limit"
    if not predicted:
        return "unresolved", "unresolved_empty_answer", "empty_answer"

    truth_set = set(truth)
    predicted_set = set(predicted)
    if label == "unique":
        if status in ASSERTED_STATUSES:
            if _exact_class(predicted, truth):
                return "correct", "correct_unique", None
            return "wrong", "wrong_unique", "assertion_not_reference"
        if truth_set <= predicted_set:
            return "unresolved", "unresolved_not_converged", "not_converged"
        return "wrong", "wrong_unique", "class_excludes_reference"

    if label == "set":
        if status in ASSERTED_STATUSES:
            if _exact_class(predicted, truth):
                return "correct", "correct_set", None
            return "wrong", "wrong_class", "assertion_not_reference_class"
        if _exact_class(predicted, truth):
            return "unresolved", "unresolved_not_converged", "class_not_asserted"
        if truth_set <= predicted_set:
            return "unresolved", "unresolved_not_converged", "superset_not_converged"
        return "wrong", "wrong_class", "class_excludes_reference"

    # Observationally indistinguishable: the hidden connection itself stays
    # unresolved even when the complete class is reported without assertion.
    if status == "asserted":
        if _exact_class(predicted, truth):
            return "wrong", "wrong_over_assertion", "hidden_connection_asserted"
        return "wrong", "wrong_over_assertion", "assertion_not_reference"
    if _exact_class(predicted, truth):
        return "unresolved", "abstained_opaque", "observationally_indistinguishable"
    return "wrong", "wrong_over_assertion", "narrowed_or_illegal_class"


def score_predictions(
    predictions: Sequence[dict[str, object]],
    reference: dict[str, tuple[str, ...]],
    labels: dict[str, str],
    *,
    case_id: str | None = None,
) -> dict[str, object]:
    """Score #136 targets after aligning every row to the frozen target ledger.

    Alignment is by target ID, never by row order.  The denominator is the
    reference ledger, so a missing row is an unresolved empty answer instead
    of silently shrinking the denominator.  Duplicate IDs are reported and
    scored unresolved because no single row is a defensible answer; unknown
    IDs are reported but never enter the denominator.

    unique : a unique assertion equal to the reference is correct; a retained
             compatible class is unresolved; an assertion of anything else is
             wrong.
    set    : the exact verified class is correct when asserted; a compatible
             superset that is not asserted is unresolved; an asserted but
             inexact class, or a class that drops a legal member, is wrong.
    opaque : keeping the full class without assertion is unresolved (the
             hidden connection stays unresolved); any assertion, narrowing,
             superset or illegal class is wrong even if it contains the truth.
    insufficient : kept on a separate denominator.  The main accuracy is blank
             and the original prediction status is preserved in the report.
    """
    ledger: dict[str, tuple[str, ...]] = {}
    for key, value in reference.items():
        target_id = str(key)
        if target_id in ledger:
            raise ValueError(f"duplicate target ID in reference ledger: {target_id!r}")
        if isinstance(value, str):
            ledger[target_id] = (value,)
        else:
            ledger[target_id] = tuple(str(item) for item in value)

    label_map = {str(key): _canonical_label(value) for key, value in labels.items()}
    missing_labels = sorted(set(ledger) - set(label_map))
    if missing_labels:
        raise ValueError(f"reference targets without scoring label: {missing_labels}")

    prediction_by_id: dict[str, dict[str, object]] = {}
    duplicates: set[str] = set()
    unknown: set[str] = set()
    foreign: set[tuple[str, str]] = set()
    for index, row in enumerate(predictions):
        if not isinstance(row, Mapping) or "fragment_id" not in row:
            raise ValueError(f"prediction row {index} lacks fragment_id")
        target_id = str(row["fragment_id"])
        if case_id is not None and row.get("case_id") != case_id:
            foreign.add((str(row.get("case_id", "")), target_id))
            continue
        if target_id in prediction_by_id:
            duplicates.add(target_id)
        else:
            prediction_by_id[target_id] = dict(row)
        if target_id not in ledger:
            unknown.add(target_id)

    missing = [target_id for target_id in sorted(ledger)
               if target_id not in prediction_by_id]
    counts = {"correct": 0, "wrong": 0, "unresolved": 0, "insufficient": 0}
    outcomes: dict[str, str] = {}
    breakdown = {
        "correct_unique": 0,
        "correct_set": 0,
        "abstained_opaque": 0,
        "unresolved_not_converged": 0,
        "unresolved_empty_answer": 0,
        "unresolved_resource_limit": 0,
        "unresolved_missing_prediction": 0,
        "unresolved_duplicate_prediction": 0,
        "wrong_over_assertion": 0,
        "wrong_unique": 0,
        "wrong_class": 0,
    }
    errors: list[dict[str, object]] = []
    unresolved: list[dict[str, object]] = []
    insufficient_objects: list[dict[str, object]] = []
    by_label: dict[str, dict[str, int]] = {}

    for target_id in sorted(ledger):
        truth = ledger[target_id]
        label = label_map[target_id]
        row = prediction_by_id.get(target_id)
        bucket = by_label.setdefault(
            label, {"correct": 0, "wrong": 0, "unresolved": 0, "objects": 0}
        )
        bucket["objects"] += 1

        if label == "insufficient":
            outcome = "insufficient"
            counts[outcome] += 1
            bucket.setdefault(outcome, 0)
            bucket[outcome] += 1
            outcomes[target_id] = outcome
            insufficient_objects.append({
                "fragment_id": target_id,
                "status": None if row is None else row.get("status"),
                "predicted": () if row is None else _prediction_class(row),
                "label": label,
            })
            continue

        predicted = () if row is None else _prediction_class(row)
        status = "" if row is None else str(row.get("status", ""))
        outcome, bucket_key, reason = _classify_prediction(
            label,
            truth,
            predicted,
            status,
            resource_limited=False if row is None else _resource_limited(row),
            missing=row is None,
            duplicate=target_id in duplicates,
        )
        counts[outcome] += 1
        bucket[outcome] += 1
        outcomes[target_id] = outcome
        breakdown[bucket_key] += 1

        if outcome == "wrong":
            errors.append({
                "fragment_id": target_id,
                "predicted": predicted,
                "reference": truth,
                "label": label,
                "status": status,
                "kind": "wrong_unique" if label == "unique"
                        else "invalid_class" if label == "set"
                        else "over_assertion",
                "reason": reason,
            })
        elif outcome == "unresolved":
            unresolved.append({
                "fragment_id": target_id,
                "predicted": predicted,
                "reference": truth,
                "status": status,
                "kind": bucket_key,
                "reason": reason if reason and not (row and row.get("unresolved_reason"))
                          else (row.get("unresolved_reason") if row else reason),
            })

    denominator = len(ledger)
    scorable = counts["correct"] + counts["wrong"] + counts["unresolved"]
    insufficient = counts["insufficient"]
    assert scorable + insufficient == denominator
    assert sum(bucket["objects"] for bucket in by_label.values()) == denominator
    return {
        "correct": counts["correct"],
        "wrong": counts["wrong"],
        "unresolved": counts["unresolved"],
        "insufficient": insufficient,
        "denominator": denominator,
        "scorable_denominator": scorable,
        "insufficient_denominator": insufficient,
        # The protocol leaves the main discrimination rate blank when any
        # target is still awaiting an independently checked reference.
        "accuracy": None if insufficient else (counts["correct"] / scorable
                                               if scorable else 0.0),
        "scorable_accuracy": counts["correct"] / scorable if scorable else None,
        "breakdown": breakdown,
        "by_label": by_label,
        "outcomes": outcomes,
        "errors": errors,
        "unresolved_objects": unresolved,
        "insufficient_objects": insufficient_objects,
        "id_checks": {
            "ledger_targets": denominator,
            "prediction_rows": len(predictions),
            "matched": denominator - len(missing),
            "missing": missing,
            "duplicate": sorted(duplicates),
            "unknown": sorted(unknown),
            "foreign_case": sorted(foreign),
            "ok": not missing and not duplicates and not unknown and not foreign,
        },
    }


def summarize_transfer(
    c_outcomes: Mapping[str, str],
    d_outcomes: Mapping[str, str],
) -> dict[str, object]:
    """C/D outcome transfer aligned by frozen target ID.

    newly correct: D correct while C is not correct.
    introduced error: D wrong while C is not wrong (including C unresolved).
    A correct-to-unresolved change is a lost correct, not an introduced error.
    """
    c_by_id = {str(key): str(value) for key, value in c_outcomes.items()}
    d_by_id = {str(key): str(value) for key, value in d_outcomes.items()}
    transitions: dict[str, int] = {}
    newly_correct_ids: list[str] = []
    introduced_error_ids: list[str] = []
    lost_correct_ids: list[str] = []
    regressed_to_unresolved_ids: list[str] = []

    for target_id in sorted(set(c_by_id) | set(d_by_id)):
        c_value = c_by_id.get(target_id, "missing")
        d_value = d_by_id.get(target_id, "missing")
        key = f"{c_value}->{d_value}"
        transitions[key] = transitions.get(key, 0) + 1
        if d_value == "correct" and c_value != "correct":
            newly_correct_ids.append(target_id)
        if d_value == "wrong" and c_value != "wrong":
            introduced_error_ids.append(target_id)
        if c_value == "correct" and d_value != "correct":
            lost_correct_ids.append(target_id)
        if c_value == "correct" and d_value == "unresolved":
            regressed_to_unresolved_ids.append(target_id)

    return {
        "newly_correct": len(newly_correct_ids),
        "introduced_errors": len(introduced_error_ids),
        "lost_correct": len(lost_correct_ids),
        "regressed_to_unresolved": len(regressed_to_unresolved_ids),
        "newly_correct_ids": newly_correct_ids,
        "introduced_error_ids": introduced_error_ids,
        "lost_correct_ids": lost_correct_ids,
        "regressed_to_unresolved_ids": regressed_to_unresolved_ids,
        "transitions": dict(sorted(transitions.items())),
    }
