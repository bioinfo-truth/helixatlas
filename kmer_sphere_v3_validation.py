#!/usr/bin/env python3
"""Whole-genome candidate-locus validation for the implicit k-mer sphere.

The detector sees complete, ungrouped paired-end libraries.  Simulator
coordinates are kept in a separate provenance object and are used only for
the coordinate ceiling and post-call evaluation.
"""

from __future__ import annotations

import argparse
import gc
import json
import math
import multiprocessing
import os
import resource
import sys
import time
from collections import Counter, defaultdict, deque
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterator, Protocol

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from flow_band_validation import (
    LOCAL_LENGTH,
    WINDOW_LENGTH,
    Window,
    divergence_stratum,
    kmer_divergence,
    oriented_interval,
    select_windows,
    truth_profile,
    windows_overlap,
)
from pilot import (
    ReadRecord,
    introduce_substitution_errors,
    reverse_complement,
    splitmix64,
)
from unitig_bubble_validation import (
    BubbleConfig,
    BubbleEvidence,
    V2_SEED,
    V2_SMOKE_SEED,
    best_graph_bubble,
    build_debruijn_graph,
    empty_evidence,
    find_graph_bubbles,
    select_fresh_windows,
    trace_linear_path,
)
from vectorizers import oriented_kmer_codes
from whole_genome_benchmark import (
    Assembly,
    AnchorMatch,
    load_assembly,
    read_manifest,
    shared_unique_anchors,
)


V3_SEED = 20260804
READ_LENGTH = 150
FRAGMENT_MEAN = 350
FRAGMENT_SD = 30
MINIMIZER_K = 15
MINIMIZER_WINDOW = 10
CHUNK_BP = 2_000
CHUNK_STEP_BP = 1_000
MAX_INDEX_BUCKET = 12
MIN_ASSIGN_HITS = 3
MIN_ASSIGN_FRACTION = 0.55
TRAINING_COVERAGE = 8
TRAINING_ERROR_RATE = 0.002
TRAINING_MIN_TRANSITION = 2
TRAINING_CHUNK_MINIMIZERS = 160
TRAINING_CHUNK_STEP = 80
MIN_CHUNK_READS = 20
CALL_CONFIG = BubbleConfig("k21_c2_f4", 21, 2, 4)
CALL_THRESHOLD = 2.05
V3_WINDOWS_PER_STRATUM = 4
V3_STRATA = ("low", "medium", "high")
CORE_CONDITIONS = (
    ("major20_minor0_e002", 20, 0, 0.002),
    ("major15_minor5_e002", 15, 5, 0.002),
    ("major95_minor5_e010", 95, 5, 0.010),
)
HELDOUT_REPLICATES = 3
CALL_WORKERS = min(6, os.cpu_count() or 1)


@dataclass(frozen=True)
class Chunk:
    chunk_id: int
    source: str
    contig: int | None
    start: int | None
    end: int | None
    group: int
    order: int
    minimizers: tuple[int, ...]
    template: str | None = None


@dataclass(frozen=True)
class FragmentOrigin:
    strain: int
    contig: int
    start: int
    end: int


@dataclass
class FrontendIndex:
    name: str
    chunks: dict[int, Chunk]
    inverted: dict[int, tuple[int, ...]]
    chunk_by_group_order: dict[tuple[int, int], int]
    diagnostics: dict


@dataclass
class Assignment:
    chunks: tuple[int, ...]
    top_hits: int
    indexed_minimizers: int
    reason: str | None
    mate_propagated: bool = False
    bounded_gap_bridge: bool = False


class PairSink(Protocol):
    def __call__(
        self,
        reads: tuple[ReadRecord, ReadRecord],
        origin: FragmentOrigin,
    ) -> None: ...


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/whole_genome_panel.tsv"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=V3_SEED)
    parser.add_argument(
        "--panel-only",
        action="store_true",
        help="Freeze and write the v3 windows without simulating reads.",
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="One development 20x/5x library and a 2x training index.",
    )
    parser.add_argument(
        "--development-only",
        action="store_true",
        help="Run independent development libraries, not held-out gates.",
    )
    return parser.parse_args()


def peak_rss_gb() -> float:
    value = float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    # macOS reports bytes; Linux reports KiB.
    if sys.platform == "darwin":
        return value / (1024**3)
    return value / (1024**2)


def ordered_minimizers(
    sequence: str,
    kmer: int = MINIMIZER_K,
    window: int = MINIMIZER_WINDOW,
) -> tuple[tuple[int, int], ...]:
    """Return deduplicated `(hashed canonical k-mer, position)` minimizers."""
    codes = [
        (splitmix64(min(forward, reverse)), position)
        for position, (forward, reverse) in enumerate(
            oriented_kmer_codes(sequence, kmer)
        )
    ]
    if not codes:
        return ()
    if len(codes) < window:
        value, position = min(codes)
        return ((int(value), int(position)),)
    queue: deque[int] = deque()
    output: list[tuple[int, int]] = []
    for index, (value, position) in enumerate(codes):
        while queue and codes[queue[-1]][0] >= value:
            queue.pop()
        queue.append(index)
        expired = index - window
        while queue and queue[0] <= expired:
            queue.popleft()
        if index + 1 < window:
            continue
        minimum = codes[queue[0]]
        item = (int(minimum[0]), int(minimum[1]))
        if not output or output[-1][0] != item[0]:
            output.append(item)
    return tuple(output)


def pair_signature(
    reads: tuple[ReadRecord, ReadRecord],
) -> frozenset[int]:
    return frozenset(
        value
        for read in reads
        for value, _ in ordered_minimizers(read.sequence)
    )


def _freeze_inverted(
    members: dict[int, set[int]],
    max_bucket: int = MAX_INDEX_BUCKET,
) -> tuple[dict[int, tuple[int, ...]], int]:
    repetitive = sum(len(group) > max_bucket for group in members.values())
    return (
        {
            value: tuple(sorted(group))
            for value, group in members.items()
            if len(group) <= max_bucket
        },
        repetitive,
    )


def build_external_index(assembly: Assembly) -> FrontendIndex:
    chunks: dict[int, Chunk] = {}
    members: dict[int, set[int]] = defaultdict(set)
    chunk_id = 0
    for contig_index, sequence in enumerate(assembly.contigs):
        if len(sequence) < CHUNK_BP:
            starts = (0,)
        else:
            starts = tuple(range(0, len(sequence) - CHUNK_BP + 1, CHUNK_STEP_BP))
            final = len(sequence) - CHUNK_BP
            if not starts or starts[-1] != final:
                starts += (final,)
        for order, start in enumerate(starts):
            end = min(len(sequence), start + CHUNK_BP)
            template = sequence[start:end]
            signature = tuple(value for value, _ in ordered_minimizers(template))
            chunks[chunk_id] = Chunk(
                chunk_id=chunk_id,
                source="external_pangenome",
                contig=contig_index,
                start=start,
                end=end,
                group=contig_index,
                order=order,
                minimizers=signature,
                template=template,
            )
            for value in set(signature):
                members[value].add(chunk_id)
            chunk_id += 1
    inverted, repetitive = _freeze_inverted(members)
    return FrontendIndex(
        name="external_pangenome",
        chunks=chunks,
        inverted=inverted,
        chunk_by_group_order={
            (chunk.group, chunk.order): chunk_id
            for chunk_id, chunk in chunks.items()
        },
        diagnostics={
            "chunks": len(chunks),
            "indexed_minimizers": len(inverted),
            "excluded_repetitive_minimizers": repetitive,
            "chunk_bp": CHUNK_BP,
            "chunk_step_bp": CHUNK_STEP_BP,
        },
    )


def _contiguous(left: Chunk, right: Chunk) -> bool:
    return left.group == right.group and abs(left.order - right.order) <= 1


def assign_pair(
    reads: tuple[ReadRecord, ReadRecord],
    index: FrontendIndex,
) -> Assignment:
    mate_signatures = [
        frozenset(value for value, _ in ordered_minimizers(read.sequence))
        for read in reads
    ]
    signature = mate_signatures[0] | mate_signatures[1]
    votes: Counter[int] = Counter()
    indexed = 0
    for value in signature:
        bucket = index.inverted.get(value)
        if not bucket:
            continue
        indexed += 1
        votes.update(bucket)
    if not votes:
        return Assignment((), 0, 0, "no_indexed_minimizer")
    ranked = votes.most_common()
    top_hits = ranked[0][1]
    if top_hits < MIN_ASSIGN_HITS:
        return Assignment((), top_hits, indexed, "insufficient_hits")
    cutoff = max(MIN_ASSIGN_HITS, math.ceil(top_hits * MIN_ASSIGN_FRACTION))
    eligible = [chunk for chunk, hits in ranked if hits >= cutoff]
    first = eligible[0]
    accepted = [first]
    for candidate in eligible[1:]:
        if len(accepted) == 2:
            break
        if _contiguous(index.chunks[first], index.chunks[candidate]):
            accepted.append(candidate)
    nonlocal_ambiguity = len(eligible) > len(accepted) and not any(
        _contiguous(index.chunks[first], index.chunks[candidate])
        for candidate in eligible[1:]
    )

    mate_tops: list[tuple[int, int] | None] = []
    indexed_mates = 0
    for mate_signature in mate_signatures:
        mate_votes: Counter[int] = Counter()
        for value in mate_signature:
            bucket = index.inverted.get(value)
            if bucket:
                mate_votes.update(bucket)
        if mate_votes:
            indexed_mates += 1
            mate_tops.append(mate_votes.most_common(1)[0])
        else:
            mate_tops.append(None)
    mate_propagated = indexed_mates == 1
    bounded_gap_bridge = False
    if (
        mate_tops[0] is not None
        and mate_tops[1] is not None
        and mate_tops[0][1] >= MIN_ASSIGN_HITS
        and mate_tops[1][1] >= MIN_ASSIGN_HITS
    ):
        left_id, right_id = mate_tops[0][0], mate_tops[1][0]
        left, right = index.chunks[left_id], index.chunks[right_id]
        if left.group == right.group and abs(left.order - right.order) == 2:
            middle_order = (left.order + right.order) // 2
            middle = index.chunk_by_group_order.get((left.group, middle_order))
            if middle is not None:
                accepted = sorted(set(accepted) | {left_id, middle, right_id})
                bounded_gap_bridge = True
                nonlocal_ambiguity = False

    if nonlocal_ambiguity:
        return Assignment((), top_hits, indexed, "ambiguous_nonlocal")
    return Assignment(
        tuple(sorted(accepted)),
        top_hits,
        indexed,
        None,
        mate_propagated=mate_propagated,
        bounded_gap_bridge=bounded_gap_bridge,
    )


def iter_whole_genome_pairs(
    assembly: Assembly,
    strain: int,
    coverage: int,
    error_rate: float,
    rng: np.random.Generator,
    prefix: str,
) -> Iterator[tuple[tuple[ReadRecord, ReadRecord], FragmentOrigin]]:
    if coverage <= 0:
        return
    lengths = np.asarray(
        [max(0, len(sequence) - 2 * READ_LENGTH + 1) for sequence in assembly.contigs],
        dtype=float,
    )
    probabilities = lengths / lengths.sum()
    n_pairs = round(coverage * assembly.total_length / (2 * READ_LENGTH))
    for pair_index in range(n_pairs):
        contig_index = int(rng.choice(len(assembly.contigs), p=probabilities))
        sequence = assembly.contigs[contig_index]
        fragment_length = min(
            len(sequence),
            max(
                2 * READ_LENGTH,
                int(round(rng.normal(FRAGMENT_MEAN, FRAGMENT_SD))),
            ),
        )
        fragment_start = int(
            rng.integers(0, len(sequence) - fragment_length + 1)
        )
        right_start = fragment_start + fragment_length - READ_LENGTH
        left = sequence[fragment_start : fragment_start + READ_LENGTH]
        right = reverse_complement(
            sequence[right_start : right_start + READ_LENGTH]
        )
        if error_rate:
            left = introduce_substitution_errors(left, error_rate, rng)
            right = introduce_substitution_errors(right, error_rate, rng)
        fragment = f"{prefix}_P{pair_index:08d}"
        reads = (
            ReadRecord(
                name=f"{fragment}/1",
                sequence=left,
                strain=-1,
                start=-1,
                midpoint=-1.0,
                mate=1,
                overlaps_variant=False,
            ),
            ReadRecord(
                name=f"{fragment}/2",
                sequence=right,
                strain=-1,
                start=-1,
                midpoint=-1.0,
                mate=2,
                overlaps_variant=False,
            ),
        )
        yield reads, FragmentOrigin(
            strain=strain,
            contig=contig_index,
            start=fragment_start,
            end=fragment_start + fragment_length,
        )


def stream_library(
    major: Assembly,
    minor: Assembly,
    major_coverage: int,
    minor_coverage: int,
    error_rate: float,
    seed: int,
) -> Iterator[tuple[tuple[ReadRecord, ReadRecord], FragmentOrigin]]:
    rng = np.random.default_rng(seed)
    yield from iter_whole_genome_pairs(
        major,
        0,
        major_coverage,
        error_rate,
        rng,
        "P0",
    )
    yield from iter_whole_genome_pairs(
        minor,
        1,
        minor_coverage,
        error_rate,
        rng,
        "P1",
    )


def build_training_unitig_index(
    assembly: Assembly,
    coverage: int,
    seed: int,
) -> FrontendIndex:
    """Build an undirected ordered-minimizer graph and compress degree-2 paths."""
    started = time.perf_counter()
    transitions: Counter[tuple[int, int]] = Counter()
    node_support: Counter[int] = Counter()
    rng = np.random.default_rng(seed)
    for reads, _ in iter_whole_genome_pairs(
        assembly,
        strain=0,
        coverage=coverage,
        error_rate=TRAINING_ERROR_RATE,
        rng=rng,
        prefix="training",
    ):
        for read in reads:
            path = [value for value, _ in ordered_minimizers(read.sequence)]
            node_support.update(set(path))
            for left, right in zip(path[:-1], path[1:], strict=True):
                if left == right:
                    continue
                transitions[tuple(sorted((left, right)))] += 1
    retained = {
        edge: count
        for edge, count in transitions.items()
        if count >= TRAINING_MIN_TRANSITION
    }
    adjacency: dict[int, set[int]] = defaultdict(set)
    for left, right in retained:
        adjacency[left].add(right)
        adjacency[right].add(left)

    paths: list[list[int]] = []
    visited: set[tuple[int, int]] = set()

    def walk(start: int, neighbor: int) -> list[int]:
        path = [start, neighbor]
        previous, current = start, neighbor
        visited.add(tuple(sorted((previous, current))))
        while len(adjacency[current]) == 2:
            nxt = next(node for node in adjacency[current] if node != previous)
            edge = tuple(sorted((current, nxt)))
            if edge in visited:
                break
            visited.add(edge)
            path.append(nxt)
            previous, current = current, nxt
        return path

    endpoints = sorted(node for node, group in adjacency.items() if len(group) != 2)
    for start in endpoints:
        for neighbor in sorted(adjacency[start]):
            edge = tuple(sorted((start, neighbor)))
            if edge not in visited:
                paths.append(walk(start, neighbor))
    for left, right in sorted(retained):
        edge = (left, right)
        if edge not in visited:
            paths.append(walk(left, right))

    chunks: dict[int, Chunk] = {}
    members: dict[int, set[int]] = defaultdict(set)
    chunk_id = 0
    for unitig_id, path in enumerate(paths):
        if len(path) < MIN_ASSIGN_HITS:
            continue
        if len(path) <= TRAINING_CHUNK_MINIMIZERS:
            starts = (0,)
        else:
            starts = tuple(
                range(
                    0,
                    len(path) - TRAINING_CHUNK_MINIMIZERS + 1,
                    TRAINING_CHUNK_STEP,
                )
            )
            final = len(path) - TRAINING_CHUNK_MINIMIZERS
            if starts[-1] != final:
                starts += (final,)
        for order, start in enumerate(starts):
            signature = tuple(path[start : start + TRAINING_CHUNK_MINIMIZERS])
            chunks[chunk_id] = Chunk(
                chunk_id=chunk_id,
                source="reference_free_unitig",
                contig=None,
                start=None,
                end=None,
                group=unitig_id,
                order=order,
                minimizers=signature,
            )
            for value in set(signature):
                members[value].add(chunk_id)
            chunk_id += 1
    inverted, repetitive = _freeze_inverted(members)
    lengths = np.asarray([len(path) for path in paths], dtype=int)
    return FrontendIndex(
        name="reference_free_unitig",
        chunks=chunks,
        inverted=inverted,
        chunk_by_group_order={
            (chunk.group, chunk.order): chunk_id
            for chunk_id, chunk in chunks.items()
        },
        diagnostics={
            "training_coverage": coverage,
            "training_error_rate": TRAINING_ERROR_RATE,
            "raw_transitions": len(transitions),
            "retained_transitions": len(retained),
            "nodes": len(adjacency),
            "unitigs": len(paths),
            "median_unitig_minimizers": (
                float(np.median(lengths)) if len(lengths) else 0.0
            ),
            "max_unitig_minimizers": int(lengths.max()) if len(lengths) else 0,
            "chunks": len(chunks),
            "indexed_minimizers": len(inverted),
            "excluded_repetitive_minimizers": repetitive,
            "build_seconds": time.perf_counter() - started,
            "peak_rss_gb": peak_rss_gb(),
        },
    )


def interval_for_window(window: Window, strain: int) -> tuple[int, int]:
    position = (
        window.anchor_position if strain == 0 else window.target_position
    )
    # Matches oriented_interval's even-length reverse convention.
    start = position + 31 // 2 - LOCAL_LENGTH // 2
    return start, start + LOCAL_LENGTH


def overlaps(left_start: int, left_end: int, right_start: int, right_end: int) -> bool:
    return left_start < right_end and left_end > right_start


def truth_memberships(
    origin: FragmentOrigin,
    windows: list[Window],
    longest_contigs: tuple[int, int],
) -> tuple[str, ...]:
    if origin.contig != longest_contigs[origin.strain]:
        return ()
    memberships = []
    for window in windows:
        start, end = interval_for_window(window, origin.strain)
        if overlaps(origin.start, origin.end, start, end):
            memberships.append(window.window_id)
    return tuple(memberships)


def select_v3_windows(
    major: Assembly,
    minor: Assembly,
    seed: int,
) -> tuple[list[Window], dict]:
    v1 = select_windows(major, minor, seed=20260730)
    smoke = select_fresh_windows(
        major,
        minor,
        excluded=v1,
        seed=V2_SMOKE_SEED,
        split_names=("development", "heldout"),
    )
    v2 = select_fresh_windows(
        major,
        minor,
        excluded=v1 + smoke,
        seed=V2_SEED,
        split_names=("heldout",),
    )
    excluded = v1 + smoke + v2
    matches = shared_unique_anchors(
        major.longest_contig,
        minor.longest_contig,
        max_loci=4_702,
        seed=seed,
    )
    candidates: dict[str, list[tuple[AnchorMatch, str, str, float]]] = {
        stratum: [] for stratum in V3_STRATA
    }
    available = Counter()
    for match in matches:
        if any(
            abs(match.anchor_position - old.anchor_position) < WINDOW_LENGTH
            or abs(match.target_position - old.target_position) < WINDOW_LENGTH
            for old in excluded
        ):
            continue
        try:
            left = oriented_interval(
                major.longest_contig,
                match.anchor_position,
                match.anchor_forward,
                LOCAL_LENGTH,
            )
            right = oriented_interval(
                minor.longest_contig,
                match.target_position,
                match.target_forward,
                LOCAL_LENGTH,
            )
        except ValueError:
            continue
        divergence = kmer_divergence(left, right)
        stratum = divergence_stratum(divergence)
        if stratum in candidates:
            candidates[stratum].append((match, left, right, divergence))
            available[stratum] += 1

    rng = np.random.default_rng(seed + 17)
    chosen: list[tuple[str, AnchorMatch, str, str, float]] = []
    required = 2 * V3_WINDOWS_PER_STRATUM
    for stratum in V3_STRATA:
        for index in rng.permutation(len(candidates[stratum])):
            item = candidates[stratum][int(index)]
            if any(windows_overlap(item[0], row[1]) for row in chosen):
                continue
            chosen.append((stratum, *item))
            if sum(row[0] == stratum for row in chosen) == required:
                break
        if sum(row[0] == stratum for row in chosen) < required:
            raise ValueError(f"Not enough disjoint v3 {stratum} windows")

    windows = []
    for stratum in V3_STRATA:
        group = sorted(
            (item for item in chosen if item[0] == stratum),
            key=lambda item: item[1].anchor_position,
        )
        for index, (_, match, left, right, divergence) in enumerate(group):
            split = "development" if index % 2 == 0 else "heldout"
            number = index // 2
            profile, peak = truth_profile(left, right)
            windows.append(
                Window(
                    window_id=f"v3_{split[:3]}_{stratum}_{number}",
                    split=split,
                    stratum=stratum,
                    anchor_position=match.anchor_position,
                    target_position=match.target_position,
                    divergence=divergence,
                    anchor_sequence=left,
                    target_sequence=right,
                    truth_profile=profile,
                    truth_peak_bp=peak,
                )
            )
    windows.sort(key=lambda row: (row.split, row.stratum, row.window_id))
    return windows, {
        "excluded_v1": len(v1),
        "excluded_v2_smoke": len(smoke),
        "excluded_v2_heldout": len(v2),
        "available_after_exclusion": dict(available),
    }


def potential_supported_branch(reads: list[ReadRecord]) -> bool:
    counts: Counter[tuple[str, str]] = Counter()
    for read in reads:
        for sequence in (read.sequence, reverse_complement(read.sequence)):
            for offset in range(len(sequence) - CALL_CONFIG.kmer + 1):
                word = sequence[offset : offset + CALL_CONFIG.kmer]
                counts[(word[:-1], word[1:])] += 1
    outgoing: dict[str, list[int]] = defaultdict(list)
    for (left, _), count in counts.items():
        if count >= CALL_CONFIG.min_count:
            outgoing[left].append(count)
    return any(
        len(group) >= 2 and sorted(group, reverse=True)[1] >= CALL_CONFIG.min_fragments
        for group in outgoing.values()
    )


def build_and_call_chunk(
    reads: list[ReadRecord],
    template: str | None,
) -> tuple[bool, BubbleEvidence, dict]:
    """Build once, use the same weighted graph for prefilter and bubble call."""
    build = build_debruijn_graph(reads, CALL_CONFIG, template)
    observed_outgoing: dict[str, list[int]] = defaultdict(list)
    for left, right, attributes in build.graph.edges(data=True):
        count = int(attributes["count"])
        if count >= CALL_CONFIG.min_count:
            observed_outgoing[left].append(count)
    prefilter = any(
        len(group) >= 2
        and sorted(group, reverse=True)[1] >= CALL_CONFIG.min_fragments
        for group in observed_outgoing.values()
    )
    if not prefilter:
        return False, empty_evidence("branch_prefilter"), {
            "nodes": build.graph.number_of_nodes(),
            "raw_edges": build.raw_edges,
            "retained_edges": build.retained_edges,
            "candidate_bubbles": 0,
        }
    candidates = find_graph_bubbles(
        build,
        CALL_CONFIG,
        prefer_template=template is not None,
    )
    evidence = (
        candidates[0] if candidates else empty_evidence("no_rejoining_bubble")
    )
    return True, evidence, {
        "nodes": build.graph.number_of_nodes(),
        "raw_edges": build.raw_edges,
        "retained_edges": build.retained_edges,
        "candidate_bubbles": len(candidates),
    }


def call_chunk_worker(
    task: tuple[int, list[ReadRecord]],
) -> tuple[int, int, bool, dict, dict, float]:
    chunk_id, reads = task
    prefilter, evidence, graph = build_and_call_chunk(reads, None)
    return (
        chunk_id,
        len(reads),
        prefilter,
        asdict(evidence),
        graph,
        peak_rss_gb(),
    )


def unitig_stats(reads: list[ReadRecord], template: str | None) -> dict:
    build = build_debruijn_graph(reads, CALL_CONFIG, template)
    graph = build.graph
    visited: set[tuple[str, str]] = set()
    lengths = []
    for node in graph:
        if graph.in_degree(node) == 1 and graph.out_degree(node) == 1:
            continue
        for successor in graph.successors(node):
            edge = (node, successor)
            if edge in visited:
                continue
            path = trace_linear_path(graph, node, successor)
            visited.update(zip(path[:-1], path[1:], strict=True))
            lengths.append(len(path) - 1)
    for edge in graph.edges:
        if edge not in visited:
            path = trace_linear_path(graph, edge[0], edge[1])
            visited.update(zip(path[:-1], path[1:], strict=True))
            lengths.append(len(path) - 1)
    return {
        "raw_edges": build.raw_edges,
        "retained_edges": build.retained_edges,
        "compressed_unitigs": len(lengths),
        "median_unitig_edges": float(np.median(lengths)) if lengths else 0.0,
        "max_unitig_edges": int(max(lengths, default=0)),
    }


def chunk_matches_window(
    chunk: Chunk,
    window: Window,
    major_longest_contig: int,
) -> bool:
    if chunk.contig != major_longest_contig:
        return False
    truth_start, truth_end = interval_for_window(window, 0)
    assert chunk.start is not None and chunk.end is not None
    return overlaps(chunk.start, chunk.end, truth_start, truth_end)


def evaluate_frontend_library(
    index: FrontendIndex,
    major: Assembly,
    minor: Assembly,
    windows: list[Window],
    major_coverage: int,
    minor_coverage: int,
    error_rate: float,
    seed: int,
    library_id: str,
) -> dict:
    started = time.perf_counter()
    longest_contigs = (
        max(range(len(major.contigs)), key=lambda item: len(major.contigs[item])),
        max(range(len(minor.contigs)), key=lambda item: len(minor.contigs[item])),
    )
    by_id = {window.window_id: window for window in windows}
    chunk_reads: dict[int, list[ReadRecord]] = defaultdict(list)
    chunk_truth_fragments: dict[int, dict[str, set[str]]] = defaultdict(
        lambda: defaultdict(set)
    )
    ceiling_reads: dict[str, list[ReadRecord]] = defaultdict(list)
    truth_fragments: dict[str, set[str]] = defaultdict(set)
    assigned_truth_fragments: dict[str, set[str]] = defaultdict(set)
    reasons: Counter[str] = Counter()
    hit_values: list[int] = []
    indexed_values: list[int] = []
    total_pairs = 0
    assigned_pairs = 0
    duplicate_chunk_assignments = 0
    mate_propagations = 0
    bounded_gap_bridges = 0

    gc_was_enabled = gc.isenabled()
    gc.disable()
    try:
        for reads, origin in stream_library(
            major,
            minor,
            major_coverage,
            minor_coverage,
            error_rate,
            seed,
        ):
            total_pairs += 1
            fragment = reads[0].name.rsplit("/", 1)[0]
            memberships = truth_memberships(origin, windows, longest_contigs)
            for window_id in memberships:
                truth_fragments[window_id].add(fragment)
                ceiling_reads[window_id].extend(reads)

            assignment = assign_pair(reads, index)
            reasons[assignment.reason or "assigned"] += 1
            hit_values.append(assignment.top_hits)
            indexed_values.append(assignment.indexed_minimizers)
            if not assignment.chunks:
                continue
            assigned_pairs += 1
            mate_propagations += int(assignment.mate_propagated)
            bounded_gap_bridges += int(assignment.bounded_gap_bridge)
            duplicate_chunk_assignments += max(0, len(assignment.chunks) - 1)
            for chunk_id in assignment.chunks:
                chunk_reads[chunk_id].extend(reads)
                for window_id in memberships:
                    chunk_truth_fragments[chunk_id][window_id].add(fragment)

            for window_id in memberships:
                window = by_id[window_id]
                if index.name == "external_pangenome":
                    correctly_assigned = any(
                        chunk_matches_window(
                            index.chunks[chunk_id],
                            window,
                            longest_contigs[0],
                        )
                        for chunk_id in assignment.chunks
                    )
                else:
                    # The coordinate is read only by this evaluator. The frontend
                    # sees neither membership nor the expected chunk.
                    correctly_assigned = True
                if correctly_assigned:
                    assigned_truth_fragments[window_id].add(fragment)

            if total_pairs % 250_000 == 0:
                print(
                    f"{library_id} {index.name}: assigned "
                    f"{assigned_pairs}/{total_pairs} pairs",
                    flush=True,
                )
    finally:
        if gc_was_enabled:
            gc.enable()

    if index.name == "reference_free_unitig":
        # A coordinate-free assignment is counted as correct only when at
        # least the frozen fragment minimum co-localizes the same hidden truth
        # window in one learned chunk. This association is evaluation-only.
        assigned_truth_fragments.clear()
        for per_window in chunk_truth_fragments.values():
            for window_id, fragments in per_window.items():
                if len(fragments) >= CALL_CONFIG.min_fragments:
                    assigned_truth_fragments[window_id].update(fragments)

    call_records = []
    called_by_truth: dict[str, list[dict]] = defaultdict(list)
    tasks = [
        (chunk_id, reads)
        for chunk_id, reads in sorted(chunk_reads.items())
        if len(reads) >= MIN_CHUNK_READS
    ]
    callable_chunks = len(tasks)
    prefilter_chunks = 0
    max_worker_rss_gb = 0.0
    context = multiprocessing.get_context("spawn")
    with context.Pool(
        processes=CALL_WORKERS,
        maxtasksperchild=250,
    ) as pool:
        worker_results = pool.imap_unordered(
            call_chunk_worker,
            tasks,
            chunksize=4,
        )
        for (
            chunk_id,
            n_reads,
            prefilter,
            evidence_record,
            graph,
            worker_rss,
        ) in worker_results:
            max_worker_rss_gb = max(max_worker_rss_gb, worker_rss)
            if not prefilter:
                continue
            prefilter_chunks += 1
            chunk = index.chunks[chunk_id]
            called = (
                evidence_record["abstain_reason"] is None
                and evidence_record["score"] >= CALL_THRESHOLD
            )
            matched_truth: list[str] = []
            if called:
                if index.name == "external_pangenome":
                    matched_truth = [
                        window.window_id
                        for window in windows
                        if chunk_matches_window(
                            chunk,
                            window,
                            longest_contigs[0],
                        )
                    ]
                else:
                    matched_truth = [
                        window_id
                        for window_id, fragments in chunk_truth_fragments[
                            chunk_id
                        ].items()
                        if len(fragments) >= CALL_CONFIG.min_fragments
                    ]
            record = {
                "chunk_id": chunk_id,
                "reads": n_reads,
                "called": called,
                "score_threshold": CALL_THRESHOLD,
                "matched_truth": matched_truth,
                "evidence": evidence_record,
                "graph": graph,
                "compression": {
                    "performed": True,
                    "model": (
                        "maximal one-in/one-out paths traced by frozen caller"
                    ),
                    "retained_edges": graph["retained_edges"],
                },
            }
            call_records.append(record)
            for window_id in matched_truth:
                called_by_truth[window_id].append(record)
            if prefilter_chunks % 100 == 0:
                print(
                    f"{library_id} {index.name}: evaluated "
                    f"{prefilter_chunks} branch-prefilter chunks",
                    flush=True,
                )
    call_records.sort(key=lambda row: row["chunk_id"])

    ceiling = {}
    locus_records = []
    for window in windows:
        reads = ceiling_reads.get(window.window_id, [])
        evidence, graph = best_graph_bubble(reads, CALL_CONFIG)
        ceiling_positive = (
            evidence.abstain_reason is None
            and evidence.score >= CALL_THRESHOLD
        )
        ceiling[window.window_id] = {
            "reads": len(reads),
            "called": ceiling_positive,
            "evidence": asdict(evidence),
            "graph": graph,
        }
        matches = called_by_truth.get(window.window_id, [])
        best_match = max(
            matches,
            key=lambda row: row["evidence"]["score"],
            default=None,
        )
        total_truth = len(truth_fragments.get(window.window_id, set()))
        assigned_truth = len(
            assigned_truth_fragments.get(window.window_id, set())
        )
        locus_records.append(
            {
                "window_id": window.window_id,
                "stratum": window.stratum,
                "divergence": window.divergence,
                "truth_fragments": total_truth,
                "assigned_truth_fragments": assigned_truth,
                "assignment_coverage": (
                    assigned_truth / total_truth if total_truth else 0.0
                ),
                "ceiling_called": ceiling_positive,
                "frontend_called": best_match is not None,
                "alternate_fraction": (
                    best_match["evidence"]["alternate_fraction"]
                    if best_match
                    else None
                ),
                "band_width_bp": (
                    best_match["evidence"]["path_length"]
                    if best_match
                    else None
                ),
                "support_cv": (
                    best_match["evidence"]["support_cv"]
                    if best_match
                    else None
                ),
                "matched_chunk": (
                    best_match["chunk_id"] if best_match else None
                ),
                "locus_abstain": assigned_truth < CALL_CONFIG.min_fragments,
            }
        )

    ceiling_positive = [row for row in locus_records if row["ceiling_called"]]
    retained = [
        row for row in ceiling_positive if row["frontend_called"]
    ]
    called_loci = [row for row in locus_records if row["frontend_called"]]
    fractions = np.asarray(
        [
            row["alternate_fraction"]
            for row in called_loci
            if row["alternate_fraction"] is not None
        ],
        dtype=float,
    )
    fraction_cv = (
        float(np.std(fractions) / max(np.mean(fractions), 1e-9))
        if len(fractions)
        else None
    )
    widths = np.asarray(
        [
            row["band_width_bp"]
            for row in called_loci
            if row["band_width_bp"] is not None
        ],
        dtype=float,
    )
    band_width_cv = (
        float(np.std(widths) / max(np.mean(widths), 1e-9))
        if len(widths)
        else None
    )
    eligible_loci = [
        row for row in locus_records if not row["locus_abstain"]
    ]
    sample_abstain = len(eligible_loci) < 3
    sample_call = (
        not sample_abstain
        and len(called_loci) >= 3
        and fraction_cv is not None
        and fraction_cv <= 0.50
    )
    false_calls = (
        sum(record["called"] for record in call_records)
        if minor_coverage == 0
        else None
    )
    callable_mb = (
        major.total_length
        * (assigned_pairs / max(1, total_pairs))
        / 1_000_000
    )
    return {
        "library_id": library_id,
        "frontend": index.name,
        "seed": seed,
        "major_coverage": major_coverage,
        "minor_coverage": minor_coverage,
        "total_coverage": major_coverage + minor_coverage,
        "error_rate": error_rate,
        "pairs": total_pairs,
        "assigned_pairs": assigned_pairs,
        "assigned_pair_fraction": assigned_pairs / max(1, total_pairs),
        "duplicate_chunk_assignments": duplicate_chunk_assignments,
        "mate_propagations": mate_propagations,
        "bounded_gap_bridges": bounded_gap_bridges,
        "assignment_reason_counts": dict(reasons),
        "median_top_hits": float(np.median(hit_values)),
        "median_indexed_minimizers": float(np.median(indexed_values)),
        "callable_chunks": callable_chunks,
        "prefilter_chunks": prefilter_chunks,
        "called_chunks": int(sum(row["called"] for row in call_records)),
        "callable_mb": callable_mb,
        "false_calls": false_calls,
        "false_bubbles_per_mb": (
            false_calls / max(callable_mb, 1e-9)
            if false_calls is not None
            else None
        ),
        "ceiling_positive_loci": len(ceiling_positive),
        "retained_loci": len(retained),
        "bubble_retention": (
            len(retained) / len(ceiling_positive)
            if ceiling_positive
            else None
        ),
        "called_loci": len(called_loci),
        "alternate_fraction_cv": fraction_cv,
        "band_width_cv": band_width_cv,
        "locus_abstentions": sum(row["locus_abstain"] for row in locus_records),
        "locus_abstention_rate": float(
            np.mean([row["locus_abstain"] for row in locus_records])
        ),
        "sample_call": sample_call,
        "sample_abstain": sample_abstain,
        "loci": locus_records,
        "ceiling": ceiling,
        "candidate_calls": call_records,
        "runtime_seconds": time.perf_counter() - started,
        "parent_peak_rss_gb": peak_rss_gb(),
        "max_worker_peak_rss_gb": max_worker_rss_gb,
        "call_workers": CALL_WORKERS,
        "peak_rss_gb": (
            peak_rss_gb() + CALL_WORKERS * max_worker_rss_gb
        ),
    }


def normalize_call_loci(row: dict, index: FrontendIndex) -> dict:
    """Deduplicate overlapping called chunks into the frozen 2 kb loci."""
    raw_calls = [
        record["chunk_id"]
        for record in row.get("candidate_calls", [])
        if record["called"]
    ]
    ordered = sorted(
        (
            index.chunks[chunk_id].group,
            index.chunks[chunk_id].order,
            chunk_id,
        )
        for chunk_id in raw_calls
    )
    clusters: list[list[tuple[int, int, int]]] = []
    # External chunks step by 1 kb; learned chunks step by 80 minimizers,
    # approximately 0.8 kb. A gap of two orders is therefore bounded by the
    # preregistered 2 kb deduplication radius in either index.
    for item in ordered:
        if (
            not clusters
            or item[0] != clusters[-1][-1][0]
            or item[1] - clusters[-1][-1][1] > 2
        ):
            clusters.append([item])
        else:
            clusters[-1].append(item)
    deduplicated = len(clusters)
    row["raw_called_chunks"] = len(raw_calls)
    row["deduplicated_called_loci"] = deduplicated
    row["called_locus_clusters"] = [
        [item[2] for item in cluster]
        for cluster in clusters
    ]
    row["called_chunks"] = len(raw_calls)
    if row["minor_coverage"] == 0:
        row["false_calls"] = deduplicated
        row["false_bubbles_per_mb"] = deduplicated / max(
            row["callable_mb"],
            1e-9,
        )
    return row


def compact_library_row(row: dict) -> dict:
    """Remove full per-candidate graphs while preserving all locus calls."""
    compact = {
        key: value
        for key, value in row.items()
        if key != "candidate_calls"
    }
    examples = []
    for record in row.get("candidate_calls", []):
        if not record["called"]:
            continue
        evidence = record["evidence"]
        examples.append(
            {
                "chunk_id": record["chunk_id"],
                "reads": record["reads"],
                "matched_truth": record["matched_truth"],
                "score": evidence["score"],
                "independent_fragments": evidence[
                    "independent_fragments"
                ],
                "alternate_fraction": evidence["alternate_fraction"],
                "support_cv": evidence["support_cv"],
                "path_length": evidence["path_length"],
            }
        )
        if len(examples) == 20:
            break
    compact["called_candidate_examples"] = examples
    compact["candidate_record_policy"] = (
        "All library/locus calls and deduplicated called-chunk clusters are "
        "retained; full per-candidate graphs remain in the ignored resumable "
        "checkpoint."
    )
    return compact


def summarize_gates(rows: list[dict], split: str) -> dict:
    if split != "heldout":
        return {
            "evaluated": False,
            "reason": "gates_are_reserved_for_heldout_libraries",
        }

    def select(frontend: str, major: int, minor: int, error: float) -> list[dict]:
        return [
            row
            for row in rows
            if row["frontend"] == frontend
            and row["major_coverage"] == major
            and row["minor_coverage"] == minor
            and math.isclose(row["error_rate"], error)
        ]

    methods = ("external_pangenome", "reference_free_unitig")
    positive = {
        method: select(method, 15, 5, 0.002) for method in methods
    }
    negative = {
        method: select(method, 20, 0, 0.002) for method in methods
    }
    stress = {
        method: select(method, 95, 5, 0.010) for method in methods
    }
    all_positive = positive["external_pangenome"]
    ceiling_total = sum(row["ceiling_positive_loci"] for row in all_positive)
    ceiling_possible = len(all_positive) * len(all_positive[0]["loci"]) if all_positive else 0
    ceiling_rate = ceiling_total / max(1, ceiling_possible)
    gates: dict[str, dict] = {
        "coordinate_ceiling_power": {
            "value": ceiling_rate,
            "threshold": 0.75,
            "pass": ceiling_rate >= 0.75,
        }
    }
    for method in methods:
        retention_values = [
            row["bubble_retention"]
            for row in positive[method]
            if row["bubble_retention"] is not None
        ]
        retention = float(np.mean(retention_values)) if retention_values else 0.0
        minimum = 0.60 if method == "external_pangenome" else 0.40
        sample_calls = sum(row["sample_call"] for row in positive[method])
        negative_calls = sum(row["sample_call"] for row in negative[method])
        negative_fpr = max(
            (row["false_bubbles_per_mb"] or 0.0 for row in negative[method]),
            default=math.inf,
        )
        called_cvs = [
            row["alternate_fraction_cv"]
            for row in positive[method]
            if row["sample_call"] and row["alternate_fraction_cv"] is not None
        ]
        median_cv = float(np.median(called_cvs)) if called_cvs else math.inf
        stress_calls = sum(row["sample_call"] for row in stress[method])
        peak_memory = max(
            (row["peak_rss_gb"] for row in rows if row["frontend"] == method),
            default=math.inf,
        )
        gates[f"{method}_retention"] = {
            "value": retention,
            "threshold": minimum,
            "pass": retention >= minimum,
        }
        gates[f"{method}_20x5x_sample_calls"] = {
            "value": sample_calls,
            "threshold": 2,
            "pass": sample_calls >= 2,
        }
        gates[f"{method}_20x0x_sample_calls"] = {
            "value": negative_calls,
            "threshold": 0,
            "pass": negative_calls == 0,
        }
        gates[f"{method}_20x0x_false_bubbles_per_mb"] = {
            "value": negative_fpr,
            "threshold": 0.50,
            "pass": negative_fpr <= 0.50,
        }
        gates[f"{method}_positive_fraction_cv"] = {
            "value": None if not math.isfinite(median_cv) else median_cv,
            "threshold": 0.50,
            "pass": median_cv <= 0.50,
        }
        gates[f"{method}_stress_sample_calls"] = {
            "value": stress_calls,
            "threshold": 1,
            "pass": stress_calls >= 1,
        }
        gates[f"{method}_peak_rss_gb"] = {
            "value": peak_memory,
            "threshold": 16.0,
            "pass": peak_memory < 16.0,
        }
    powered = gates["coordinate_ceiling_power"]["pass"]
    passed = powered and all(
        gate["pass"]
        for name, gate in gates.items()
        if name != "coordinate_ceiling_power"
    )
    return {
        "evaluated": True,
        "powered": powered,
        "all_pass": passed,
        "expand_panel": passed,
        "gates": gates,
    }


def plot_results(rows: list[dict], path: Path) -> None:
    labels = [f"{row['frontend']}\n{row['library_id']}" for row in rows]
    retention = [
        row["bubble_retention"] if row["bubble_retention"] is not None else 0.0
        for row in rows
    ]
    assignment = [
        float(np.mean([locus["assignment_coverage"] for locus in row["loci"]]))
        for row in rows
    ]
    x = np.arange(len(rows))
    figure, axes = plt.subplots(2, 1, figsize=(max(9, len(rows) * 0.7), 8))
    axes[0].bar(x - 0.18, assignment, width=0.36, label="truth-read assignment")
    axes[0].bar(x + 0.18, retention, width=0.36, label="ceiling bubble retention")
    axes[0].set_ylim(0, 1.05)
    axes[0].set_ylabel("fraction")
    axes[0].legend()
    false_rates = [
        row["false_bubbles_per_mb"]
        if row["false_bubbles_per_mb"] is not None
        else 0.0
        for row in rows
    ]
    axes[1].bar(x, false_rates)
    axes[1].axhline(0.5, color="tab:red", linestyle="--", linewidth=1)
    axes[1].set_ylabel("false bubbles / callable Mb")
    axes[1].set_xticks(x, labels, rotation=75, ha="right", fontsize=7)
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def write_panel(
    windows: list[Window],
    audit: dict,
    assemblies: dict[str, Assembly],
    path: Path,
    seed: int,
) -> None:
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v3",
        "status": "frozen_before_detector_output",
        "seed": seed,
        "assemblies": {
            name: {
                "accession": assembly.entry.accession,
                "sha256": assembly.sha256,
                "length": assembly.total_length,
            }
            for name, assembly in assemblies.items()
        },
        "audit": audit,
        "windows": [asdict(window) for window in windows],
    }
    path.write_text(json.dumps(payload, indent=2) + "\n")


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    entries = read_manifest(args.manifest, Path("."))
    assemblies = {
        entry.isolate: load_assembly(entry)
        for entry in entries
        if entry.isolate in {"HDE06", "HDE04"}
    }
    major = assemblies["HDE06"]
    minor = assemblies["HDE04"]
    windows, panel_audit = select_v3_windows(major, minor, args.seed)
    panel_path = args.outdir / "kmer_sphere_v3_panel.json"
    write_panel(windows, panel_audit, assemblies, panel_path, args.seed)
    print(f"wrote frozen panel: {panel_path}", flush=True)
    if args.panel_only:
        return

    split = "development" if (args.quick or args.development_only) else "heldout"
    selected_windows = [window for window in windows if window.split == split]
    external = build_external_index(major)
    training_coverage = 2 if args.quick else TRAINING_COVERAGE
    reference_free = build_training_unitig_index(
        major,
        coverage=training_coverage,
        seed=args.seed + 101,
    )
    print(
        f"indexes: external={len(external.chunks)} chunks, "
        f"reference-free={len(reference_free.chunks)} chunks",
        flush=True,
    )

    if args.quick:
        conditions = (CORE_CONDITIONS[1],)
        replicates = 1
    elif args.development_only:
        conditions = CORE_CONDITIONS
        replicates = 1
    else:
        conditions = CORE_CONDITIONS
        replicates = HELDOUT_REPLICATES

    suffix = "quick" if args.quick else split
    checkpoint_path = args.outdir / f"kmer_sphere_v3_{suffix}.partial.json"
    rows: list[dict] = []
    if checkpoint_path.is_file():
        checkpoint = json.loads(checkpoint_path.read_text())
        expected = {
            "seed": args.seed,
            "split": split,
            "training_coverage": training_coverage,
        }
        if checkpoint.get("identity") != expected:
            raise ValueError(
                f"Checkpoint identity mismatch in {checkpoint_path}"
            )
        rows = checkpoint.get("libraries", [])
        print(
            f"resuming {len(rows)} completed frontend libraries from "
            f"{checkpoint_path}",
            flush=True,
        )
    indexes_by_name = {
        external.name: external,
        reference_free.name: reference_free,
    }
    rows = [
        normalize_call_loci(row, indexes_by_name[row["frontend"]])
        for row in rows
    ]
    completed = {
        (row["library_id"], row["frontend"])
        for row in rows
    }
    for condition_index, (condition, major_cov, minor_cov, error) in enumerate(
        conditions
    ):
        for replicate in range(replicates):
            library_seed = (
                args.seed
                + (10_000 if split == "heldout" else 1_000)
                + condition_index * 100
                + replicate
            )
            library_id = f"{split}_{condition}_r{replicate}"
            for index in (external, reference_free):
                key = (library_id, index.name)
                if key in completed:
                    print(f"skipping completed {library_id} / {index.name}")
                    continue
                print(f"starting {library_id} / {index.name}", flush=True)
                row = evaluate_frontend_library(
                    index,
                    major,
                    minor,
                    selected_windows,
                    major_cov,
                    minor_cov,
                    error,
                    library_seed,
                    library_id,
                )
                normalize_call_loci(row, index)
                rows.append(row)
                completed.add(key)
                checkpoint_path.write_text(
                    json.dumps(
                        {
                            "identity": {
                                "seed": args.seed,
                                "split": split,
                                "training_coverage": training_coverage,
                            },
                            "libraries": rows,
                        },
                        indent=2,
                    )
                    + "\n"
                )
                gc.collect()

    gates = summarize_gates(rows, split)
    result = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v3",
        "status": "quick_development" if args.quick else split,
        "preregistration": "docs/kmer-sphere-v3-preregistration.md",
        "leakage_audit": {
            "algorithm_inputs": ["read names", "read sequences", "mate linkage"],
            "external_template": major.entry.accession,
            "reference_free_training": (
                f"independent unlabeled HDE06-only {training_coverage}x reads"
            ),
            "forbidden_from_frontends": [
                "HDE04 sequence",
                "strain labels",
                "simulator coordinates",
                "truth-window coordinates",
                "held-out reads during index construction",
            ],
            "evaluation_only": [
                "strain origin",
                "source contig",
                "source fragment interval",
                "truth windows",
            ],
        },
        "parameters": {
            "seed": args.seed,
            "read_length": READ_LENGTH,
            "fragment_mean": FRAGMENT_MEAN,
            "fragment_sd": FRAGMENT_SD,
            "minimizer_k": MINIMIZER_K,
            "minimizer_window": MINIMIZER_WINDOW,
            "max_index_bucket": MAX_INDEX_BUCKET,
            "min_assign_hits": MIN_ASSIGN_HITS,
            "min_assign_fraction": MIN_ASSIGN_FRACTION,
            "call_config": asdict(CALL_CONFIG),
            "call_threshold": CALL_THRESHOLD,
            "conditions": [
                {
                    "name": name,
                    "major_coverage": major_cov,
                    "minor_coverage": minor_cov,
                    "error_rate": error,
                }
                for name, major_cov, minor_cov, error in conditions
            ],
            "replicates": replicates,
        },
        "indexes": {
            external.name: external.diagnostics,
            reference_free.name: reference_free.diagnostics,
        },
        "panel": str(panel_path),
        "libraries": [compact_library_row(row) for row in rows],
        "gates": gates,
        "peak_rss_gb": max(
            [peak_rss_gb()] + [row["peak_rss_gb"] for row in rows]
        ),
    }
    result_path = args.outdir / f"kmer_sphere_v3_{suffix}.json"
    plot_path = args.outdir / f"kmer_sphere_v3_{suffix}.png"
    result_path.write_text(json.dumps(result, indent=2) + "\n")
    plot_results(rows, plot_path)
    print(f"wrote {result_path}", flush=True)
    print(f"wrote {plot_path}", flush=True)


if __name__ == "__main__":
    main()
