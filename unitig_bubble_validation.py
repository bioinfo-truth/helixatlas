#!/usr/bin/env python3
"""Validate dominant-unitig backbones and local bubble evidence.

The deployable method is reference-free: it builds a pruned de Bruijn graph
from reads, treats the higher-coverage path as the dominant band, and calls
only alternate paths that have independent fragment support and rejoin the
band on both sides. External-reference and coordinate-oracle modes decompose
anchoring, assembly, and signal limitations; strain labels remain evaluation
only in every mode.
"""

from __future__ import annotations

import argparse
import json
import math
import time
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, replace
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from sklearn.metrics import average_precision_score

from flow_band_validation import (
    LOCAL_LENGTH,
    WINDOW_LENGTH,
    Window,
    choose_threshold,
    divergence_stratum,
    is_positive_truth,
    kmer_divergence,
    oriented_interval,
    select_windows,
    simulate_library_window,
    truth_profile,
    windows_overlap,
)
from linkage_diffusion_validation import minimizer_overlap_edges
from pilot import ReadRecord, reverse_complement
from whole_genome_benchmark import (
    AnchorMatch,
    Assembly,
    load_assembly,
    read_manifest,
    shared_unique_anchors,
)


V1_SEED = 20260730
V2_SMOKE_SEED = 20260801
V2_SEED = 20260802
TOTAL_COVERAGE = 20
MINOR_COVERAGES = (0, 5)
ERROR_RATES = (0.002, 0.01)
REPLICATES = 3
WINDOWS_PER_STRATUM_PER_SPLIT = {
    "conserved": 1,
    "low": 4,
    "medium": 4,
    "high": 4,
}
STRATA = ("conserved", "low", "medium", "high")
REFERENCE_SEED_KMER = 15
REFERENCE_MIN_HITS = 2
MAX_BUBBLE_EDGES = 2_000
MAX_FRESH_ANCHORS = 4_702
PILEUP_REJOIN_FLANK = 40
PILEUP_VARIANT_GAP = 80


@dataclass(frozen=True)
class BubbleConfig:
    name: str
    kmer: int
    min_count: int
    min_fragments: int


CONFIGS = tuple(
    BubbleConfig(f"k{k}_c{count}_f{fragments}", k, count, fragments)
    for k in (21, 31)
    for count in (2, 3)
    for fragments in (3, 4)
)

METHODS = (
    "no_template",
    "self_unitig",
    "external_reference",
    "coordinate_oracle",
)


@dataclass
class BubbleEvidence:
    score: float
    independent_fragments: int
    continuity: float
    left_rejoin: bool
    right_rejoin: bool
    alternate_fraction: float
    support_cv: float | None
    path_length: int
    candidate_count: int
    mapped_read_fraction: float
    abstain_reason: str | None


@dataclass
class DeBruijnBuild:
    graph: nx.DiGraph
    template_edges: set[tuple[str, str]]
    raw_edges: int
    retained_edges: int


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/whole_genome_panel.tsv"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=V2_SEED)
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Run one error rate, one replicate, and two graph configs.",
    )
    parser.add_argument(
        "--panel-only",
        action="store_true",
        help="Generate and validate the fresh panel without simulating reads.",
    )
    parser.add_argument(
        "--development-only",
        action="store_true",
        help="Run all configs on development libraries without held-out reads.",
    )
    return parser.parse_args()


def fragment_id(read: ReadRecord) -> str:
    return read.name.rsplit("/", 1)[0]


def iter_kmers(sequence: str, kmer: int):
    for start in range(len(sequence) - kmer + 1):
        word = sequence[start : start + kmer]
        if set(word) <= {"A", "C", "G", "T"}:
            yield start, word


def _edge_from_kmer(word: str) -> tuple[str, str]:
    return word[:-1], word[1:]


def build_debruijn_graph(
    reads: list[ReadRecord],
    config: BubbleConfig,
    template: str | tuple[str, ...] | None = None,
) -> DeBruijnBuild:
    counts: Counter[tuple[str, str]] = Counter()
    fragments: dict[tuple[str, str], set[str]] = defaultdict(set)
    for read in reads:
        read_fragment = fragment_id(read)
        for oriented in (read.sequence, reverse_complement(read.sequence)):
            for _, word in iter_kmers(oriented, config.kmer):
                edge = _edge_from_kmer(word)
                counts[edge] += 1
                fragments[edge].add(read_fragment)

    template_edges: set[tuple[str, str]] = set()
    if template is not None:
        templates = (template,) if isinstance(template, str) else template
        for template_sequence in templates:
            for oriented in (
                template_sequence,
                reverse_complement(template_sequence),
            ):
                for _, word in iter_kmers(oriented, config.kmer):
                    template_edges.add(_edge_from_kmer(word))

    retained = {
        edge
        for edge, count in counts.items()
        if count >= config.min_count
    } | template_edges
    graph = nx.DiGraph()
    for left, right in retained:
        graph.add_edge(
            left,
            right,
            count=int(counts.get((left, right), 0)),
            fragments=frozenset(fragments.get((left, right), set())),
            template=(left, right) in template_edges,
        )
    return DeBruijnBuild(
        graph=graph,
        template_edges=template_edges,
        raw_edges=len(counts),
        retained_edges=len(retained),
    )


def trace_linear_path(
    graph: nx.DiGraph,
    start: str,
    first: str,
    max_edges: int = MAX_BUBBLE_EDGES,
) -> list[str]:
    path = [start, first]
    seen = {start}
    current = first
    while (
        len(path) - 1 < max_edges
        and current not in seen
        and graph.in_degree(current) == 1
        and graph.out_degree(current) == 1
    ):
        seen.add(current)
        successor = next(iter(graph.successors(current)))
        path.append(successor)
        current = successor
    return path


def path_edges(path: list[str]) -> list[tuple[str, str]]:
    return list(zip(path[:-1], path[1:], strict=True))


def path_sequence(path: list[str]) -> str:
    if not path:
        return ""
    return path[0] + "".join(node[-1] for node in path[1:])


def path_read_support(
    graph: nx.DiGraph,
    path: list[str],
) -> tuple[float, float, set[str], list[int]]:
    edges = path_edges(path)
    counts = [int(graph.edges[edge]["count"]) for edge in edges]
    all_fragments = set().union(
        *(set(graph.edges[edge]["fragments"]) for edge in edges)
    )
    mean_count = float(np.mean(counts)) if counts else 0.0
    template_fraction = float(
        np.mean([bool(graph.edges[edge]["template"]) for edge in edges])
        if edges
        else 0.0
    )
    return mean_count, template_fraction, all_fragments, counts


def supporting_fragments(
    graph: nx.DiGraph,
    alternate_path: list[str],
    dominant_path: list[str],
) -> set[str]:
    alternate_edges = set(path_edges(alternate_path))
    dominant_edges = set(path_edges(dominant_path))
    specific_edges = alternate_edges - dominant_edges
    if not specific_edges:
        return set()
    per_fragment: Counter[str] = Counter()
    for edge in specific_edges:
        for member in graph.edges[edge]["fragments"]:
            per_fragment[str(member)] += 1
    required_edges = max(1, min(3, math.ceil(len(specific_edges) * 0.10)))
    return {
        member
        for member, count in per_fragment.items()
        if count >= required_edges
    }


def _flank_supported(
    graph: nx.DiGraph,
    node: str,
    incoming: bool,
    min_count: int,
) -> bool:
    edges = graph.in_edges(node) if incoming else graph.out_edges(node)
    return any(
        int(graph.edges[edge]["count"]) >= min_count for edge in edges
    )


def find_graph_bubbles(
    build: DeBruijnBuild,
    config: BubbleConfig,
    prefer_template: bool,
) -> list[BubbleEvidence]:
    graph = build.graph
    candidates: list[tuple[tuple, BubbleEvidence]] = []
    seen: set[tuple[str, str, str]] = set()
    for branch in graph:
        successors = list(graph.successors(branch))
        if len(successors) < 2:
            continue
        traced = [
            trace_linear_path(graph, branch, successor)
            for successor in successors
        ]
        by_end: dict[str, list[list[str]]] = defaultdict(list)
        for path in traced:
            if len(path) > 1:
                by_end[path[-1]].append(path)
        for rejoin, paths in by_end.items():
            if len(paths) < 2 or rejoin == branch:
                continue
            for left_path, right_path in combinations(paths, 2):
                left_support = path_read_support(graph, left_path)
                right_support = path_read_support(graph, right_path)
                if prefer_template and (
                    left_support[1] != right_support[1]
                ):
                    dominant, alternate = (
                        (left_path, right_path)
                        if left_support[1] > right_support[1]
                        else (right_path, left_path)
                    )
                else:
                    dominant, alternate = (
                        (left_path, right_path)
                        if left_support[0] >= right_support[0]
                        else (right_path, left_path)
                    )
                dominant_support = path_read_support(graph, dominant)
                alternate_support = path_read_support(graph, alternate)
                canonical = min(
                    path_sequence(alternate),
                    reverse_complement(path_sequence(alternate)),
                )
                key = (branch, rejoin, canonical)
                if key in seen:
                    continue
                seen.add(key)
                members = supporting_fragments(
                    graph,
                    alternate,
                    dominant,
                )
                alternate_counts = alternate_support[3]
                continuity = float(
                    np.mean(
                        [
                            count >= config.min_count
                            for count in alternate_counts
                        ]
                    )
                    if alternate_counts
                    else 0.0
                )
                left_rejoin = _flank_supported(
                    graph,
                    branch,
                    True,
                    config.min_count,
                )
                right_rejoin = _flank_supported(
                    graph,
                    rejoin,
                    False,
                    config.min_count,
                )
                denominator = dominant_support[0] + alternate_support[0]
                alternate_fraction = (
                    alternate_support[0] / denominator
                    if denominator > 0
                    else 0.0
                )
                support_cv = (
                    float(
                        np.std(alternate_counts)
                        / max(np.mean(alternate_counts), 1e-9)
                    )
                    if alternate_counts
                    else None
                )
                path_length = max(
                    len(path_sequence(dominant)),
                    len(path_sequence(alternate)),
                )
                score = (
                    len(members)
                    * continuity
                    * (0.5 + 0.5 * float(left_rejoin and right_rejoin))
                    * min(1.0, path_length / 100.0)
                )
                evidence = BubbleEvidence(
                    score=float(score),
                    independent_fragments=len(members),
                    continuity=continuity,
                    left_rejoin=left_rejoin,
                    right_rejoin=right_rejoin,
                    alternate_fraction=float(
                        min(alternate_fraction, 1.0 - alternate_fraction)
                    ),
                    support_cv=support_cv,
                    path_length=path_length,
                    candidate_count=0,
                    mapped_read_fraction=1.0,
                    abstain_reason=None,
                )
                ranking = (
                    evidence.score,
                    evidence.independent_fragments,
                    evidence.path_length,
                )
                candidates.append((ranking, evidence))
    count = len(candidates)
    for _, evidence in candidates:
        evidence.candidate_count = count
        if evidence.independent_fragments < config.min_fragments:
            evidence.abstain_reason = "insufficient_independent_fragments"
        elif evidence.continuity < 0.80:
            evidence.abstain_reason = "insufficient_path_continuity"
        elif not (evidence.left_rejoin and evidence.right_rejoin):
            evidence.abstain_reason = "missing_flank_rejoin"
    return [item[1] for item in sorted(candidates, reverse=True, key=lambda x: x[0])]


def empty_evidence(reason: str, mapped_fraction: float = 0.0) -> BubbleEvidence:
    return BubbleEvidence(
        score=0.0,
        independent_fragments=0,
        continuity=0.0,
        left_rejoin=False,
        right_rejoin=False,
        alternate_fraction=0.0,
        support_cv=None,
        path_length=0,
        candidate_count=0,
        mapped_read_fraction=mapped_fraction,
        abstain_reason=reason,
    )


def best_graph_bubble(
    reads: list[ReadRecord],
    config: BubbleConfig,
    template: str | None = None,
) -> tuple[BubbleEvidence, dict]:
    build = build_debruijn_graph(reads, config, template)
    candidates = find_graph_bubbles(
        build,
        config,
        prefer_template=template is not None,
    )
    evidence = (
        candidates[0] if candidates else empty_evidence("no_rejoining_bubble")
    )
    return evidence, {
        "nodes": build.graph.number_of_nodes(),
        "raw_edges": build.raw_edges,
        "retained_edges": build.retained_edges,
        "weak_components": (
            nx.number_weakly_connected_components(build.graph)
            if build.graph.number_of_nodes()
            else 0
        ),
        "candidate_bubbles": len(candidates),
    }


def map_reads_to_reference(
    reads: list[ReadRecord],
    reference: str,
    seed_kmer: int = REFERENCE_SEED_KMER,
    min_hits: int = REFERENCE_MIN_HITS,
) -> list[tuple[str, int, str]]:
    positions: dict[str, list[int]] = defaultdict(list)
    for start, word in iter_kmers(reference, seed_kmer):
        positions[word].append(start)
    unique = {
        word: locations[0]
        for word, locations in positions.items()
        if len(locations) == 1
    }
    mapped = []
    for read in reads:
        best: tuple[int, int, str] | None = None
        for oriented in (read.sequence, reverse_complement(read.sequence)):
            offsets: Counter[int] = Counter()
            for offset, word in iter_kmers(oriented, seed_kmer):
                if word in unique:
                    offsets[unique[word] - offset] += 1
            if not offsets:
                continue
            start, hits = max(
                offsets.items(),
                key=lambda item: (item[1], -abs(item[0])),
            )
            candidate = (hits, start, oriented)
            if best is None or candidate[0] > best[0]:
                best = candidate
        if (
            best is not None
            and best[0] >= min_hits
            and best[1] < len(reference)
            and best[1] + len(best[2]) > 0
        ):
            mapped.append((fragment_id(read), best[1], best[2]))
    return mapped


def coordinate_oracle_bubble(
    reads: list[ReadRecord],
    reference: str,
    alternate: str,
    config: BubbleConfig,
    self_evidence: BubbleEvidence | None = None,
) -> BubbleEvidence:
    variant_positions = [
        position
        for position, (left, right) in enumerate(
            zip(reference, alternate, strict=True)
        )
        if left != right
    ]
    groups = _group_positions(variant_positions)
    candidates = []
    for group in groups:
        minor_coverage = []
        major_coverage = []
        minor_members: set[str] = set()
        for position in group:
            minor_at_position = {
                fragment_id(read)
                for read in reads
                if read.strain == 1
                and read.start <= position < read.start + len(read.sequence)
            }
            major_at_position = {
                fragment_id(read)
                for read in reads
                if read.strain == 0
                and read.start <= position < read.start + len(read.sequence)
            }
            minor_coverage.append(len(minor_at_position))
            major_coverage.append(len(major_at_position))
            minor_members.update(minor_at_position)

        def clean_truth_flank(start: int, end: int) -> bool:
            equal_run = 0
            best_run = 0
            for position in range(max(0, start), min(len(reference), end)):
                if reference[position] == alternate[position]:
                    equal_run += 1
                    best_run = max(best_run, equal_run)
                else:
                    equal_run = 0
            return best_run >= 10

        left_rejoin = clean_truth_flank(
            group[0] - PILEUP_REJOIN_FLANK,
            group[0],
        )
        right_rejoin = clean_truth_flank(
            group[-1] + 1,
            group[-1] + PILEUP_REJOIN_FLANK + 1,
        )
        continuity = float(
            np.mean(
                [
                    count >= config.min_count
                    for count in minor_coverage
                ]
            )
        )
        alternate_fractions = [
            minor / max(1, minor + major)
            for minor, major in zip(
                minor_coverage,
                major_coverage,
                strict=True,
            )
            if minor + major > 0
        ]
        support_cv = float(
            np.std(minor_coverage)
            / max(np.mean(minor_coverage), 1e-9)
        )
        score = (
            len(minor_members)
            * continuity
            * (0.5 + 0.5 * float(left_rejoin and right_rejoin))
            * min(1.0, max(1, len(group)) / 3.0)
        )
        candidates.append(
            BubbleEvidence(
                score=float(score),
                independent_fragments=len(minor_members),
                continuity=continuity,
                left_rejoin=left_rejoin,
                right_rejoin=right_rejoin,
                alternate_fraction=float(
                    np.median(alternate_fractions)
                    if alternate_fractions
                    else 0.0
                ),
                support_cv=support_cv,
                path_length=group[-1] - group[0] + 1,
                candidate_count=len(groups),
                mapped_read_fraction=1.0,
                abstain_reason=None,
            )
        )
    coordinate_evidence = (
        max(
            candidates,
            key=lambda item: (
                item.score,
                item.independent_fragments,
                item.path_length,
            ),
        )
        if candidates
        else empty_evidence("no_truth_sequence_branch", 1.0)
    )
    if coordinate_evidence.independent_fragments < config.min_fragments:
        coordinate_evidence.abstain_reason = (
            "insufficient_independent_fragments"
        )
    elif coordinate_evidence.continuity < 0.80:
        coordinate_evidence.abstain_reason = (
            "insufficient_path_continuity"
        )
    elif not (
        coordinate_evidence.left_rejoin
        and coordinate_evidence.right_rejoin
    ):
        coordinate_evidence.abstain_reason = "missing_flank_rejoin"

    truth_build = build_debruijn_graph(
        reads,
        config,
        template=(reference, alternate),
    )
    truth_candidates = find_graph_bubbles(
        truth_build,
        config,
        prefer_template=False,
    )
    truth_evidence = (
        truth_candidates[0]
        if truth_candidates
        else empty_evidence("no_truth_graph_bubble", 1.0)
    )
    if self_evidence is None:
        self_evidence, _ = best_graph_bubble(reads, config)
    return max(
        (
            replace(coordinate_evidence, mapped_read_fraction=1.0),
            replace(truth_evidence, mapped_read_fraction=1.0),
            replace(self_evidence, mapped_read_fraction=1.0),
        ),
        key=lambda item: (
            item.abstain_reason is None,
            item.score,
            item.independent_fragments,
            item.path_length,
        ),
    )


def _group_positions(
    positions: list[int],
    max_gap: int = PILEUP_VARIANT_GAP,
) -> list[list[int]]:
    if not positions:
        return []
    groups = [[positions[0]]]
    for position in positions[1:]:
        if position - groups[-1][-1] <= max_gap:
            groups[-1].append(position)
        else:
            groups.append([position])
    return groups


def pileup_bubble(
    mapped_reads: list[tuple[str, int, str]],
    total_reads: int,
    config: BubbleConfig,
    reference_length: int = LOCAL_LENGTH,
) -> BubbleEvidence:
    pileup: list[dict[str, set[str]]] = [
        defaultdict(set) for _ in range(reference_length)
    ]
    for member, start, sequence in mapped_reads:
        for offset, base in enumerate(sequence):
            position = start + offset
            if 0 <= position < reference_length and base in "ACGT":
                pileup[position][base].add(member)

    alternate_at: dict[int, tuple[str, set[str], int]] = {}
    for position, alleles in enumerate(pileup):
        ranked = sorted(
            (
                (len(members), base, members)
                for base, members in alleles.items()
            ),
            reverse=True,
        )
        if len(ranked) < 2 or ranked[1][0] < config.min_count:
            continue
        alternate_at[position] = (
            ranked[1][1],
            set(ranked[1][2]),
            ranked[0][0],
        )
    groups = _group_positions(sorted(alternate_at))
    candidates: list[BubbleEvidence] = []
    for group in groups:
        per_fragment: Counter[str] = Counter()
        minor_counts = []
        fractions = []
        for position in group:
            _, members, major_count = alternate_at[position]
            per_fragment.update(members)
            minor_counts.append(len(members))
            fractions.append(
                len(members) / max(1, len(members) + major_count)
            )
        required_sites = max(1, min(3, math.ceil(len(group) * 0.10)))
        supporting = {
            member
            for member, count in per_fragment.items()
            if count >= required_sites
        }
        left_start = max(0, group[0] - PILEUP_REJOIN_FLANK)
        right_end = min(
            reference_length,
            group[-1] + PILEUP_REJOIN_FLANK + 1,
        )
        left_positions = range(left_start, group[0])
        right_positions = range(group[-1] + 1, right_end)

        def clean_covered(positions_to_check) -> bool:
            informative = 0
            for position in positions_to_check:
                counts = sorted(
                    (len(members) for members in pileup[position].values()),
                    reverse=True,
                )
                if counts and counts[0] >= config.min_count:
                    informative += 1
                    if len(counts) > 1 and counts[1] >= config.min_count:
                        return False
            return informative >= min(10, PILEUP_REJOIN_FLANK // 2)

        left_rejoin = clean_covered(left_positions)
        right_rejoin = clean_covered(right_positions)
        continuity = float(
            np.mean(
                [
                    len(alternate_at[position][1]) >= config.min_count
                    for position in group
                ]
            )
        )
        support_cv = float(
            np.std(minor_counts) / max(np.mean(minor_counts), 1e-9)
        )
        path_length = group[-1] - group[0] + 1
        score = (
            len(supporting)
            * continuity
            * (0.5 + 0.5 * float(left_rejoin and right_rejoin))
            * min(1.0, max(1, len(group)) / 3.0)
        )
        candidates.append(
            BubbleEvidence(
                score=float(score),
                independent_fragments=len(supporting),
                continuity=continuity,
                left_rejoin=left_rejoin,
                right_rejoin=right_rejoin,
                alternate_fraction=float(np.median(fractions)),
                support_cv=support_cv,
                path_length=path_length,
                candidate_count=len(groups),
                mapped_read_fraction=len(mapped_reads) / max(1, total_reads),
                abstain_reason=None,
            )
        )
    if not candidates:
        return empty_evidence(
            "no_supported_second_allele",
            len(mapped_reads) / max(1, total_reads),
        )
    evidence = max(
        candidates,
        key=lambda item: (
            item.score,
            item.independent_fragments,
            item.path_length,
        ),
    )
    if evidence.independent_fragments < config.min_fragments:
        evidence.abstain_reason = "insufficient_independent_fragments"
    elif evidence.continuity < 0.80:
        evidence.abstain_reason = "insufficient_path_continuity"
    elif not (evidence.left_rejoin and evidence.right_rejoin):
        evidence.abstain_reason = "missing_flank_rejoin"
    return evidence


def no_template_evidence(
    reads: list[ReadRecord],
    config: BubbleConfig,
) -> tuple[BubbleEvidence, dict]:
    edges, _ = minimizer_overlap_edges(reads)
    graph = nx.Graph()
    graph.add_nodes_from(range(len(reads)))
    graph.add_edges_from(edges)
    components = sorted(nx.connected_components(graph), key=len, reverse=True)
    supported = []
    for component in components[1:]:
        members = {fragment_id(reads[index]) for index in component}
        if len(members) >= config.min_fragments:
            supported.append((len(members), len(component)))
    if not supported:
        return empty_evidence("no_supported_alternate_component"), {
            "nodes": len(reads),
            "edges": len(edges),
            "components": len(components),
        }
    fragments, size = max(supported)
    evidence = BubbleEvidence(
        score=float(fragments),
        independent_fragments=fragments,
        continuity=0.0,
        left_rejoin=False,
        right_rejoin=False,
        alternate_fraction=size / max(1, len(reads)),
        support_cv=None,
        path_length=0,
        candidate_count=len(supported),
        mapped_read_fraction=1.0,
        abstain_reason="no_ordering_or_rejoin_evidence",
    )
    return evidence, {
        "nodes": len(reads),
        "edges": len(edges),
        "components": len(components),
    }


def evaluate_methods(
    reads: list[ReadRecord],
    reference: str,
    alternate: str,
    config: BubbleConfig,
) -> dict[str, tuple[BubbleEvidence, dict]]:
    no_template = no_template_evidence(reads, config)
    self_unitig = best_graph_bubble(reads, config)
    external_mapped = map_reads_to_reference(reads, reference)
    external = pileup_bubble(
        external_mapped,
        len(reads),
        config,
        len(reference),
    )
    oracle = coordinate_oracle_bubble(
        reads,
        reference,
        alternate,
        config,
        self_unitig[0],
    )
    return {
        "no_template": no_template,
        "self_unitig": self_unitig,
        "external_reference": (
            external,
            {
                "mapped_reads": len(external_mapped),
                "total_reads": len(reads),
            },
        ),
        "coordinate_oracle": (
            oracle,
            {
                "mapped_reads": len(reads),
                "total_reads": len(reads),
                "uses_simulator_provenance": True,
            },
        ),
    }


def select_fresh_windows(
    anchor: Assembly,
    target: Assembly,
    excluded: list[Window],
    seed: int,
    split_names: tuple[str, ...] = ("development", "heldout"),
) -> list[Window]:
    matches = shared_unique_anchors(
        anchor.longest_contig,
        target.longest_contig,
        max_loci=MAX_FRESH_ANCHORS,
        seed=seed,
    )
    candidates: dict[
        str,
        list[tuple[AnchorMatch, str, str, float]],
    ] = {name: [] for name in STRATA}
    for match in matches:
        if any(
            abs(match.anchor_position - old.anchor_position) < WINDOW_LENGTH
            or abs(match.target_position - old.target_position) < WINDOW_LENGTH
            for old in excluded
        ):
            continue
        try:
            left = oriented_interval(
                anchor.longest_contig,
                match.anchor_position,
                match.anchor_forward,
                LOCAL_LENGTH,
            )
            right = oriented_interval(
                target.longest_contig,
                match.target_position,
                match.target_forward,
                LOCAL_LENGTH,
            )
            oriented_interval(
                anchor.longest_contig,
                match.anchor_position,
                match.anchor_forward,
                WINDOW_LENGTH,
            )
            oriented_interval(
                target.longest_contig,
                match.target_position,
                match.target_forward,
                WINDOW_LENGTH,
            )
        except ValueError:
            continue
        divergence = kmer_divergence(left, right)
        stratum = divergence_stratum(divergence)
        if stratum is not None:
            candidates[stratum].append(
                (match, left, right, divergence)
            )

    rng = np.random.default_rng(seed + 17)
    chosen: list[tuple[str, AnchorMatch, str, str, float]] = []
    for stratum in STRATA:
        required = (
            len(split_names) * WINDOWS_PER_STRATUM_PER_SPLIT[stratum]
        )
        order = rng.permutation(len(candidates[stratum]))
        for index in order:
            item = candidates[stratum][int(index)]
            if any(
                windows_overlap(item[0], selected[1])
                for selected in chosen
            ):
                continue
            chosen.append((stratum, *item))
            if sum(row[0] == stratum for row in chosen) == required:
                break
        observed = sum(row[0] == stratum for row in chosen)
        if observed < required:
            raise ValueError(
                f"Only {observed} fresh {stratum} windows; need {required}"
            )

    windows = []
    for stratum in STRATA:
        group = sorted(
            (item for item in chosen if item[0] == stratum),
            key=lambda item: item[1].anchor_position,
        )
        for index, (_, match, left, right, divergence) in enumerate(group):
            split = split_names[index % len(split_names)]
            number = index // len(split_names)
            profile, peak = truth_profile(left, right)
            windows.append(
                Window(
                    window_id=f"v2_{split[:3]}_{stratum}_{number}",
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
    return sorted(
        windows,
        key=lambda item: (item.split, item.stratum, item.window_id),
    )


def evidence_record(evidence: BubbleEvidence) -> dict:
    return asdict(evidence)


def calibrate_threshold(rows: list[dict]) -> float:
    development = [row for row in rows if row["split"] == "development"]
    labels = np.asarray(
        [row["truth_positive"] for row in development],
        dtype=bool,
    )
    scores = np.asarray(
        [
            row["evidence"]["score"]
            if row["evidence"]["abstain_reason"] is None
            else 0.0
            for row in development
        ],
        dtype=float,
    )
    return choose_threshold(labels, scores)


def safe_auprc(labels: np.ndarray, scores: np.ndarray) -> float:
    return (
        float(average_precision_score(labels, scores))
        if np.any(labels)
        else 0.0
    )


def summarize_rows(
    rows: list[dict],
    threshold: float,
    split: str,
) -> dict:
    selected = [row for row in rows if row["split"] == split]
    labels = np.asarray(
        [row["truth_positive"] for row in selected],
        dtype=bool,
    )
    structural = np.asarray(
        [
            row["evidence"]["abstain_reason"] is None
            for row in selected
        ],
        dtype=bool,
    )
    raw_scores = np.asarray(
        [row["evidence"]["score"] for row in selected],
        dtype=float,
    )
    scores = np.where(structural, raw_scores, 0.0)
    calls = structural & (scores >= threshold)
    for row, call, abstain in zip(
        selected,
        calls,
        ~structural,
        strict=True,
    ):
        row["call"] = bool(call)
        row["abstain"] = bool(abstain)

    tp = int(np.sum(labels & calls))
    fp = int(np.sum(~labels & calls))
    fn = int(np.sum(labels & ~calls))
    tn = int(np.sum(~labels & ~calls))
    medium_high = np.asarray(
        [
            row["minor_coverage"] == 5
            and row["stratum"] in ("medium", "high")
            for row in selected
        ],
        dtype=bool,
    )
    single = np.asarray(
        [row["minor_coverage"] == 0 for row in selected],
        dtype=bool,
    )
    conserved = np.asarray(
        [
            row["minor_coverage"] == 5
            and row["stratum"] == "conserved"
            for row in selected
        ],
        dtype=bool,
    )

    libraries: dict[str, list[dict]] = defaultdict(list)
    for row in selected:
        libraries[row["library_id"]].append(row)
    library_records = []
    for library_id, group in sorted(libraries.items()):
        called = [
            row
            for row in group
            if row["call"] and row["stratum"] != "conserved"
        ]
        fractions = np.asarray(
            [
                row["evidence"]["alternate_fraction"]
                for row in called
            ],
            dtype=float,
        )
        fraction_cv = (
            float(
                np.std(fractions) / max(np.mean(fractions), 1e-9)
            )
            if len(fractions)
            else math.inf
        )
        library_records.append(
            {
                "library_id": library_id,
                "minor_coverage": group[0]["minor_coverage"],
                "sample_call": (
                    len(called) >= 3 and fraction_cv <= 0.50
                ),
                "called_nonconserved_windows": len(called),
                "alternate_fraction_cv": (
                    fraction_cv if math.isfinite(fraction_cv) else None
                ),
            }
        )
    sample_calls = {}
    for minor in MINOR_COVERAGES:
        group = [
            row
            for row in library_records
            if row["minor_coverage"] == minor
        ]
        count = int(sum(row["sample_call"] for row in group))
        sample_calls[str(minor)] = {
            "calls": count,
            "libraries": len(group),
            "call_rate": count / max(1, len(group)),
        }

    true_called = [
        row
        for row in selected
        if row["truth_positive"] and row["call"]
    ]
    return {
        "threshold": float(threshold),
        "branch_auprc": safe_auprc(labels, scores),
        "precision": tp / max(1, tp + fp),
        "recall": tp / max(1, tp + fn),
        "specificity": tn / max(1, tn + fp),
        "confusion": {"tp": tp, "fp": fp, "fn": fn, "tn": tn},
        "sample_calls": sample_calls,
        "medium_high_branch_recall": float(
            np.mean(calls[medium_high])
            if np.any(medium_high)
            else 0.0
        ),
        "single_strain_false_bubble_rate": float(
            np.mean(calls[single]) if np.any(single) else 0.0
        ),
        "conserved_false_bubble_rate": float(
            np.mean(calls[conserved]) if np.any(conserved) else 0.0
        ),
        "medium_high_positive_abstention": float(
            np.mean((~structural)[medium_high])
            if np.any(medium_high)
            else 1.0
        ),
        "called_true_support_fraction": float(
            np.mean(
                [
                    row["evidence"]["independent_fragments"] >= 3
                    for row in true_called
                ]
            )
            if true_called
            else 0.0
        ),
        "called_true_rejoin_fraction": float(
            np.mean(
                [
                    row["evidence"]["left_rejoin"]
                    and row["evidence"]["right_rejoin"]
                    for row in true_called
                ]
            )
            if true_called
            else 0.0
        ),
        "median_called_true_continuity": float(
            np.median(
                [
                    row["evidence"]["continuity"]
                    for row in true_called
                ]
            )
            if true_called
            else 0.0
        ),
        "mapped_read_fraction": float(
            np.mean(
                [
                    row["evidence"]["mapped_read_fraction"]
                    for row in selected
                ]
            )
        ),
        "abstain_reason_counts": dict(
            Counter(
                row["evidence"]["abstain_reason"] or "eligible"
                for row in selected
            )
        ),
        "library_records": library_records,
    }


def select_method_config(
    development: dict[str, dict[str, dict]],
    method: str,
) -> tuple[str, dict]:
    candidates = [
        config.name
        for config in CONFIGS
        if development[method][config.name][
            "single_strain_false_bubble_rate"
        ]
        <= 0.05
        and development[method][config.name][
            "conserved_false_bubble_rate"
        ]
        <= 0.05
    ]
    if not candidates:
        candidates = [config.name for config in CONFIGS]
    chosen = max(
        candidates,
        key=lambda name: (
            development[method][name]["medium_high_branch_recall"],
            development[method][name]["sample_calls"]["5"]["call_rate"],
            development[method][name]["branch_auprc"],
            -development[method][name][
                "medium_high_positive_abstention"
            ],
        ),
    )
    return chosen, {
        "eligible_configs": candidates,
        "selected": chosen,
        "selection_order": [
            "single-strain and conserved false-bubble constraints",
            "development medium/high recall",
            "development 5x sample detection",
            "development AUPRC",
            "lower development positive abstention",
        ],
    }


def advancement_gate(
    self_summary: dict,
    oracle_summary: dict,
) -> dict[str, dict]:
    criteria = {
        "sample_detection_20x_5x": {
            "observed": self_summary["sample_calls"]["5"]["call_rate"],
            "criterion": ">= 0.8333333333333334",
        },
        "medium_high_branch_recall": {
            "observed": self_summary["medium_high_branch_recall"],
            "criterion": ">= 0.75",
        },
        "single_strain_false_bubble_rate": {
            "observed": self_summary[
                "single_strain_false_bubble_rate"
            ],
            "criterion": "<= 0.05",
        },
        "conserved_false_bubble_rate": {
            "observed": self_summary["conserved_false_bubble_rate"],
            "criterion": "<= 0.05",
        },
        "medium_high_positive_abstention": {
            "observed": self_summary[
                "medium_high_positive_abstention"
            ],
            "criterion": "<= 0.25",
        },
        "called_true_fragment_support": {
            "observed": self_summary["called_true_support_fraction"],
            "criterion": ">= 1.0",
        },
        "called_true_rejoin_evidence": {
            "observed": self_summary["called_true_rejoin_fraction"],
            "criterion": ">= 0.90",
        },
        "called_true_path_continuity": {
            "observed": self_summary["median_called_true_continuity"],
            "criterion": ">= 0.80",
        },
        "oracle_medium_high_recall": {
            "observed": oracle_summary["medium_high_branch_recall"],
            "criterion": ">= 0.90",
        },
    }
    for item in criteria.values():
        operator, threshold = item["criterion"].split()
        item["passed"] = (
            item["observed"] >= float(threshold)
            if operator == ">="
            else item["observed"] <= float(threshold)
        )
    criteria["all_v2_gate_criteria"] = {
        "passed": all(item["passed"] for item in criteria.values())
    }
    return criteria


def diagnostic_gaps(heldout: dict[str, dict]) -> dict[str, float]:
    recalls = {
        method: heldout[method]["medium_high_branch_recall"]
        for method in METHODS
    }
    return {
        "signal_gap": 1.0 - recalls["coordinate_oracle"],
        "anchoring_gap": (
            recalls["coordinate_oracle"]
            - recalls["external_reference"]
        ),
        "assembly_gap": (
            recalls["external_reference"] - recalls["self_unitig"]
        ),
        "topology_gap": (
            recalls["self_unitig"] - recalls["no_template"]
        ),
    }


def paired_library_bootstrap(
    rows: list[dict],
    selected_configs: dict[str, str],
    thresholds: dict[tuple[str, str], float],
    seed: int,
    iterations: int = 2_000,
) -> dict:
    heldout = [
        row
        for row in rows
        if row["split"] == "heldout"
        and row["config"] == selected_configs[row["method"]]
    ]
    grouped: dict[str, dict[str, list[dict]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for row in heldout:
        grouped[row["method"]][row["library_id"]].append(row)
    ids = sorted(grouped["self_unitig"])
    strata = {
        minor: [
            library_id
            for library_id in ids
            if grouped["self_unitig"][library_id][0]["minor_coverage"]
            == minor
        ]
        for minor in MINOR_COVERAGES
    }
    rng = np.random.default_rng(seed)
    contrasts = {
        "external_minus_self_mh_recall": [],
        "oracle_minus_external_mh_recall": [],
        "self_minus_no_template_mh_recall": [],
        "external_minus_self_auprc": [],
        "oracle_minus_external_auprc": [],
    }
    for _ in range(iterations):
        draw = np.concatenate(
            [
                rng.choice(group, size=len(group), replace=True)
                for group in strata.values()
                if group
            ]
        )
        metrics = {}
        for method in METHODS:
            sample = [
                row
                for library_id in draw
                for row in grouped[method][str(library_id)]
            ]
            labels = np.asarray(
                [row["truth_positive"] for row in sample],
                dtype=bool,
            )
            structural = np.asarray(
                [
                    row["evidence"]["abstain_reason"] is None
                    for row in sample
                ],
                dtype=bool,
            )
            scores = np.asarray(
                [row["evidence"]["score"] for row in sample],
                dtype=float,
            )
            scores = np.where(structural, scores, 0.0)
            threshold = thresholds[
                (method, selected_configs[method])
            ]
            calls = structural & (scores >= threshold)
            medium_high = np.asarray(
                [
                    row["minor_coverage"] == 5
                    and row["stratum"] in ("medium", "high")
                    for row in sample
                ],
                dtype=bool,
            )
            metrics[method] = {
                "mh_recall": float(np.mean(calls[medium_high])),
                "auprc": safe_auprc(labels, scores),
            }
        contrasts["external_minus_self_mh_recall"].append(
            metrics["external_reference"]["mh_recall"]
            - metrics["self_unitig"]["mh_recall"]
        )
        contrasts["oracle_minus_external_mh_recall"].append(
            metrics["coordinate_oracle"]["mh_recall"]
            - metrics["external_reference"]["mh_recall"]
        )
        contrasts["self_minus_no_template_mh_recall"].append(
            metrics["self_unitig"]["mh_recall"]
            - metrics["no_template"]["mh_recall"]
        )
        contrasts["external_minus_self_auprc"].append(
            metrics["external_reference"]["auprc"]
            - metrics["self_unitig"]["auprc"]
        )
        contrasts["oracle_minus_external_auprc"].append(
            metrics["coordinate_oracle"]["auprc"]
            - metrics["external_reference"]["auprc"]
        )
    return {
        name: [
            float(value)
            for value in np.quantile(values, [0.025, 0.5, 0.975])
        ]
        for name, values in contrasts.items()
    }


def plot_v2_results(
    path: Path,
    summaries: dict[str, dict],
    gate: dict,
) -> None:
    labels = ["no template", "self unitig", "external ref.", "coord. oracle"]
    colors = ["#9ca3af", "#0f766e", "#2563eb", "#7c3aed"]
    fig, axes = plt.subplots(
        2,
        2,
        figsize=(12, 9),
        constrained_layout=True,
    )
    axes[0, 0].bar(
        labels,
        [summaries[method]["medium_high_branch_recall"] for method in METHODS],
        color=colors,
    )
    axes[0, 0].set_ylim(0, 1)
    axes[0, 0].set_ylabel("Medium/high branch recall")
    axes[0, 0].set_title("A  Local branch recovery")

    axes[0, 1].bar(
        labels,
        [
            summaries[method]["sample_calls"]["5"]["call_rate"]
            for method in METHODS
        ],
        color=colors,
    )
    axes[0, 1].set_ylim(0, 1)
    axes[0, 1].set_ylabel("20×/5× sample detection")
    axes[0, 1].set_title("B  Difficult-condition detection")

    width = 0.36
    positions = np.arange(len(METHODS))
    axes[1, 0].bar(
        positions - width / 2,
        [
            summaries[method]["medium_high_positive_abstention"]
            for method in METHODS
        ],
        width,
        color="#d97706",
        label="positive abstention",
    )
    axes[1, 0].bar(
        positions + width / 2,
        [
            summaries[method]["single_strain_false_bubble_rate"]
            for method in METHODS
        ],
        width,
        color="#b91c1c",
        label="single-strain false bubble",
    )
    axes[1, 0].set_xticks(positions, labels)
    axes[1, 0].set_ylim(0, 1)
    axes[1, 0].set_title("C  Abstention and false evidence")
    axes[1, 0].legend(frameon=False)

    criteria = [
        name for name in gate if name != "all_v2_gate_criteria"
    ]
    axes[1, 1].barh(
        [name.replace("_", " ") for name in criteria],
        np.ones(len(criteria)),
        color=[
            "#15803d" if gate[name]["passed"] else "#b91c1c"
            for name in criteria
        ],
    )
    axes[1, 1].set_xlim(0, 1)
    axes[1, 1].set_xticks([])
    axes[1, 1].set_title("D  Frozen v2 advancement gate")
    for axis in axes.flat:
        if axis is not axes[1, 1]:
            axis.tick_params(axis="x", rotation=18)
    fig.savefig(path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def run_full_matrix(
    windows: list[Window],
    config: BubbleConfig,
    threshold: float,
    seed: int,
) -> list[dict]:
    records = []
    for total in (20, 100):
        for minor in (0, 1, 5, 10):
            if minor > total:
                continue
            for error in ERROR_RATES:
                for replicate in range(REPLICATES):
                    run_seed = (
                        seed
                        + total * 100_000
                        + minor * 1_000
                        + round(error * 100_000)
                        + replicate
                    )
                    rng = np.random.default_rng(run_seed)
                    for window in windows:
                        reads = simulate_library_window(
                            window,
                            total,
                            minor,
                            error,
                            rng,
                            f"matrix_T{total}_m{minor}_e{error:g}_r{replicate}",
                        )
                        evidence, _ = best_graph_bubble(reads, config)
                        call = (
                            evidence.abstain_reason is None
                            and evidence.score >= threshold
                        )
                        records.append(
                            {
                                "total_coverage": total,
                                "minor_coverage": minor,
                                "error_rate": error,
                                "replicate": replicate,
                                "window_id": window.window_id,
                                "stratum": window.stratum,
                                "truth_positive": is_positive_truth(
                                    window.stratum,
                                    minor,
                                ),
                                "call": bool(call),
                                "evidence": evidence_record(evidence),
                            }
                        )
    return records


def main() -> None:
    args = parse_args()
    started = time.perf_counter()
    args.outdir.mkdir(parents=True, exist_ok=True)
    root = Path.cwd()
    assemblies = {
        assembly.entry.isolate: assembly
        for assembly in (
            load_assembly(entry)
            for entry in read_manifest(args.manifest, root)
        )
    }
    excluded = select_windows(
        assemblies["HDE06"],
        assemblies["HDE04"],
        V1_SEED,
    )
    smoke_windows = select_fresh_windows(
        assemblies["HDE06"],
        assemblies["HDE04"],
        excluded,
        V2_SMOKE_SEED,
    )
    if args.quick:
        windows = smoke_windows
    else:
        development_windows = [
            window
            for window in smoke_windows
            if window.split == "development"
        ]
        fresh_heldout = select_fresh_windows(
            assemblies["HDE06"],
            assemblies["HDE04"],
            excluded + smoke_windows,
            args.seed,
            split_names=("heldout",),
        )
        windows = sorted(
            development_windows + fresh_heldout,
            key=lambda item: (
                item.split,
                item.stratum,
                item.window_id,
            ),
        )
    panel = {
        "seed": V2_SMOKE_SEED if args.quick else args.seed,
        "development_smoke_seed": V2_SMOKE_SEED,
        "excluded_v1_seed": V1_SEED,
        "windows": [
            {
                "window_id": window.window_id,
                "split": window.split,
                "stratum": window.stratum,
                "anchor_position": window.anchor_position,
                "target_position": window.target_position,
                "divergence": window.divergence,
                "truth_peak_bp": window.truth_peak_bp,
            }
            for window in windows
        ],
    }
    output = args.outdir / "unitig_bubble_v2_panel.json"
    with output.open("w") as handle:
        json.dump(panel, handle, indent=2)
        handle.write("\n")
    if args.panel_only:
        print(
            json.dumps(
                {"panel": str(output), "windows": len(windows)},
                indent=2,
            )
        )
        return

    error_rates = (ERROR_RATES[0],) if args.quick else ERROR_RATES
    replicates = 1 if args.quick else REPLICATES
    configs = (
        (CONFIGS[0], CONFIGS[4]) if args.quick else CONFIGS
    )
    observations = []
    splits = (
        ("development",)
        if args.development_only
        else ("development", "heldout")
    )
    total_libraries = (
        len(splits)
        * len(MINOR_COVERAGES)
        * len(error_rates)
        * replicates
    )
    library_index = 0
    for split_index, split in enumerate(splits):
        split_windows = [
            window for window in windows if window.split == split
        ]
        for minor in MINOR_COVERAGES:
            for error in error_rates:
                for replicate in range(replicates):
                    library_index += 1
                    library_id = (
                        f"{split}_T20_m{minor}_e{error:g}_r{replicate}"
                    )
                    print(
                        f"[{library_index:02d}/{total_libraries}] "
                        f"{library_id}",
                        flush=True,
                    )
                    run_seed = (
                        args.seed
                        + split_index * 100_000
                        + minor * 1_000
                        + round(error * 100_000)
                        + replicate
                    )
                    rng = np.random.default_rng(run_seed)
                    for window in split_windows:
                        reads = simulate_library_window(
                            window,
                            TOTAL_COVERAGE,
                            minor,
                            error,
                            rng,
                            library_id,
                        )
                        for config in configs:
                            results = evaluate_methods(
                                reads,
                                window.anchor_sequence,
                                window.target_sequence,
                                config,
                            )
                            for method, (evidence, diagnostics) in results.items():
                                observations.append(
                                    {
                                        "library_id": library_id,
                                        "split": split,
                                        "window_id": window.window_id,
                                        "stratum": window.stratum,
                                        "method": method,
                                        "config": config.name,
                                        "minor_coverage": minor,
                                        "error_rate": error,
                                        "replicate": replicate,
                                        "seed": run_seed,
                                        "truth_positive": is_positive_truth(
                                            window.stratum,
                                            minor,
                                        ),
                                        "evidence": evidence_record(evidence),
                                        "diagnostics": diagnostics,
                                    }
                                )

    rows_by_method_config = {
        (method, config.name): [
            row
            for row in observations
            if row["method"] == method
            and row["config"] == config.name
        ]
        for method in METHODS
        for config in configs
    }
    thresholds = {
        key: calibrate_threshold(rows)
        for key, rows in rows_by_method_config.items()
    }
    development = {
        method: {
            config.name: summarize_rows(
                rows_by_method_config[(method, config.name)],
                thresholds[(method, config.name)],
                "development",
            )
            for config in configs
        }
        for method in METHODS
    }
    selected_configs = {}
    selection = {}
    for method in METHODS:
        if args.quick:
            candidates_for_method = {
                config.name: development[method][config.name]
                for config in configs
            }
            eligible = [
                name
                for name, summary in candidates_for_method.items()
                if summary["single_strain_false_bubble_rate"] <= 0.05
                and summary["conserved_false_bubble_rate"] <= 0.05
            ] or list(candidates_for_method)
            chosen = max(
                eligible,
                key=lambda name: (
                    candidates_for_method[name][
                        "medium_high_branch_recall"
                    ],
                    candidates_for_method[name]["branch_auprc"],
                ),
            )
            selected_configs[method] = chosen
            selection[method] = {
                "eligible_configs": eligible,
                "selected": chosen,
                "quick": True,
            }
        else:
            chosen, details = select_method_config(development, method)
            selected_configs[method] = chosen
            selection[method] = details
    if args.development_only:
        development_payload = {
            "design": {
                "seed": args.seed,
                "total_coverage": TOTAL_COVERAGE,
                "minor_coverages": list(MINOR_COVERAGES),
                "error_rates": list(error_rates),
                "replicates": replicates,
                "libraries": total_libraries,
                "methods": list(METHODS),
                "configs": [asdict(config) for config in configs],
                "heldout_reads_simulated": False,
            },
            "panel": panel,
            "thresholds": {
                f"{method}:{config}": threshold
                for (method, config), threshold in thresholds.items()
            },
            "development_summaries": development,
            "selection_from_development_only": selection,
            "selected_configs": selected_configs,
            "observations": observations,
            "elapsed_seconds": time.perf_counter() - started,
        }
        development_path = (
            args.outdir / "unitig_bubble_v2_development.json"
        )
        with development_path.open("w") as handle:
            json.dump(development_payload, handle, indent=2)
            handle.write("\n")
        print(
            json.dumps(
                {
                    "development": str(development_path),
                    "selected_configs": selected_configs,
                    "heldout_reads_simulated": False,
                },
                indent=2,
            )
        )
        return
    heldout = {
        method: summarize_rows(
            rows_by_method_config[(method, selected_configs[method])],
            thresholds[(method, selected_configs[method])],
            "heldout",
        )
        for method in METHODS
    }
    gate = advancement_gate(
        heldout["self_unitig"],
        heldout["coordinate_oracle"],
    )
    bootstrap = paired_library_bootstrap(
        observations,
        selected_configs,
        thresholds,
        args.seed,
        iterations=500 if args.quick else 2_000,
    )
    gate_passed = bool(gate["all_v2_gate_criteria"]["passed"])
    full_matrix = []
    full_matrix_stage = {
        "executed": False,
        "reason": (
            "quick implementation check never advances the full matrix"
            if args.quick
            else "v2 gate failed; full matrix not entered"
        ),
    }
    if gate_passed and not args.quick:
        self_config = next(
            config
            for config in CONFIGS
            if config.name == selected_configs["self_unitig"]
        )
        full_matrix = run_full_matrix(
            windows,
            self_config,
            thresholds[("self_unitig", self_config.name)],
            args.seed + 900_000,
        )
        full_matrix_stage = {
            "executed": True,
            "reason": "every frozen v2 gate passed",
            "observations": len(full_matrix),
        }

    selected_heldout = heldout
    payload = {
        "design": {
            "seed": args.seed,
            "v1_exclusion_seed": V1_SEED,
            "total_coverage": TOTAL_COVERAGE,
            "minor_coverages": list(MINOR_COVERAGES),
            "error_rates": list(error_rates),
            "replicates": replicates,
            "libraries": total_libraries,
            "windows_per_split": {
                key: value
                for key, value in WINDOWS_PER_STRATUM_PER_SPLIT.items()
            },
            "methods": list(METHODS),
            "configs": [asdict(config) for config in configs],
            "independent_unit": "simulated library; windows are nested",
            "leakage_control": (
                "all v1 10 kb regions excluded in both genomes; config and "
                "threshold selection use development only"
            ),
        },
        "panel": panel,
        "selection_from_development_only": selection,
        "selected_configs": selected_configs,
        "thresholds": {
            f"{method}:{config}": threshold
            for (method, config), threshold in thresholds.items()
        },
        "development_summaries": development,
        "heldout_summaries": selected_heldout,
        "diagnostic_gaps": diagnostic_gaps(selected_heldout),
        "heldout_v2_gate": gate,
        "paired_library_bootstrap_95_ci": bootstrap,
        "full_matrix_stage": full_matrix_stage,
        "full_matrix_observations": full_matrix,
        "observations": observations,
        "elapsed_seconds": time.perf_counter() - started,
    }
    with (
        args.outdir / "unitig_bubble_v2_validation.json"
    ).open("w") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    plot_v2_results(
        args.outdir / "unitig_bubble_v2_metrics.png",
        selected_heldout,
        gate,
    )
    print(
        json.dumps(
            {
                "panel": str(output),
                "windows": len(windows),
                "selected_configs": selected_configs,
                "heldout": selected_heldout,
                "diagnostic_gaps": payload["diagnostic_gaps"],
                "gate": gate,
                "full_matrix_stage": full_matrix_stage,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
