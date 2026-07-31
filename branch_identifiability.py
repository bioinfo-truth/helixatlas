"""Branch-level evidence and frozen v4 identifiability modules.

This module contains no simulator-truth logic.  It operates on read strings,
mate linkage, local de Bruijn graphs, and an allowed copy-number model.
"""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from itertools import combinations, product
from pathlib import Path

import numpy as np

from pilot import ReadRecord, reverse_complement
from unitig_bubble_validation import (
    BubbleConfig,
    BubbleEvidence,
    build_debruijn_graph,
    iter_kmers,
    path_edges,
    path_read_support,
    path_sequence,
    supporting_fragments,
    trace_linear_path,
)
from vectorizers import oriented_kmer_codes


@dataclass(frozen=True)
class IdentifiabilityConfig:
    copy_compatibility: bool
    two_flank_linkage: bool
    error_consistency: bool
    coabundance: bool

    @property
    def name(self) -> str:
        enabled = "".join(
            letter
            for letter, value in (
                ("U", self.copy_compatibility),
                ("F", self.two_flank_linkage),
                ("E", self.error_consistency),
                ("C", self.coabundance),
            )
            if value
        )
        return enabled or "baseline"

    @property
    def enabled_modules(self) -> int:
        return sum(
            (
                self.copy_compatibility,
                self.two_flank_linkage,
                self.error_consistency,
                self.coabundance,
            )
        )


FACTORIAL_CONFIGS = tuple(
    IdentifiabilityConfig(*values)
    for values in product((False, True), repeat=4)
)


@dataclass(frozen=True)
class MarkerSupportModel:
    """Compact sorted canonical-k-mer support lookup."""

    source: str
    kmer: int
    codes: np.ndarray
    supports: np.ndarray
    single_copy_mode: int

    def support(self, word: str | None) -> int:
        if word is None or len(word) != self.kmer:
            return 0
        forward, reverse = oriented_kmer_codes(word, self.kmer)[0]
        code = np.uint64(min(forward, reverse))
        position = int(np.searchsorted(self.codes, code))
        if position >= len(self.codes) or self.codes[position] != code:
            return 0
        return int(self.supports[position])

    def save(self, path: Path) -> None:
        np.savez_compressed(
            path,
            source=np.asarray(self.source),
            kmer=np.asarray(self.kmer),
            codes=self.codes,
            supports=self.supports,
            single_copy_mode=np.asarray(self.single_copy_mode),
        )

    @classmethod
    def load(cls, path: Path) -> "MarkerSupportModel":
        with np.load(path, allow_pickle=False) as payload:
            return cls(
                source=str(payload["source"]),
                kmer=int(payload["kmer"]),
                codes=payload["codes"].astype(np.uint64, copy=False),
                supports=payload["supports"].astype(np.uint32, copy=False),
                single_copy_mode=int(payload["single_copy_mode"]),
            )


def _support_mode(supports: np.ndarray) -> int:
    eligible = supports[supports >= 2]
    if len(eligible) == 0:
        return 1
    frequencies = np.bincount(eligible.astype(int))
    return int(np.flatnonzero(frequencies == frequencies.max())[0])


def marker_model_from_sequences(
    sequences: list[str] | tuple[str, ...],
    *,
    kmer: int,
    source: str,
) -> MarkerSupportModel:
    arrays = [
        np.fromiter(
            (
                min(forward, reverse)
                for forward, reverse in oriented_kmer_codes(sequence, kmer)
            ),
            dtype=np.uint64,
        )
        for sequence in sequences
        if len(sequence) >= kmer
    ]
    values = np.concatenate(arrays) if arrays else np.asarray([], dtype=np.uint64)
    codes, supports = np.unique(values, return_counts=True)
    return MarkerSupportModel(
        source=source,
        kmer=kmer,
        codes=codes.astype(np.uint64, copy=False),
        supports=supports.astype(np.uint32, copy=False),
        single_copy_mode=1,
    )


def marker_model_from_fragment_pairs(
    pairs,
    *,
    kmer: int,
    source: str,
) -> MarkerSupportModel:
    """Count distinct training fragments containing each canonical k-mer."""
    per_fragment = []
    for reads, _ in pairs:
        values = np.fromiter(
            (
                min(forward, reverse)
                for read in reads
                for forward, reverse in oriented_kmer_codes(read.sequence, kmer)
            ),
            dtype=np.uint64,
        )
        if len(values):
            per_fragment.append(np.unique(values))
    all_values = (
        np.concatenate(per_fragment)
        if per_fragment
        else np.asarray([], dtype=np.uint64)
    )
    codes, supports = np.unique(all_values, return_counts=True)
    supports = supports.astype(np.uint32, copy=False)
    return MarkerSupportModel(
        source=source,
        kmer=kmer,
        codes=codes.astype(np.uint64, copy=False),
        supports=supports,
        single_copy_mode=_support_mode(supports),
    )


def _edge_word(edge: tuple[str, str]) -> str:
    return edge[0] + edge[1][-1]


def _canonical_word(word: str) -> str:
    return min(word, reverse_complement(word))


def _external_flank(
    graph,
    node: str,
    *,
    incoming: bool,
) -> str | None:
    edges = list(graph.in_edges(node) if incoming else graph.out_edges(node))
    if not edges:
        return None
    edge = max(
        edges,
        key=lambda item: (
            int(graph.edges[item]["count"]),
            _canonical_word(_edge_word(item)),
        ),
    )
    return _canonical_word(_edge_word(edge))


def _marker_observations(
    reads: list[ReadRecord],
    markers: set[str],
) -> dict:
    if not markers:
        return {
            "fragments": set(),
            "mates": Counter(),
            "orientations": Counter(),
            "maximum_marker_fraction": 1.0,
            "per_marker_fragments": {},
        }
    fragments_by_marker: dict[str, set[str]] = defaultdict(set)
    fragments: set[str] = set()
    mates: Counter[int] = Counter()
    orientations: Counter[str] = Counter()
    for read in reads:
        fragment = read.name.rsplit("/", 1)[0]
        read_hit = False
        read_orientations: set[str] = set()
        for _, word in iter_kmers(read.sequence, len(next(iter(markers)))):
            canonical = _canonical_word(word)
            if canonical not in markers:
                continue
            fragments_by_marker[canonical].add(fragment)
            read_hit = True
            read_orientations.add(
                "canonical" if word == canonical else "reverse"
            )
        if read_hit:
            fragments.add(fragment)
            mates[read.mate] += 1
            orientations.update(read_orientations)
    maximum_marker_fraction = (
        max(len(group) for group in fragments_by_marker.values())
        / max(1, len(fragments))
        if fragments_by_marker
        else 1.0
    )
    return {
        "fragments": fragments,
        "mates": mates,
        "orientations": orientations,
        "maximum_marker_fraction": float(maximum_marker_fraction),
        "per_marker_fragments": {
            marker: len(group)
            for marker, group in sorted(fragments_by_marker.items())
        },
    }


def discover_branch_candidates(
    reads: list[ReadRecord],
    config: BubbleConfig,
    score_threshold: float,
) -> tuple[list[dict], dict]:
    """Return all frozen local calls plus branch-aware diagnostic evidence."""
    build = build_debruijn_graph(reads, config, None)
    graph = build.graph
    best_candidate: tuple[tuple, dict] | None = None
    base_candidate_count = 0
    seen: set[tuple[str, str, str]] = set()
    structural_candidate_count = 0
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
                dominant, alternate = (
                    (left_path, right_path)
                    if left_support[0] >= right_support[0]
                    else (right_path, left_path)
                )
                dominant_support = path_read_support(graph, dominant)
                alternate_support = path_read_support(graph, alternate)
                alternate_sequence = path_sequence(alternate)
                canonical_path = _canonical_word(alternate_sequence)
                key = (branch, rejoin, canonical_path)
                if key in seen:
                    continue
                seen.add(key)
                structural_candidate_count += 1

                members = supporting_fragments(graph, alternate, dominant)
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
                left_rejoin = any(
                    int(graph.edges[edge]["count"]) >= config.min_count
                    for edge in graph.in_edges(branch)
                )
                right_rejoin = any(
                    int(graph.edges[edge]["count"]) >= config.min_count
                    for edge in graph.out_edges(rejoin)
                )
                denominator = dominant_support[0] + alternate_support[0]
                edge_fraction = (
                    alternate_support[0] / denominator
                    if denominator > 0
                    else 0.0
                )
                edge_fraction = min(edge_fraction, 1.0 - edge_fraction)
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
                    len(alternate_sequence),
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
                    alternate_fraction=float(edge_fraction),
                    support_cv=support_cv,
                    path_length=path_length,
                    candidate_count=0,
                    mapped_read_fraction=1.0,
                    abstain_reason=None,
                )
                if evidence.independent_fragments < config.min_fragments:
                    evidence.abstain_reason = "insufficient_independent_fragments"
                elif evidence.continuity < 0.80:
                    evidence.abstain_reason = "insufficient_path_continuity"
                elif not (evidence.left_rejoin and evidence.right_rejoin):
                    evidence.abstain_reason = "missing_flank_rejoin"
                base_called = (
                    evidence.abstain_reason is None
                    and evidence.score >= score_threshold
                )
                # U/F/E are defined only for candidates that pass the frozen
                # v3 local-discovery boundary.  Raw structural-bubble counts
                # remain in the chunk diagnostics, but rejected structures do
                # not trigger repeated read-marker scans.
                if not base_called:
                    continue
                base_candidate_count += 1
                ranking = (
                    evidence.score,
                    evidence.independent_fragments,
                    evidence.path_length,
                )
                if (
                    best_candidate is not None
                    and ranking <= best_candidate[0]
                ):
                    continue

                alternate_edges = {
                    _canonical_word(_edge_word(edge))
                    for edge in path_edges(alternate)
                }
                dominant_edges = {
                    _canonical_word(_edge_word(edge))
                    for edge in path_edges(dominant)
                }
                alternate_specific = alternate_edges - dominant_edges
                dominant_specific = dominant_edges - alternate_edges
                record = {
                    "base_called": True,
                    "evidence": asdict(evidence),
                    "branch_node": branch,
                    "rejoin_node": rejoin,
                    "dominant_path": path_sequence(dominant),
                    "alternate_path": alternate_sequence,
                    "_alternate_specific_markers": alternate_specific,
                    "_dominant_specific_markers": dominant_specific,
                    "left_flank_marker": _external_flank(
                        graph, branch, incoming=True
                    ),
                    "right_flank_marker": _external_flank(
                        graph, rejoin, incoming=False
                    ),
                }
                best_candidate = (ranking, record)
    output = []
    if best_candidate is not None:
        # The frozen v3 caller emits its highest-ranked local bubble per
        # chunk.  Preserve that exact candidate boundary and annotate it once.
        _, record = best_candidate
        alternate_specific = record.pop("_alternate_specific_markers")
        dominant_specific = record.pop("_dominant_specific_markers")
        alternate_observed = _marker_observations(reads, alternate_specific)
        dominant_observed = _marker_observations(reads, dominant_specific)
        alternate_fragments = alternate_observed["fragments"]
        dominant_fragments = dominant_observed["fragments"]
        fragment_denominator = len(alternate_fragments | dominant_fragments)
        fragment_fraction = (
            min(
                len(alternate_fragments) / fragment_denominator,
                len(dominant_fragments) / fragment_denominator,
            )
            if fragment_denominator
            else 0.0
        )
        record.update(
            {
                "alternate_specific_markers": sorted(alternate_specific),
                "dominant_specific_markers": sorted(dominant_specific),
                "alternate_marker_count": len(alternate_specific),
                "dominant_marker_count": len(dominant_specific),
                "alternate_fragments": len(alternate_fragments),
                "dominant_fragments": len(dominant_fragments),
                "fragment_ratio_abundance": float(fragment_fraction),
                "alternate_mate_counts": {
                    str(key): int(value)
                    for key, value in sorted(alternate_observed["mates"].items())
                },
                "alternate_orientation_counts": dict(
                    alternate_observed["orientations"]
                ),
                "maximum_marker_fraction": alternate_observed[
                    "maximum_marker_fraction"
                ],
                "per_marker_fragments": alternate_observed[
                    "per_marker_fragments"
                ],
            }
        )
        record["evidence"]["candidate_count"] = structural_candidate_count
        output.append(record)
    return output, {
        "nodes": graph.number_of_nodes(),
        "raw_edges": build.raw_edges,
        "retained_edges": build.retained_edges,
        "candidate_bubbles": structural_candidate_count,
        "base_called_bubbles": base_candidate_count,
    }


def annotate_copy_compatibility(
    candidate: dict,
    model: MarkerSupportModel,
) -> dict:
    left = model.support(candidate.get("left_flank_marker"))
    right = model.support(candidate.get("right_flank_marker"))
    if model.source == "external_pangenome":
        compatible = left == 1 and right == 1
        threshold = 1.0
    else:
        threshold = 1.8 * model.single_copy_mode
        compatible = 0 < left <= threshold and 0 < right <= threshold
    candidate["copy_number"] = {
        "source": model.source,
        "left_support": left,
        "right_support": right,
        "single_copy_mode": model.single_copy_mode,
        "threshold": threshold,
        "compatible": compatible,
    }
    return candidate


def candidate_passes(
    candidate: dict,
    config: IdentifiabilityConfig,
) -> tuple[bool, list[str]]:
    reasons = []
    if not candidate.get("base_called", False):
        reasons.append("base_local_call")
    if config.copy_compatibility and not candidate["copy_number"]["compatible"]:
        reasons.append("copy_compatibility")
    if config.two_flank_linkage:
        mates = candidate["alternate_mate_counts"]
        flank_pass = (
            candidate["left_flank_marker"] is not None
            and candidate["right_flank_marker"] is not None
            and candidate["alternate_marker_count"] >= 2
            and candidate["alternate_fragments"] >= 4
            and int(mates.get("1", 0)) > 0
            and int(mates.get("2", 0)) > 0
        )
        if not flank_pass:
            reasons.append("two_flank_linkage")
    if config.error_consistency:
        orientations = candidate["alternate_orientation_counts"]
        error_pass = (
            int(orientations.get("canonical", 0)) > 0
            and int(orientations.get("reverse", 0)) > 0
            and candidate["maximum_marker_fraction"] <= 0.80
            and candidate["fragment_ratio_abundance"] >= 0.02
        )
        if not error_pass:
            reasons.append("error_consistency")
    return not reasons, reasons


def deduplicate_candidates(
    candidates: list[dict],
    config: IdentifiabilityConfig,
) -> list[dict]:
    ordered = sorted(
        (row for row in candidates if row.get("base_called", False)),
        key=lambda row: (
            row["chunk_group"],
            row["chunk_order"],
            row["chunk_id"],
        ),
    )
    clusters: list[list[dict]] = []
    for row in ordered:
        if (
            not clusters
            or row["chunk_group"] != clusters[-1][-1]["chunk_group"]
            or row["chunk_order"] - clusters[-1][-1]["chunk_order"] > 2
        ):
            clusters.append([row])
        else:
            clusters[-1].append(row)
    representatives = []
    for cluster in clusters:
        eligible = [
            row for row in cluster if candidate_passes(row, config)[0]
        ]
        if not eligible:
            continue
        representatives.append(
            max(
                eligible,
                key=lambda row: (
                    row["evidence"]["score"],
                    row["alternate_fragments"],
                    row["evidence"]["path_length"],
                ),
            )
        )
    return representatives


def fit_shared_abundance(candidates: list[dict]) -> dict:
    eligible = [
        row
        for row in candidates
        if 0.02 <= row["fragment_ratio_abundance"] <= 0.35
    ]
    if len(eligible) < 3:
        return {
            "sample_call": False,
            "sample_abstain": True,
            "shared_fraction": None,
            "abundance_cv": None,
            "supporting_loci": 0,
        }
    best = None
    for seed_row in eligible:
        seed = seed_row["fragment_ratio_abundance"]
        tolerance = max(0.02, 0.35 * seed)
        group = [
            row
            for row in eligible
            if abs(row["fragment_ratio_abundance"] - seed) <= tolerance
        ]
        values = np.asarray(
            [row["fragment_ratio_abundance"] for row in group],
            dtype=float,
        )
        median = float(np.median(values))
        mad = float(np.median(np.abs(values - median)))
        ranking = (len(group), -mad, -median)
        if best is None or ranking > best[0]:
            best = (ranking, group, median)
    assert best is not None
    group = best[1]
    values = np.asarray(
        [row["fragment_ratio_abundance"] for row in group],
        dtype=float,
    )
    shared = float(np.median(values))
    cv = float(np.std(values) / max(np.mean(values), 1e-9))
    called = len(group) >= 3 and cv <= 0.35
    return {
        "sample_call": called,
        "sample_abstain": False,
        "shared_fraction": shared,
        "abundance_cv": cv,
        "supporting_loci": len(group),
    }


def evaluate_configuration(
    candidates: list[dict],
    config: IdentifiabilityConfig,
    callable_mb: float,
) -> dict:
    representatives = deduplicate_candidates(candidates, config)
    eligible = [
        row for row in candidates if candidate_passes(row, config)[0]
    ]
    if config.coabundance:
        abundance = fit_shared_abundance(representatives)
    else:
        abundance = {
            "sample_call": len(representatives) >= 3,
            "sample_abstain": len(representatives) < 3,
            "shared_fraction": (
                float(
                    np.median(
                        [
                            row["fragment_ratio_abundance"]
                            for row in representatives
                        ]
                    )
                )
                if representatives
                else None
            ),
            "abundance_cv": None,
            "supporting_loci": len(representatives),
        }
    rejection_counts = Counter()
    for candidate in candidates:
        _, reasons = candidate_passes(candidate, config)
        rejection_counts.update(reasons)
    truth_ids = sorted(
        {
            truth_id
            for row in eligible
            for truth_id in row.get("matched_truth", [])
        }
    )
    return {
        "configuration": config.name,
        "enabled_modules": config.enabled_modules,
        "eligible_candidates": len(eligible),
        "deduplicated_loci": len(representatives),
        "branch_signatures_per_callable_mb": (
            len(representatives) / max(callable_mb, 1e-9)
        ),
        "matched_truth": truth_ids,
        "rejection_counts": dict(rejection_counts),
        **abundance,
    }


def configuration_by_name(name: str) -> IdentifiabilityConfig:
    for config in FACTORIAL_CONFIGS:
        if config.name == name:
            return config
    raise KeyError(f"Unknown identifiability configuration: {name}")
