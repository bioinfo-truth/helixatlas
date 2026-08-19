"""Pair-independent local evidence and paired contraction on the k-mer sphere."""

from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass
from itertools import pairwise

from pilot import reverse_complement

from .solver import PairObservation
from .sphere_automaton import (
    OrderedSphereWalkConstraint,
    PairedSphereLinkConstraint,
    PairedSphereLinkPlugin,
    SphereConstraintMergeResult,
    SpherePathEquivalence,
    merge_sphere_constraint_opinions,
    publish_sphere_constraint_opinions,
    sequence_to_kmer_walk,
)

Edge = tuple[str, str]


@dataclass(frozen=True)
class SphereEvidenceConfig:
    kmer: int = 20
    path_start: int = 120
    path_end: int = 480
    minimum_edge_read_support: int = 2
    minimum_segment_nodes: int = 8
    maximum_insert_z: float = 5.0
    maximum_filter_states: int = 200_000

    def __post_init__(self) -> None:
        if self.kmer < 1:
            raise ValueError("k-mer length must be positive")
        if not 0 <= self.path_start < self.path_end:
            raise ValueError("path interval must be increasing")
        if self.path_end - self.path_start < self.kmer:
            raise ValueError("path interval must contain at least one k-mer")
        if self.minimum_edge_read_support < 2:
            raise ValueError("specific edges must be replicated across reads")
        if self.minimum_segment_nodes < 2:
            raise ValueError("paired segments must contain at least one edge")
        if self.maximum_insert_z <= 0:
            raise ValueError("maximum insert z must be positive")
        if self.maximum_filter_states < 1:
            raise ValueError("maximum filter states must be positive")


@dataclass(frozen=True)
class PairIndependentSphereEvidence:
    base_language: SpherePathEquivalence
    language: SpherePathEquivalence
    replicated_specific_edges: tuple[Edge, ...]
    edge_read_support: tuple[tuple[str, str, int], ...]
    audit: dict

    @property
    def support_by_edge(self) -> dict[Edge, int]:
        return {(left, right): count for left, right, count in self.edge_read_support}


@dataclass(frozen=True)
class PairedSphereContraction:
    language: SpherePathEquivalence
    constraints: tuple[PairedSphereLinkConstraint, ...]
    merge: SphereConstraintMergeResult
    audit: dict


def _oriented_read_multiset(pairs: list[PairObservation]) -> tuple[str, ...]:
    """Hide fragment identity while retaining declared inward library orientation."""
    return tuple(
        sequence
        for pair in pairs
        for sequence in (pair.r1, reverse_complement(pair.r2))
    )


def build_pair_independent_e0(
    pairs: list[PairObservation],
    major_context: str,
    config: SphereEvidenceConfig | None = None,
) -> PairIndependentSphereEvidence:
    """Build local ``E0`` before inspecting which R1 and R2 belong together."""
    config = config or SphereEvidenceConfig()
    if config.path_end > len(major_context):
        raise ValueError("path interval lies outside the major context")
    reads = _oriented_read_multiset(pairs)
    entrance = major_context[config.path_start : config.path_start + config.kmer]
    exit_node = major_context[config.path_end - config.kmer : config.path_end]
    try:
        base = SpherePathEquivalence.from_ungrouped_reads(
            reads,
            config.kmer,
            entrance_kmers=(entrance,),
            exit_kmers=(exit_node,),
        )
        anchor_status = "observed"
    except ValueError as error:
        if "must be observed" not in str(error):
            raise
        base = SpherePathEquivalence.empty(config.kmer)
        anchor_status = "unobserved"

    labels = base.node_labels
    support = tuple(
        sorted(
            (labels[left], labels[right], count)
            for left, right, count in base.edge_support
        )
    )
    support_by_edge = {(left, right): count for left, right, count in support}
    major_walk = sequence_to_kmer_walk(
        major_context[config.path_start : config.path_end], config.kmer
    )
    major_edges = set(pairwise(major_walk))
    specific = tuple(
        sorted(
            edge
            for edge, count in support_by_edge.items()
            if count >= config.minimum_edge_read_support and edge not in major_edges
        )
    )
    local_constraints = tuple(
        OrderedSphereWalkConstraint(
            constraint_id=(
                "replicated-specific-edge:"
                + hashlib.sha256(f"{left}>{right}".encode("ascii")).hexdigest()[:16]
            ),
            walk=(left, right),
        )
        for left, right in specific
    )
    language = base.with_ordered_constraints(local_constraints)
    compatibility = language.compatibility_audit(config.maximum_filter_states)
    return PairIndependentSphereEvidence(
        base_language=base,
        language=language,
        replicated_specific_edges=specific,
        edge_read_support=support,
        audit={
            "status": (
                "local_alternate_class"
                if specific and compatibility["compatible"] is True
                else "local_class_resource_unresolved"
                if compatibility["compatible"] is None
                else "replicated_edges_incompatible"
                if specific
                else "no_replicated_specific_edge"
            ),
            "anchor_status": anchor_status,
            "read_count": len(reads),
            "base_membership_sha256": base.membership_sha256,
            "e0_membership_sha256": language.membership_sha256,
            "e0_state_sha256": language.state_sha256,
            "base_graph_states": base.state_count,
            "base_graph_edges": base.edge_count,
            "replicated_specific_edge_count": len(specific),
            "local_constraint_count": len(local_constraints),
            "compatibility": compatibility,
            "paths_materialized": False,
            "pair_identity_used": False,
            "reference_candidate_count": 0,
            "rank_pruning_used": False,
        },
    )


def _supported_segments(
    sequence: str,
    support: dict[Edge, int],
    config: SphereEvidenceConfig,
) -> tuple[tuple[int, int, tuple[str, ...]], ...]:
    walk = sequence_to_kmer_walk(sequence, config.kmer)
    segments = []
    start = None
    for edge_index, edge in enumerate(pairwise(walk)):
        if support.get(edge, 0) >= config.minimum_edge_read_support:
            if start is None:
                start = edge_index
        elif start is not None:
            if edge_index - start + 1 >= config.minimum_segment_nodes:
                segments.append((start, edge_index, walk[start : edge_index + 1]))
            start = None
    if start is not None and len(walk) - start >= config.minimum_segment_nodes:
        segments.append((start, len(walk) - 1, walk[start:]))
    return tuple(segments)


def discover_paired_link_constraints(
    evidence: PairIndependentSphereEvidence,
    pairs: list[PairObservation],
    expected_insert_mean: float,
    insert_sd: float,
    config: SphereEvidenceConfig | None = None,
) -> tuple[tuple[PairedSphereLinkConstraint, ...], dict]:
    """Thread event-bearing fragments through ``E0`` without creating a path."""
    config = config or SphereEvidenceConfig()
    if expected_insert_mean <= 0 or insert_sd <= 0:
        raise ValueError("insert mean and standard deviation must be positive")
    support = evidence.support_by_edge
    specific = set(evidence.replicated_specific_edges)
    constraints = []
    rows = []
    for pair in pairs:
        left_sequence = pair.r1
        right_sequence = reverse_complement(pair.r2)
        left = _supported_segments(left_sequence, support, config)
        right = _supported_segments(right_sequence, support, config)
        if not left or not right:
            continue
        event_left = tuple(row for row in left if set(pairwise(row[2])) & specific)
        event_right = tuple(row for row in right if set(pairwise(row[2])) & specific)
        if not event_left and not event_right:
            continue
        left_selected = max(
            event_left or left,
            key=lambda row: (len(row[2]), -row[0], row[2]),
        )
        right_selected = max(
            event_right or right,
            key=lambda row: (len(row[2]), -row[0], row[2]),
        )
        left_nodes = len(left_sequence) - config.kmer + 1
        omitted_after_left = left_nodes - 1 - left_selected[1]
        omitted_before_right = right_selected[0]
        adjustment = omitted_after_left + omitted_before_right
        expected_gap = (
            expected_insert_mean
            - len(left_sequence)
            - len(right_sequence)
            + config.kmer
            - 1
            + adjustment
        )
        minimum_gap = max(
            0, math.floor(expected_gap - config.maximum_insert_z * insert_sd)
        )
        maximum_gap = max(
            minimum_gap,
            math.ceil(expected_gap + config.maximum_insert_z * insert_sd),
        )
        digest = hashlib.sha256(pair.pair_id.encode("utf-8")).hexdigest()[:16]
        constraint = PairedSphereLinkConstraint(
            constraint_id=f"paired-link:{digest}",
            left_walk=left_selected[2],
            right_walk=right_selected[2],
            minimum_gap_nodes=minimum_gap,
            maximum_gap_nodes=maximum_gap,
            source_ids=(pair.pair_id,),
        )
        constraints.append(constraint)
        rows.append(
            {
                "constraint_id": constraint.constraint_id,
                "pair_id_sha256": hashlib.sha256(
                    pair.pair_id.encode("utf-8")
                ).hexdigest(),
                "left_segment_nodes": len(left_selected[2]),
                "right_segment_nodes": len(right_selected[2]),
                "minimum_gap_nodes": minimum_gap,
                "maximum_gap_nodes": maximum_gap,
                "event_on_left": bool(event_left),
                "event_on_right": bool(event_right),
            }
        )
    constraints = tuple(sorted(constraints))
    return constraints, {
        "status": "paired_links_emitted" if constraints else "no_event_bearing_pair",
        "pair_count": len(pairs),
        "paired_constraint_count": len(constraints),
        "rows": sorted(rows, key=lambda row: row["constraint_id"]),
        "paths_materialized": False,
        "reference_candidate_count": 0,
        "rank_pruning_used": False,
    }


def contract_e0_with_paired_links(
    evidence: PairIndependentSphereEvidence,
    pairs: list[PairObservation],
    expected_insert_mean: float,
    insert_sd: float,
    config: SphereEvidenceConfig | None = None,
) -> PairedSphereContraction:
    """Publish one paired opinion and intersect it with the immutable ``E0``."""
    config = config or SphereEvidenceConfig()
    constraints, discovery = discover_paired_link_constraints(
        evidence, pairs, expected_insert_mean, insert_sd, config
    )
    plugin = PairedSphereLinkPlugin(
        "paired-link",
        constraints,
        maximum_compatibility_states=config.maximum_filter_states,
    )
    opinions = publish_sphere_constraint_opinions(evidence.language, (plugin,))
    merged, merge = merge_sphere_constraint_opinions(
        evidence.language,
        opinions,
        maximum_compatibility_states=config.maximum_filter_states,
    )
    compatibility = merged.compatibility_audit(config.maximum_filter_states)
    return PairedSphereContraction(
        language=merged,
        constraints=constraints,
        merge=merge,
        audit={
            **discovery,
            "input_e0_membership_sha256": evidence.language.membership_sha256,
            "output_membership_sha256": merged.membership_sha256,
            "opinion_status": opinions[0].status,
            "output_is_input_subset": merge.output_is_input_subset,
            "graph_states_before": merge.graph_state_count_before,
            "graph_states_after": merge.graph_state_count_after,
            "compatibility": compatibility,
        },
    )
