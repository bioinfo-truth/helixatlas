"""Pair-independent local evidence and paired contraction on the k-mer sphere."""

from __future__ import annotations

import hashlib
import math
from collections import defaultdict
from dataclasses import dataclass
from itertools import pairwise

from pilot import reverse_complement

from .solver import PairObservation
from .sphere_automaton import (
    OrderedSphereWalkConstraint,
    PairedSphereLinkConstraint,
    SpherePathAlternative,
    SpherePathEquivalence,
    SpherePathUnionEquivalence,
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
    maximum_local_factor_subsets: int = 4_096
    maximum_local_alternatives: int = 128
    minimum_pair_constraints_per_alternative: int = 2
    maximum_pair_witnesses: int = 256
    maximum_paired_alternatives: int = 512
    maximum_pair_null_fraction: float = 0.20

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
        if (
            min(
                self.maximum_local_factor_subsets,
                self.maximum_local_alternatives,
                self.minimum_pair_constraints_per_alternative,
                self.maximum_pair_witnesses,
                self.maximum_paired_alternatives,
            )
            < 1
        ):
            raise ValueError("union construction bounds must be positive")
        if not 0 <= self.maximum_pair_null_fraction < 1:
            raise ValueError("paired null fraction must lie in [0, 1)")


@dataclass(frozen=True, order=True)
class SphereEvidenceFactor:
    factor_id: str
    edges: tuple[Edge, ...]
    constraint_ids: tuple[str, ...]


@dataclass(frozen=True)
class PairIndependentSphereEvidence:
    base_language: SpherePathEquivalence
    language: SpherePathUnionEquivalence
    replicated_specific_edges: tuple[Edge, ...]
    factors: tuple[SphereEvidenceFactor, ...]
    edge_read_support: tuple[tuple[str, str, int], ...]
    audit: dict

    @property
    def support_by_edge(self) -> dict[Edge, int]:
        return {(left, right): count for left, right, count in self.edge_read_support}


@dataclass(frozen=True)
class PairedSphereContraction:
    language: SpherePathUnionEquivalence
    constraints: tuple[PairedSphereLinkConstraint, ...]
    merge: SphereUnionMergeResult
    audit: dict


@dataclass(frozen=True)
class SphereUnionMergeResult:
    input_membership_sha256: str
    output_membership_sha256: str
    output_is_input_subset: bool
    graph_state_count_before: int
    graph_state_count_after: int
    input_alternative_count: int
    output_alternative_count: int
    paths_materialized: bool
    compatibility: str


def _oriented_read_multiset(pairs: list[PairObservation]) -> tuple[str, ...]:
    """Hide fragment identity while retaining declared inward library orientation."""
    return tuple(
        sequence
        for pair in pairs
        for sequence in (pair.r1, reverse_complement(pair.r2))
    )


def _specific_edge_factors(
    specific: tuple[Edge, ...],
) -> tuple[SphereEvidenceFactor, ...]:
    """Group replicated edges into weakly connected sphere event factors."""
    incident: dict[str, set[Edge]] = defaultdict(set)
    for edge in specific:
        incident[edge[0]].add(edge)
        incident[edge[1]].add(edge)
    unseen = set(specific)
    components = []
    while unseen:
        root = min(unseen)
        unseen.remove(root)
        component = {root}
        stack = [root]
        while stack:
            edge = stack.pop()
            for node in edge:
                for following in incident[node]:
                    if following in unseen:
                        unseen.remove(following)
                        component.add(following)
                        stack.append(following)
        edges = tuple(sorted(component))
        digest = hashlib.sha256(repr(edges).encode("ascii")).hexdigest()[:16]
        constraints = tuple(
            "replicated-specific-edge:"
            + hashlib.sha256(f"{left}>{right}".encode("ascii")).hexdigest()[:16]
            for left, right in edges
        )
        components.append(
            SphereEvidenceFactor(f"local-factor:{digest}", edges, constraints)
        )
    return tuple(sorted(components))


def _build_local_union(
    base: SpherePathEquivalence,
    factors: tuple[SphereEvidenceFactor, ...],
    config: SphereEvidenceConfig,
) -> tuple[SpherePathUnionEquivalence, dict]:
    candidate_count = len(factors)
    if candidate_count > config.maximum_local_factor_subsets:
        return SpherePathUnionEquivalence(base, ()), {
            "status": "resource_unresolved",
            "reason": "local_factor_bound_exceeded",
            "candidate_factors": candidate_count,
            "tested_factors": 0,
        }
    constraints = {
        factor.factor_id: tuple(
            OrderedSphereWalkConstraint(identifier, edge)
            for identifier, edge in zip(
                factor.constraint_ids, factor.edges, strict=True
            )
        )
        for factor in factors
    }
    retained = []
    tested = 0
    resource_unresolved = False
    for factor in factors:
        language = base.with_ordered_constraints(constraints[factor.factor_id])
        audit = language.compatibility_audit(config.maximum_filter_states)
        tested += 1
        if audit["compatible"] is None:
            resource_unresolved = True
        if audit["compatible"] is not True:
            continue
        digest = hashlib.sha256(factor.factor_id.encode("ascii")).hexdigest()[:16]
        retained.append(
            SpherePathAlternative(
                f"local-union:{digest}",
                language,
                (factor.factor_id,),
            )
        )
        if len(retained) > config.maximum_local_alternatives:
            return SpherePathUnionEquivalence(base, ()), {
                "status": "resource_unresolved",
                "reason": "local_alternative_bound_exceeded",
                "candidate_factors": candidate_count,
                "tested_factors": tested,
            }
    alternatives = tuple(sorted(retained))
    return SpherePathUnionEquivalence(base, alternatives), {
        "status": (
            "resource_unresolved"
            if resource_unresolved
            else "local_factor_union"
            if alternatives
            else "no_compatible_local_factor"
        ),
        "reason": None,
        "candidate_factors": candidate_count,
        "tested_factors": tested,
        "factor_count": len(factors),
        "alternative_count": len(alternatives),
        "factors_per_alternative": 1,
        "evidence_weights_combined_across_alternatives": False,
    }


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
    factors = _specific_edge_factors(specific)
    language, union_audit = _build_local_union(base, factors, config)
    compatibility = language.compatibility_audit(config.maximum_filter_states)
    return PairIndependentSphereEvidence(
        base_language=base,
        language=language,
        replicated_specific_edges=specific,
        factors=factors,
        edge_read_support=support,
        audit={
            "status": (
                "local_alternate_union"
                if specific and compatibility["compatible"] is True
                else "local_class_resource_unresolved"
                if compatibility["compatible"] is None
                or union_audit["status"] == "resource_unresolved"
                else "replicated_factors_incompatible"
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
            "local_factor_count": len(factors),
            "local_alternative_count": len(language.alternatives),
            "union": union_audit,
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
    factor_edges = {row.factor_id: set(row.edges) for row in evidence.factors}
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
        selected_edges = set(pairwise(left_selected[2])) | set(
            pairwise(right_selected[2])
        )
        factor_ids = tuple(
            sorted(
                factor_id
                for factor_id, edges in factor_edges.items()
                if selected_edges & edges
            )
        )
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
                "local_factor_ids": factor_ids,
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
    """Contract E0 to alternatives with maximum jointly satisfiable link support."""
    config = config or SphereEvidenceConfig()
    constraints, discovery = discover_paired_link_constraints(
        evidence, pairs, expected_insert_mean, insert_sd, config
    )
    width = config.minimum_pair_constraints_per_alternative
    factor_ids_by_constraint = {
        row["constraint_id"]: set(row["local_factor_ids"]) for row in discovery["rows"]
    }
    relevant_by_alternative = {}
    for local in evidence.language.alternatives:
        local_factors = set(local.evidence_ids)
        relevant_by_alternative[local.alternative_id] = tuple(
            row
            for row in constraints
            if factor_ids_by_constraint[row.constraint_id] & local_factors
        )
    candidate_count = sum(len(row) for row in relevant_by_alternative.values())
    resource_unresolved = any(
        len(row) > config.maximum_pair_witnesses
        for row in relevant_by_alternative.values()
    )
    tested = 0
    visited = 0
    peak_frontier = 0
    scored_rows = []
    if not resource_unresolved:
        for local in evidence.language.alternatives:
            relevant = relevant_by_alternative[local.alternative_id]
            language = local.language.with_paired_constraints(
                relevant
            ).with_paired_support_threshold(0)
            audit = language.maximum_paired_support_audit(config.maximum_filter_states)
            tested += 1
            visited += audit["visited_filter_states"]
            peak_frontier = max(peak_frontier, audit["peak_frontier_states"])
            if audit["status"] == "resource_unresolved":
                resource_unresolved = True
            if audit["maximum_satisfied"] is not None:
                scored_rows.append(
                    (local, language, audit["maximum_satisfied"], relevant)
                )
    maximum_support = max((row[2] for row in scored_rows), default=0)
    compatible_rows = []
    for local, language, support, relevant in scored_rows:
        required_consensus = max(
            width,
            math.ceil((1 - config.maximum_pair_null_fraction) * len(relevant)),
        )
        if support < required_consensus:
            continue
        selected = language.with_paired_support_threshold(required_consensus)
        evidence_ids = tuple(
            sorted((*local.evidence_ids, *(row.constraint_id for row in relevant)))
        )
        digest = hashlib.sha256(
            "|".join(
                (
                    *evidence_ids,
                    f"support:{support}",
                    f"threshold:{required_consensus}",
                )
            ).encode("ascii")
        ).hexdigest()[:16]
        compatible_rows.append(
            SpherePathAlternative(f"paired-consensus:{digest}", selected, evidence_ids)
        )
    alternatives = tuple(sorted(compatible_rows))
    if len(alternatives) > config.maximum_paired_alternatives:
        alternatives = ()
        resource_unresolved = True
    merged = SpherePathUnionEquivalence(evidence.base_language, alternatives)
    compatible = bool(alternatives)
    compatibility = {
        "status": (
            "resource_unresolved"
            if resource_unresolved
            else "compatible"
            if compatible
            else "incompatible"
        ),
        "compatible": None if resource_unresolved else compatible,
        "visited_filter_states": visited,
        "peak_frontier_states": peak_frontier,
        "maximum_states_per_alternative": config.maximum_filter_states,
        "candidate_pair_witnesses": candidate_count,
        "tested_pair_witnesses": tested,
        "maximum_satisfied_pair_constraints": maximum_support,
        "maximum_pair_null_fraction": config.maximum_pair_null_fraction,
        "paired_constraint_count": len(constraints),
        "factor_scoped_constraint_counts": {
            key: len(value) for key, value in sorted(relevant_by_alternative.items())
        },
        "alternative_count": len(alternatives),
    }
    merge = SphereUnionMergeResult(
        evidence.language.membership_sha256,
        merged.membership_sha256,
        True,
        evidence.language.state_count,
        merged.state_count,
        len(evidence.language.alternatives),
        len(alternatives),
        False,
        compatibility["status"],
    )
    return PairedSphereContraction(
        language=merged,
        constraints=constraints,
        merge=merge,
        audit={
            **discovery,
            "input_e0_membership_sha256": evidence.language.membership_sha256,
            "output_membership_sha256": merged.membership_sha256,
            "opinion_status": compatibility["status"],
            "output_is_input_subset": merge.output_is_input_subset,
            "graph_states_before": merge.graph_state_count_before,
            "graph_states_after": merge.graph_state_count_after,
            "input_alternative_count": merge.input_alternative_count,
            "output_alternative_count": merge.output_alternative_count,
            "pair_witness_width": width,
            "merge_rule": "per_local_factor_maximum_paired_link_consensus_with_bounded_null_fraction",
            "evidence_weights_combined_across_alternatives": False,
            "compatibility": compatibility,
        },
    )
