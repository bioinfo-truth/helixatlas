"""Pair-independent local evidence and paired contraction on the k-mer sphere."""

from __future__ import annotations

import hashlib
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import pairwise

from pilot import reverse_complement

from .solver import PairObservation
from .sphere_automaton import (
    OrderedSphereWalkConstraint,
    PairedSphereLinkConstraint,
    SphereBridgeWalk,
    SpherePathAlternative,
    SpherePathEquivalence,
    SpherePathUnionEquivalence,
    bounded_sphere_bridge_walks,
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
    minimum_bridge_edges: int = 8
    maximum_bridge_edges: int = 21
    minimum_bridge_coordinate_fraction: float = 0.80
    maximum_bridge_paths_per_event: int = 4
    maximum_bridge_walks: int = 4_096
    maximum_bridges_per_path: int = 1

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
        if not 1 <= self.minimum_bridge_edges <= self.maximum_bridge_edges:
            raise ValueError("bridge edge interval must be positive and increasing")
        if not 0.5 < self.minimum_bridge_coordinate_fraction <= 1:
            raise ValueError("bridge coordinate fraction must lie in (0.5, 1]")
        if min(
            self.maximum_bridge_paths_per_event,
            self.maximum_bridge_walks,
            self.maximum_bridges_per_path,
        ) < 1:
            raise ValueError("bridge bounds must be positive")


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
    bridges: tuple[SphereBridgeWalk, ...] = (),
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
    retained_bridge_counts = []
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
        factor_edges = set(factor.edges)
        factor_read_nodes = {
            node
            for walk, _count in base.observed_walk_support
            if set(pairwise(walk)) & factor_edges
            for node in walk
        }
        factor_bridges = tuple(
            row
            for row in bridges
            if row.walk[0] in factor_read_nodes or row.walk[-1] in factor_read_nodes
        )
        if factor_bridges:
            language = language.with_bridge_walks(
                factor_bridges,
                maximum_used=config.maximum_bridges_per_path,
            )
        retained_bridge_counts.append(len(factor_bridges))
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
        "factor_bridge_walk_counts": retained_bridge_counts,
        "maximum_factor_bridge_walks": max(retained_bridge_counts, default=0),
        "evidence_weights_combined_across_alternatives": False,
    }


def _discover_bounded_bridge_walks(
    base: SpherePathEquivalence,
    major_walk: tuple[str, ...],
    config: SphereEvidenceConfig,
) -> tuple[tuple[SphereBridgeWalk, ...], dict]:
    """Infer bounded carrier gaps from read/H0 relative-coordinate votes."""
    major_positions: dict[str, list[int]] = defaultdict(list)
    for position, node in enumerate(major_walk):
        major_positions[node].append(position)
    retained_labels = set(base.node_labels)
    coordinate_votes: dict[str, Counter[int]] = defaultdict(Counter)
    for walk, count in base.observed_walk_support:
        read_votes = set()
        for read_position, anchor in enumerate(walk):
            positions = major_positions.get(anchor, ())
            if len(positions) != 1:
                continue
            for offset, node in enumerate(walk):
                coordinate = positions[0] + offset - read_position
                if node in retained_labels and 0 <= coordinate < len(major_walk):
                    read_votes.add((node, coordinate))
        for node, coordinate in read_votes:
            coordinate_votes[node][coordinate] += count

    coordinate_by_node = {}
    coordinate_support = {}
    for node, votes in coordinate_votes.items():
        coordinate, support = votes.most_common(1)[0]
        if support / sum(votes.values()) < config.minimum_bridge_coordinate_fraction:
            continue
        coordinate_by_node[node] = coordinate
        coordinate_support[node] = support
    nodes_by_coordinate: dict[int, list[str]] = defaultdict(list)
    for node, coordinate in coordinate_by_node.items():
        nodes_by_coordinate[coordinate].append(node)

    observed_edges = {
        (base.node_labels[left], base.node_labels[right])
        for left, right in base.transitions
    }
    bridges = []
    event_count = skipped_observed = skipped_path_bound = 0
    for left in sorted(coordinate_by_node):
        left_coordinate = coordinate_by_node[left]
        for distance in range(
            config.minimum_bridge_edges, config.maximum_bridge_edges + 1
        ):
            for right in sorted(nodes_by_coordinate.get(left_coordinate + distance, ())):
                walks = bounded_sphere_bridge_walks(
                    left,
                    right,
                    distance,
                    maximum_walks=config.maximum_bridge_paths_per_event,
                )
                if not walks:
                    skipped_path_bound += 1
                    continue
                missing_walks = tuple(
                    walk
                    for walk in walks
                    if any(edge not in observed_edges for edge in pairwise(walk))
                )
                skipped_observed += len(walks) - len(missing_walks)
                if not missing_walks:
                    continue
                event_count += 1
                digest = hashlib.sha256(
                    f"{left}>{right}:{distance}".encode("ascii")
                ).hexdigest()[:16]
                bridges.extend(
                    SphereBridgeWalk(
                        f"bounded-coordinate-bridge:{digest}",
                        walk,
                        (
                            f"left-coordinate:{left_coordinate}",
                            f"right-coordinate:{left_coordinate + distance}",
                            f"left-read-support:{coordinate_support[left]}",
                            f"right-read-support:{coordinate_support[right]}",
                        ),
                    )
                    for walk in missing_walks
                )
                if len(bridges) > config.maximum_bridge_walks:
                    return (), {
                        "status": "resource_unresolved",
                        "reason": "bridge_walk_bound_exceeded",
                        "coordinate_node_count": len(coordinate_by_node),
                        "candidate_event_count": event_count,
                        "bridge_walk_count": len(bridges),
                        "maximum_bridge_walks": config.maximum_bridge_walks,
                    }
    rows = tuple(sorted(set(bridges)))
    return rows, {
        "status": "bounded_bridges_emitted" if rows else "no_bounded_bridge",
        "reason": None,
        "coordinate_node_count": len(coordinate_by_node),
        "candidate_event_count": event_count,
        "bridge_walk_count": len(rows),
        "skipped_fully_observed_walks": skipped_observed,
        "skipped_path_bound_events": skipped_path_bound,
        "minimum_bridge_edges": config.minimum_bridge_edges,
        "maximum_bridge_edges": config.maximum_bridge_edges,
        "maximum_bridges_per_path": config.maximum_bridges_per_path,
        "complete_paths_materialized": False,
        "truth_used": False,
        "reference_candidate_count": 0,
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
    bridges: tuple[SphereBridgeWalk, ...] = ()
    if factors:
        bridges, bridge_audit = _discover_bounded_bridge_walks(base, major_walk, config)
    else:
        bridge_audit = {
            "status": "not_requested_without_local_factor",
            "reason": None,
            "coordinate_node_count": 0,
            "candidate_event_count": 0,
            "bridge_walk_count": 0,
            "complete_paths_materialized": False,
            "truth_used": False,
            "reference_candidate_count": 0,
        }
    language, union_audit = _build_local_union(base, factors, config, bridges)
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
                or bridge_audit["status"] == "resource_unresolved"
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
            "bridge_walk_count": base.bridge_walk_count,
            "maximum_factor_bridge_walks": union_audit.get(
                "maximum_factor_bridge_walks", 0
            ),
            "bridge": bridge_audit,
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
    """Contract E0 to alternatives meeting the frozen joint-link consensus."""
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
    compatible_rows = []
    certified_support = []
    if not resource_unresolved:
        for local in evidence.language.alternatives:
            relevant = relevant_by_alternative[local.alternative_id]
            required_consensus = max(
                width,
                math.ceil((1 - config.maximum_pair_null_fraction) * len(relevant)),
            )
            if required_consensus > len(relevant):
                continue
            language = local.language.with_paired_constraints(
                relevant
            ).with_paired_support_threshold(required_consensus)
            audit = language.compatibility_audit(config.maximum_filter_states)
            tested += 1
            visited += audit["visited_filter_states"]
            peak_frontier = max(peak_frontier, audit["peak_frontier_states"])
            if audit["status"] == "resource_unresolved":
                resource_unresolved = True
            if audit["compatible"] is not True:
                continue
            certified_support.append(required_consensus)
            evidence_ids = tuple(
                sorted((*local.evidence_ids, *(row.constraint_id for row in relevant)))
            )
            digest = hashlib.sha256(
                "|".join(
                    (
                        *evidence_ids,
                        f"support-at-least:{required_consensus}",
                        f"threshold:{required_consensus}",
                    )
                ).encode("ascii")
            ).hexdigest()[:16]
            compatible_rows.append(
                SpherePathAlternative(
                    f"paired-consensus:{digest}", language, evidence_ids
                )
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
        "maximum_certified_pair_constraints": max(certified_support, default=0),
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
            "merge_rule": (
                "per_local_factor_existential_paired_consensus_"
                "with_bounded_null_fraction"
            ),
            "evidence_weights_combined_across_alternatives": False,
            "compatibility": compatibility,
        },
    )
