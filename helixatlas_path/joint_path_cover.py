"""Exact minimum sphere-path covers for observed paired-fragment evidence."""

from __future__ import annotations

import hashlib
from collections import Counter, defaultdict
from dataclasses import dataclass

from pilot import reverse_complement

from .evidence_closure import _exact_corridor_edges, build_observed_evidence_classes
from .residual_path import EdgeKey, ResidualPathConfig, _best_path, _observed_graph
from .solver import PairObservation, _read_offsets


@dataclass(frozen=True)
class JointPathCoverConfig:
    expected_insert_mean: float
    insert_sd: float = 30.0
    read_length: int = 150
    maximum_insert_z: float = 3.0
    minimum_mapping_kmers: int = 3
    maximum_linkage_classes: int | None = 12
    maximum_evidence_classes: int = 128
    maximum_complete_paths: int = 4096
    maximum_partial_states: int = 100_000
    maximum_cover_states: int = 100_000
    maximum_optimal_covers: int = 2


@dataclass
class _WalkState:
    node: str
    path: tuple[str, ...]
    node_visits: Counter[str]
    edge_visits: Counter[EdgeKey]


def _enumerate_denoised_paths(
    graph: dict,
    entrance: str,
    exit_node: str,
    allowed_edges: set[EdgeKey],
    residual_config: ResidualPathConfig,
    cover_config: JointPathCoverConfig,
) -> dict:
    """Enumerate every bounded exact-length walk; never score or rank states."""
    states = [_WalkState(entrance, (entrance,), Counter({entrance: 1}), Counter())]
    expanded_states = 0
    peak_states = 1
    for step in range(residual_config.path_edges):
        following = []
        for state in states:
            for successor in sorted(graph.get(state.node, {})):
                edge = (state.node, successor)
                if edge not in allowed_edges:
                    continue
                if state.node_visits[successor] >= residual_config.maximum_node_visits:
                    continue
                if state.edge_visits[edge] >= residual_config.maximum_edge_visits:
                    continue
                node_visits = state.node_visits.copy()
                node_visits[successor] += 1
                edge_visits = state.edge_visits.copy()
                edge_visits[edge] += 1
                if step + 1 - len(edge_visits) > residual_config.maximum_repeat_edges:
                    continue
                following.append(_WalkState(
                    successor,
                    state.path + (successor,),
                    node_visits,
                    edge_visits,
                ))
        expanded_states += len(following)
        peak_states = max(peak_states, len(following))
        if len(following) > cover_config.maximum_partial_states:
            return {
                "status": "search_incomplete_ambiguous",
                "reason": "partial_state_bound_exceeded",
                "rows": [],
                "expanded_states": expanded_states,
                "peak_states": peak_states,
                "complete_path_count": 0,
                "rank_pruning_used": False,
            }
        states = following
        if not states:
            break
    complete = [state for state in states if state.node == exit_node]
    if len(complete) > cover_config.maximum_complete_paths:
        return {
            "status": "search_incomplete_ambiguous",
            "reason": "complete_path_bound_exceeded",
            "rows": [],
            "expanded_states": expanded_states,
            "peak_states": peak_states,
            "complete_path_count": len(complete),
            "rank_pruning_used": False,
        }
    rows = []
    for state in complete:
        sequence = entrance + "".join(node[-1] for node in state.path[1:])
        rows.append({
            "sequence": sequence,
            "sequence_sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
            "edges": list(zip(state.path[:-1], state.path[1:], strict=True)),
        })
    rows.sort(key=lambda row: row["sequence"])
    return {
        "status": "enumerated",
        "reason": "all_denoised_bounded_walks_enumerated",
        "rows": rows,
        "expanded_states": expanded_states,
        "peak_states": peak_states,
        "complete_path_count": len(rows),
        "rank_pruning_used": False,
    }


def _ordered_subsequence(trace: tuple[EdgeKey, ...], edges: list[EdgeKey]) -> bool:
    matched = 0
    for edge in edges:
        if matched < len(trace) and edge == trace[matched]:
            matched += 1
    return matched == len(trace)


def _pair_insert_compatible(
    row: dict,
    pairs_by_id: dict[str, PairObservation],
    supporting_ids: list[str],
    config: JointPathCoverConfig,
) -> tuple[bool, float | None]:
    positions: dict[EdgeKey, list[int]] = defaultdict(list)
    for index, edge in enumerate(row["edges"]):
        positions[edge].append(index)
    best_z = None
    for pair_id in supporting_ids:
        pair = pairs_by_id[pair_id]
        first = _read_offsets(
            pair.r1, positions, len(row["edges"][0][0]) + 1,
            config.minimum_mapping_kmers,
        )
        forward_second = reverse_complement(pair.r2)
        second = _read_offsets(
            forward_second, positions, len(row["edges"][0][0]) + 1,
            config.minimum_mapping_kmers,
        )
        implied = [
            right - left + config.read_length
            for left in first for right in second if right >= left
        ]
        if not implied:
            continue
        z_score = min(
            abs(value - config.expected_insert_mean) / config.insert_sd
            for value in implied
        )
        best_z = z_score if best_z is None else min(best_z, z_score)
    return bool(best_z is not None and best_z <= config.maximum_insert_z), best_z


def _minimum_path_cover(
    path_masks: list[tuple[int, str]],
    full_mask: int,
    cap: int,
    maximum_states: int = 100_000,
) -> dict:
    """Return the exact minimum set cover and uniqueness, capped at `cap`."""
    identities_by_mask: dict[int, list[str]] = defaultdict(list)
    for mask, sequence_hash in path_masks:
        if mask and sequence_hash not in identities_by_mask[mask]:
            identities_by_mask[mask].append(sequence_hash)
    masks = sorted(identities_by_mask)
    frontier: dict[int, set[tuple[int, ...]]] = {0: {()}}
    visited = {0}
    final_solutions: set[tuple[int, ...]] = set()
    minimum = None
    for depth in range(1, full_mask.bit_count() + 1):
        following: dict[int, set[tuple[int, ...]]] = defaultdict(set)
        for covered, solutions in frontier.items():
            for mask in masks:
                combined = covered | mask
                if combined == covered:
                    continue
                candidates = {
                    tuple(sorted((*solution, mask))) for solution in solutions
                }
                following[combined].update(candidates)
                following[combined] = set(sorted(following[combined])[:cap])
        if full_mask in following:
            minimum = depth
            final_solutions = following[full_mask]
            break
        frontier = {
            covered: solutions
            for covered, solutions in following.items()
            if covered not in visited
        }
        visited.update(frontier)
        if len(visited) > maximum_states:
            return {
                "status": "search_incomplete_ambiguous",
                "reason": "cover_state_bound_exceeded",
                "minimum_component_count": None,
                "optimal_cover_count_capped": 0,
                "unique_path_set": False,
                "witness_sequence_sha256": [],
            }
        if not frontier:
            break
    if minimum is None:
        return {
            "status": "search_incomplete_ambiguous",
            "reason": "some_linkage_classes_have_no_compatible_path",
            "minimum_component_count": None,
            "optimal_cover_count_capped": 0,
            "unique_path_set": False,
            "witness_sequence_sha256": [],
        }
    identity_solutions = []
    for solution in sorted(final_solutions):
        choices = [identities_by_mask[mask] for mask in solution]
        product = [()]
        for values in choices:
            product = [
                tuple(sorted((*prefix, value)))
                for prefix in product for value in values[:cap]
            ][:cap]
        identity_solutions.extend(product)
        identity_solutions = sorted(set(identity_solutions))[:cap]
    unique = len(identity_solutions) == 1
    return {
        "status": (
            "minimum_path_set_unique" if unique
            else "minimum_path_set_multi_explanation"
        ),
        "reason": (
            "one_optimal_path_identity_set_covers_all_linkages" if unique
            else "multiple_optimal_path_identity_sets_cover_all_linkages"
        ),
        "minimum_component_count": minimum,
        "optimal_cover_count_capped": len(identity_solutions),
        "unique_path_set": unique,
        "witness_sequence_sha256": list(identity_solutions[0]),
        "optimal_identity_sets_capped": [list(row) for row in identity_solutions],
    }


def _event_linkage_connectivity(
    evidence: dict, active_class_ids: set[str] | None = None
) -> dict:
    active_class_ids = active_class_ids or {
        row["class_id"] for row in evidence["classes"]
    }
    event_edges = {
        tuple(row["edges"][0])
        for row in evidence["classes"]
        if row["kind"] == "replicated_edge" and row["class_id"] in active_class_ids
    }
    parent = {edge: edge for edge in event_edges}

    def find(edge: EdgeKey) -> EdgeKey:
        while parent[edge] != edge:
            parent[edge] = parent[parent[edge]]
            edge = parent[edge]
        return edge

    def union(left: EdgeKey, right: EdgeKey) -> None:
        left_root = find(left)
        right_root = find(right)
        if left_root != right_root:
            parent[right_root] = left_root

    linked = set()
    for row in evidence["classes"]:
        if (
            row["kind"] != "fragment_linkage"
            or row["class_id"] not in active_class_ids
        ):
            continue
        members = sorted({tuple(edge) for edge in row["edges"]} & event_edges)
        linked.update(members)
        for left, right in zip(members, members[1:]):
            union(left, right)
    components = {find(edge) for edge in event_edges}
    return {
        "replicated_event_count": len(event_edges),
        "linked_event_count": len(linked),
        "linked_event_fraction": len(linked) / len(event_edges) if event_edges else 0.0,
        "linkage_component_count": len(components),
        "all_events_linked": bool(event_edges) and len(linked) == len(event_edges),
    }


def infer_minimum_joint_path_cover(
    pairs: list[PairObservation],
    entrance: str,
    exit_node: str,
    residual_config: ResidualPathConfig,
    cover_config: JointPathCoverConfig,
) -> dict:
    """Infer the minimum denoised sphere-path set explaining all linkages."""
    if cover_config.expected_insert_mean <= 0 or cover_config.insert_sd <= 0:
        raise ValueError("insert mean and dispersion must be positive")
    if (
        cover_config.maximum_linkage_classes is not None
        and cover_config.maximum_linkage_classes < 1
    ):
        raise ValueError("maximum linkage classes must be positive")
    if cover_config.maximum_evidence_classes < 1:
        raise ValueError("maximum evidence classes must be positive")
    if cover_config.maximum_optimal_covers < 2:
        raise ValueError("at least two optimal covers are needed to certify uniqueness")
    graph = _observed_graph(pairs, residual_config)
    major, major_states = _best_path(
        graph, entrance, exit_node, residual_config,
        lambda _edge, observed: len(observed.fragments),
    )
    if major is None:
        return {
            "status": "search_incomplete_ambiguous",
            "reason": "no_complete_major_path",
            "reference_candidate_count": 0,
        }
    evidence = build_observed_evidence_classes(
        pairs, entrance, exit_node, set(major["edges"]), residual_config
    )
    linkage = [row for row in evidence["classes"] if row["kind"] == "fragment_linkage"]
    if not linkage:
        return {
            "status": "no_linked_event_evidence",
            "reason": "no_physical_fragment_linkage_class",
            "major_path": major["sequence"],
            "evidence": evidence,
            "minimum_component_count": 0,
            "unique_path_set": False,
            "reference_candidate_count": 0,
        }
    if (
        cover_config.maximum_linkage_classes is not None
        and len(linkage) > cover_config.maximum_linkage_classes
    ):
        return {
            "status": "search_incomplete_ambiguous",
            "reason": "linkage_class_bound_exceeded",
            "major_path": major["sequence"],
            "evidence": evidence,
            "linkage_class_count": len(linkage),
            "reference_candidate_count": 0,
        }
    classes = evidence["classes"]
    if len(classes) > cover_config.maximum_evidence_classes:
        return {
            "status": "search_incomplete_ambiguous",
            "reason": "evidence_class_bound_exceeded",
            "major_path": major["sequence"],
            "evidence": evidence,
            "evidence_class_count": len(classes),
            "reference_candidate_count": 0,
        }
    # Keep every observed connector that belongs to an exact-length
    # entrance-to-exit walk.  Replication defines the evidence universe, while
    # corridor reachability (not edge depth or rank) defines which connectors
    # may join those events into a biological explanation.
    corridor_edges = _exact_corridor_edges(
        graph, entrance, exit_node, residual_config.path_edges
    )
    enumerated = _enumerate_denoised_paths(
        graph,
        entrance,
        exit_node,
        corridor_edges,
        residual_config,
        cover_config,
    )
    if enumerated["status"] != "enumerated":
        return {
            **enumerated,
            "major_path": major["sequence"],
            "evidence": evidence,
            "linkage_class_count": len(linkage),
            "expanded_states": major_states + enumerated["expanded_states"],
            "reference_candidate_count": 0,
        }
    pairs_by_id = {pair.pair_id: pair for pair in pairs}
    path_masks = []
    path_rows = []
    for path in enumerated["rows"]:
        mask = 0
        insert_z = {}
        for index, evidence_class in enumerate(classes):
            traces = [tuple(map(tuple, trace)) for trace in evidence_class["traces"]]
            if not all(_ordered_subsequence(trace, path["edges"]) for trace in traces):
                continue
            if (
                evidence_class["kind"] == "fragment_linkage"
                and evidence_class["mate_trace_count"] >= 2
            ):
                compatible, z_score = _pair_insert_compatible(
                    path,
                    pairs_by_id,
                    evidence_class["supporting_fragment_ids"],
                    cover_config,
                )
                insert_z[evidence_class["class_id"]] = z_score
                if not compatible:
                    continue
            mask |= 1 << index
        path_masks.append((mask, path["sequence_sha256"]))
        multiplicity = Counter(map(tuple, path["edges"]))
        event_depths = [
            len(graph[left][right].fragments) / multiplicity[(left, right)]
            for left, right in multiplicity
            if (left, right) not in set(map(tuple, major["edges"]))
            and len(graph[left][right].fragments) >= 2
        ]
        median_depth = (
            sorted(event_depths)[len(event_depths) // 2] if event_depths else 0.0
        )
        depth_mad = (
            sorted(abs(value - median_depth) for value in event_depths)[
                len(event_depths) // 2
            ]
            if event_depths else 0.0
        )
        path_rows.append({
            "sequence": path["sequence"],
            "sequence_sha256": path["sequence_sha256"],
            "covered_linkage_mask": mask,
            "covered_linkage_count": mask.bit_count(),
            "insert_z_by_class": insert_z,
            "event_depth_count": len(event_depths),
            "multiplicity_adjusted_depth_median": median_depth,
            "multiplicity_adjusted_depth_mad": depth_mad,
        })
    compatible_mask = 0
    for mask, _sequence_hash in path_masks:
        compatible_mask |= mask
    incompatible_classes = [
        row for index, row in enumerate(classes)
        if not compatible_mask & (1 << index)
    ]
    active_class_ids = {
        row["class_id"] for index, row in enumerate(classes)
        if compatible_mask & (1 << index)
    }
    cover = _minimum_path_cover(
        path_masks,
        compatible_mask,
        cover_config.maximum_optimal_covers,
        cover_config.maximum_cover_states,
    )
    connectivity = _event_linkage_connectivity(evidence, active_class_ids)
    raw_unique = cover["unique_path_set"]
    identity_safe = bool(
        raw_unique
        and connectivity["all_events_linked"]
        and connectivity["linkage_component_count"]
        == cover["minimum_component_count"]
        and not any(row["kind"] == "replicated_edge" for row in incompatible_classes)
    )
    if raw_unique and not identity_safe:
        cover = {
            **cover,
            "status": "minimum_path_set_unlinked_ambiguous",
            "reason": "optimal_cover_contains_events_not_jointly_linked_by_fragments",
            "raw_cover_unique": True,
            "diagnostic_witness_sequence_sha256": cover["witness_sequence_sha256"],
            "witness_sequence_sha256": [],
            "unique_path_set": False,
        }
    else:
        cover["raw_cover_unique"] = raw_unique
        cover["diagnostic_witness_sequence_sha256"] = []
    return {
        **cover,
        "major_path": major["sequence"],
        "evidence": evidence,
        "evidence_class_count": len(classes),
        "linkage_class_count": len(linkage),
        "two_mate_interval_class_count": sum(
            row["mate_trace_count"] >= 2 for row in linkage
        ),
        "denoised_complete_path_count": enumerated["complete_path_count"],
        "denoised_peak_states": enumerated["peak_states"],
        "expanded_states": major_states + enumerated["expanded_states"],
        "rank_pruning_used": False,
        "event_linkage_connectivity": connectivity,
        "structurally_incompatible_class_count": len(incompatible_classes),
        "structurally_incompatible_linkage_class_count": sum(
            row["kind"] == "fragment_linkage" for row in incompatible_classes
        ),
        "structurally_incompatible_event_class_count": sum(
            row["kind"] == "replicated_edge" for row in incompatible_classes
        ),
        "compatible_evidence_mask": compatible_mask,
        "path_coverage": path_rows,
        "reference_candidate_count": 0,
    }
