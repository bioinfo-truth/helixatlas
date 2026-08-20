"""Read-only complexity estimates for local threshold-free factor graphs."""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass

from .local_equivalence_merger import LocalEquivalenceComponent
from .raw_read_soft_factors import RawReadSoftFactorGraph


@dataclass(frozen=True)
class LocalComplexityAuditConfig:
    top_k: int = 8

    def __post_init__(self) -> None:
        if self.top_k < 1:
            raise ValueError("top-k must be positive")


def raw_read_resolution_blocks(
    components: tuple[LocalEquivalenceComponent, ...],
) -> tuple[tuple[int, int, tuple[str, ...]], ...]:
    events = sorted(
        (
            row.boundary.start_coordinate,
            row.boundary.end_coordinate,
            row.component_id,
        )
        for row in components
        if row.component_id.startswith("path-event:")
    )
    blocks: list[list] = []
    for start, end, component_id in events:
        if not blocks or start >= blocks[-1][1]:
            blocks.append([start, end, [component_id]])
        else:
            blocks[-1][1] = max(blocks[-1][1], end)
            blocks[-1][2].append(component_id)
    return tuple(
        (start, end, tuple(sorted(component_ids)))
        for start, end, component_ids in blocks
    )


def _relation_edges(graph: RawReadSoftFactorGraph) -> tuple[tuple[str, str], ...]:
    edges = {
        tuple(sorted((relation.left_component_id, relation.right_component_id)))
        for opinion in graph.opinions for relation in opinion.relations
    }
    for opinion in graph.opinions:
        for factor in opinion.disjunctive_factors:
            for index, left in enumerate(factor.component_ids):
                for right in factor.component_ids[index + 1 :]:
                    edges.add(tuple(sorted((left, right))))
    return tuple(sorted(edges))


def _connected_components(
    adjacency: dict[str, set[str]],
) -> tuple[tuple[str, ...], ...]:
    output = []
    remaining = set(adjacency)
    while remaining:
        seed = min(remaining)
        selected = set()
        stack = [seed]
        while stack:
            node = stack.pop()
            if node in selected:
                continue
            selected.add(node)
            stack.extend(sorted(adjacency[node] - selected, reverse=True))
        remaining -= selected
        output.append(tuple(sorted(selected)))
    return tuple(sorted(output))


def _weighted_min_fill_upper_bound(
    adjacency: dict[str, set[str]], domains: dict[str, int]
) -> dict:
    remaining = {node: set(neighbors) for node, neighbors in adjacency.items()}
    maximum_width = 0
    maximum_log10_separator_states = 0.0
    elimination_order = []
    while remaining:
        candidates = []
        for node, raw_neighbors in remaining.items():
            neighbors = sorted(raw_neighbors & remaining.keys())
            missing = sum(
                right not in remaining[left]
                for index, left in enumerate(neighbors)
                for right in neighbors[index + 1 :]
            )
            separator_log10 = sum(math.log10(domains[row]) for row in neighbors)
            candidates.append((separator_log10, missing, len(neighbors), node, neighbors))
        separator_log10, _missing, width, selected, neighbors = min(candidates)
        maximum_width = max(maximum_width, width)
        maximum_log10_separator_states = max(
            maximum_log10_separator_states, separator_log10
        )
        for index, left in enumerate(neighbors):
            for right in neighbors[index + 1 :]:
                remaining[left].add(right)
                remaining[right].add(left)
        for neighbor in neighbors:
            remaining[neighbor].discard(selected)
        del remaining[selected]
        elimination_order.append(selected)
    explicit_separator_states = (
        round(10**maximum_log10_separator_states)
        if maximum_log10_separator_states <= 12
        else None
    )
    return {
        "min_fill_induced_width_upper_bound": maximum_width,
        "maximum_log10_separator_assignment_count_upper_bound": (
            maximum_log10_separator_states
        ),
        "maximum_separator_assignment_count_upper_bound": explicit_separator_states,
        "elimination_order": elimination_order,
    }


def audit_raw_read_local_complexity(
    graph: RawReadSoftFactorGraph,
    config: LocalComplexityAuditConfig | None = None,
) -> dict:
    """Estimate local block/message complexity without running inference."""
    config = config or LocalComplexityAuditConfig()
    component_by_id = {row.component_id: row for row in graph.components}
    domains = {
        row.component_id: len(row.alternatives) for row in graph.components
    }
    edges = _relation_edges(graph)
    adjacency = {component_id: set() for component_id in component_by_id}
    for left, right in edges:
        adjacency[left].add(right)
        adjacency[right].add(left)

    blocks = raw_read_resolution_blocks(graph.components)
    block_by_component = {
        component_id: block_index
        for block_index, (_start, _end, component_ids) in enumerate(blocks)
        for component_id in component_ids
    }
    # Overlapping path events belong to one resolution block and exchange a
    # boundary message even if no single read relation currently joins them.
    for _start, _end, component_ids in blocks:
        for index, left in enumerate(component_ids):
            for right in component_ids[index + 1 :]:
                adjacency[left].add(right)
                adjacency[right].add(left)

    event_ids_by_observation: dict[str, set[str]] = defaultdict(set)
    for proposal in graph.proposals:
        event_ids_by_observation[proposal.observation_id].add(proposal.component_id)
    cross_block_reads = []
    for observation_id, component_ids in event_ids_by_observation.items():
        block_ids = {
            block_by_component[component_id]
            for component_id in component_ids if component_id in block_by_component
        }
        if len(block_ids) > 1:
            cross_block_reads.append((observation_id, tuple(sorted(block_ids))))

    block_rows = []
    for block_index, (start, end, component_ids) in enumerate(blocks):
        log10_raw_combinations = sum(
            math.log10(domains[row]) for row in component_ids
        )
        block_rows.append({
            "block_id": block_index,
            "start_coordinate": start,
            "end_coordinate": end,
            "span_nodes": end - start + 1,
            "event_component_ids": list(component_ids),
            "event_count": len(component_ids),
            "maximum_event_domain": max((domains[row] for row in component_ids), default=0),
            "log10_raw_path_combination_count": log10_raw_combinations,
        })

    active_cause_events = {
        row.event_id
        for opinion in graph.opinions
        for row in (
            *opinion.state_weights,
            *opinion.state_alternative_couplings,
        )
    }
    complexity = _weighted_min_fill_upper_bound(adjacency, domains)
    separator_states = complexity[
        "maximum_separator_assignment_count_upper_bound"
    ]
    return {
        "top_k": config.top_k,
        "variable_count": len(domains),
        "relation_edge_count": len(edges),
        "connected_component_count": len(_connected_components(adjacency)),
        "largest_connected_component_variables": max(
            (len(row) for row in _connected_components(adjacency)), default=0
        ),
        "read_placement_variable_count": sum(
            row.startswith("read-placement:") for row in domains
        ),
        "path_event_variable_count": sum(
            row.startswith("path-event:") for row in domains
        ),
        "active_inconsistency_cause_variable_count": len(active_cause_events),
        "inactive_inconsistency_cause_variable_count": (
            len(graph.events) - len(active_cause_events)
        ),
        "maximum_variable_domain": max(domains.values(), default=0),
        "resolution_block_count": len(blocks),
        "deterministic_internal_separator_count": max(0, len(blocks) - 1),
        "maximum_block_span_nodes": max(
            (row["span_nodes"] for row in block_rows), default=0
        ),
        "maximum_events_per_block": max(
            (row["event_count"] for row in block_rows), default=0
        ),
        "maximum_log10_raw_path_combinations_per_block": max(
            (row["log10_raw_path_combination_count"] for row in block_rows),
            default=0.0,
        ),
        "cross_block_read_count": len(cross_block_reads),
        "cross_block_reads": [
            {"observation_id": observation, "block_ids": list(block_ids)}
            for observation, block_ids in sorted(cross_block_reads)
        ],
        "blocks": block_rows,
        **complexity,
        "maximum_kbest_separator_entries_upper_bound": (
            config.top_k * separator_states
            if separator_states is not None else None
        ),
        "maximum_log10_kbest_separator_entries_upper_bound": (
            math.log10(config.top_k)
            + complexity["maximum_log10_separator_assignment_count_upper_bound"]
        ),
        "joint_assignments_materialized": False,
        "biological_hard_thresholds_used": False,
        "truth_used": False,
    }
