"""Lazy per-block Top-K inference over raw-read local factor graphs.

Top-K is local: each deterministic resolution block gets its own small set of
path-equivalence hypotheses.  Read-placement variables are nuisance states and
are maximized locally; they never appear in a global Cartesian product.  A
best-first search uses admissible upper bounds and stops after K complete local
hypotheses, retaining the best unexpanded bound as a residual equivalence class.
"""

from __future__ import annotations

import hashlib
import heapq
import itertools
import json
import math
from dataclasses import asdict, dataclass

from .local_complexity_audit import raw_read_resolution_blocks
from .local_equivalence_merger import (
    SparseCompatibilityRelation,
    SparseDisjunctiveCompatibilityFactor,
)
from .raw_read_soft_factors import RawReadSoftFactorGraph
from .sphere_automaton import sequence_to_kmer_walk


def _hash(payload: object) -> str:
    encoded = json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


@dataclass(frozen=True)
class LocalTopKConfig:
    top_k: int = 8

    def __post_init__(self) -> None:
        if self.top_k < 1:
            raise ValueError("top-k must be positive")


@dataclass(frozen=True)
class LocalBlockHypothesis:
    rank: int
    event_alternatives: tuple[tuple[str, str], ...]
    log_weight: float
    delta_from_best: float
    hypothesis_sha256: str


@dataclass(frozen=True)
class LocalBlockTopKResult:
    block_id: int
    start_coordinate: int
    end_coordinate: int
    event_component_ids: tuple[str, ...]
    incident_read_placement_ids: tuple[str, ...]
    paired_placement_relation_ids: tuple[str, ...]
    paired_event_relation_ids: tuple[str, ...]
    disjunctive_factor_ids: tuple[str, ...]
    hypotheses: tuple[LocalBlockHypothesis, ...]
    residual_equivalence_present: bool
    best_unexpanded_log_weight_upper_bound: float | None
    residual_delta_upper_bound_from_best: float | None
    expanded_partial_state_count: int
    maximum_priority_queue_size: int
    complete_hypothesis_space_size: int
    complete_hypotheses_materialized: int
    maximum_placement_network_assignment_count: int


@dataclass(frozen=True)
class LocalTopKInferenceResult:
    blocks: tuple[LocalBlockTopKResult, ...]
    top_k: int
    state_sha256: str
    audit: dict

    def to_dict(self) -> dict:
        return {
            "blocks": [asdict(row) for row in self.blocks],
            "top_k": self.top_k,
            "state_sha256": self.state_sha256,
            "audit": self.audit,
        }


def _relations_by_event(
    graph: RawReadSoftFactorGraph,
) -> dict[str, tuple[tuple[str, SparseCompatibilityRelation], ...]]:
    output: dict[str, list[tuple[str, SparseCompatibilityRelation]]] = {}
    for opinion in graph.opinions:
        for relation in opinion.relations:
            if (
                not relation.left_component_id.startswith("read-placement:")
                or not relation.right_component_id.startswith("path-event:")
            ):
                continue
            output.setdefault(relation.right_component_id, []).append(
                (relation.left_component_id, relation)
            )
    return {
        event_id: tuple(sorted(rows, key=lambda row: row[1].relation_id))
        for event_id, rows in output.items()
    }


def _paired_placement_relations(
    graph: RawReadSoftFactorGraph,
) -> tuple[SparseCompatibilityRelation, ...]:
    return tuple(sorted(
        relation
        for opinion in graph.opinions
        for relation in opinion.relations
        if relation.left_component_id.startswith("read-placement:")
        and relation.right_component_id.startswith("read-placement:")
    ))


def _paired_event_relations(
    graph: RawReadSoftFactorGraph,
) -> tuple[SparseCompatibilityRelation, ...]:
    return tuple(sorted(
        relation
        for opinion in graph.opinions
        for relation in opinion.relations
        if relation.left_component_id.startswith("path-event:")
        and relation.right_component_id.startswith("path-event:")
    ))


def _disjunctive_factors(
    graph: RawReadSoftFactorGraph,
) -> tuple[SparseDisjunctiveCompatibilityFactor, ...]:
    factors = tuple(sorted(
        factor
        for opinion in graph.opinions
        for factor in opinion.disjunctive_factors
    ))
    components = {
        row.component_id: {alternative.alternative_id for alternative in row.alternatives}
        for row in graph.components
    }
    for factor in factors:
        if not any(
            component_id.startswith("read-placement:")
            for component_id in factor.component_ids
        ) or not any(
            component_id.startswith("path-event:")
            for component_id in factor.component_ids
        ):
            raise ValueError(
                "raw-read Top-K disjunctive factors require placement and event components"
            )
        for term in factor.terms:
            for component_id, alternative_id in term.assignments:
                if alternative_id not in components.get(component_id, set()):
                    raise ValueError(
                        "disjunctive factor refers to an unknown graph alternative"
                    )
    return factors


def _joint_resolution_blocks(
    graph: RawReadSoftFactorGraph,
    event_relations: tuple[SparseCompatibilityRelation, ...],
    disjunctive_factors: tuple[SparseDisjunctiveCompatibilityFactor, ...],
) -> tuple[tuple[int, int, tuple[str, ...]], ...]:
    """Join only deterministic blocks connected by a paired phase factor."""
    blocks = raw_read_resolution_blocks(graph.components)
    if not event_relations and not disjunctive_factors:
        return blocks
    block_by_event = {
        event_id: index
        for index, (_start, _end, event_ids) in enumerate(blocks)
        for event_id in event_ids
    }
    parent = list(range(len(blocks)))

    def root(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    def union(left: int, right: int) -> None:
        left_root = root(left)
        right_root = root(right)
        if left_root != right_root:
            parent[max(left_root, right_root)] = min(left_root, right_root)

    for relation in event_relations:
        if (
            relation.left_component_id not in block_by_event
            or relation.right_component_id not in block_by_event
        ):
            raise ValueError("paired phase relation references an unknown path event")
        union(
            block_by_event[relation.left_component_id],
            block_by_event[relation.right_component_id],
        )
    for factor in disjunctive_factors:
        event_ids = tuple(
            component_id for component_id in factor.component_ids
            if component_id.startswith("path-event:")
        )
        if any(event_id not in block_by_event for event_id in event_ids):
            raise ValueError("disjunctive factor references an unknown path event")
        for event_id in event_ids[1:]:
            union(block_by_event[event_ids[0]], block_by_event[event_id])
    grouped: dict[int, list[int]] = {}
    for index in range(len(blocks)):
        grouped.setdefault(root(index), []).append(index)
    output = []
    for indices in grouped.values():
        output.append((
            min(blocks[index][0] for index in indices),
            max(blocks[index][1] for index in indices),
            tuple(sorted({
                event_id
                for index in indices
                for event_id in blocks[index][2]
            })),
        ))
    return tuple(sorted(output))


def _placement_groups(
    placement_ids: tuple[str, ...],
    paired_relations: tuple[SparseCompatibilityRelation, ...],
    disjunctive_factors: tuple[SparseDisjunctiveCompatibilityFactor, ...],
) -> tuple[tuple[str, ...], ...]:
    adjacency = {row: set() for row in placement_ids}
    for relation in paired_relations:
        adjacency[relation.left_component_id].add(relation.right_component_id)
        adjacency[relation.right_component_id].add(relation.left_component_id)
    for factor in disjunctive_factors:
        factor_placements = tuple(
            component_id for component_id in factor.component_ids
            if component_id.startswith("read-placement:")
        )
        for left in factor_placements:
            for right in factor_placements:
                if left != right:
                    adjacency[left].add(right)
    groups = []
    remaining = set(placement_ids)
    while remaining:
        seed = min(remaining)
        selected = set()
        stack = [seed]
        while stack:
            row = stack.pop()
            if row in selected:
                continue
            selected.add(row)
            stack.extend(sorted(adjacency[row] - selected, reverse=True))
        remaining -= selected
        groups.append(tuple(sorted(selected)))
    return tuple(sorted(groups))


def _placement_network_bound(
    assignment: dict[str, str],
    event_domains: dict[str, tuple[str, ...]],
    placement_groups: tuple[tuple[str, ...], ...],
    placement_domains: dict[str, tuple[str, ...]],
    placement_priors: dict[tuple[str, str], float],
    relations_by_placement: dict[
        str, tuple[tuple[str, SparseCompatibilityRelation], ...]
    ],
    paired_relations: tuple[SparseCompatibilityRelation, ...],
    disjunctive_factors: tuple[SparseDisjunctiveCompatibilityFactor, ...],
) -> float:
    paired_by_group = {
        group: tuple(
            relation for relation in paired_relations
            if relation.left_component_id in group
            and relation.right_component_id in group
        )
        for group in placement_groups
    }
    factors_by_group = {
        group: tuple(
            factor for factor in disjunctive_factors
            if {
                component_id for component_id in factor.component_ids
                if component_id.startswith("read-placement:")
            } <= set(group)
        )
        for group in placement_groups
    }
    total = 0.0
    for group in placement_groups:
        best = -math.inf
        for values in itertools.product(*(placement_domains[row] for row in group)):
            selected = dict(zip(group, values, strict=True))
            value = sum(
                placement_priors[(placement_id, alternative_id)]
                for placement_id, alternative_id in selected.items()
            )
            for placement_id, placement_alternative in selected.items():
                for event_id, relation in relations_by_placement.get(
                    placement_id, ()
                ):
                    if event_id in assignment:
                        value += relation.score(
                            placement_alternative, assignment[event_id]
                        )
                    else:
                        value += max(
                            relation.score(
                                placement_alternative, event_alternative
                            )
                            for event_alternative in event_domains[event_id]
                        )
            for relation in paired_by_group[group]:
                value += relation.score(
                    selected[relation.left_component_id],
                    selected[relation.right_component_id],
                )
            combined = {**assignment, **selected}
            for factor in factors_by_group[group]:
                value += factor.upper_bound(combined)
            best = max(best, value)
        total += best
    return total


def _event_relation_bound(
    assignment: dict[str, str],
    event_domains: dict[str, tuple[str, ...]],
    relations: tuple[SparseCompatibilityRelation, ...],
) -> float:
    total = 0.0
    for relation in relations:
        left = assignment.get(relation.left_component_id)
        right = assignment.get(relation.right_component_id)
        left_domain = (
            (left,) if left is not None
            else event_domains[relation.left_component_id]
        )
        right_domain = (
            (right,) if right is not None
            else event_domains[relation.right_component_id]
        )
        total += max(
            relation.score(left_value, right_value)
            for left_value in left_domain
            for right_value in right_domain
        )
    return total


def _local_score_bound(
    assignment: dict[str, str],
    event_order: tuple[str, ...],
    event_domains: dict[str, tuple[str, ...]],
    event_priors: dict[tuple[str, str], float],
    placement_domains: dict[str, tuple[str, ...]],
    placement_priors: dict[tuple[str, str], float],
    placement_groups: tuple[tuple[str, ...], ...],
    relations_by_placement: dict[
        str, tuple[tuple[str, SparseCompatibilityRelation], ...]
    ],
    paired_relations: tuple[SparseCompatibilityRelation, ...],
    event_relations: tuple[SparseCompatibilityRelation, ...],
    disjunctive_factors: tuple[SparseDisjunctiveCompatibilityFactor, ...],
) -> float:
    score = 0.0
    for event_id in event_order:
        if event_id in assignment:
            score += event_priors[(event_id, assignment[event_id])]
        else:
            score += max(
                event_priors[(event_id, alternative)]
                for alternative in event_domains[event_id]
            )
    score += _placement_network_bound(
        assignment,
        event_domains,
        placement_groups,
        placement_domains,
        placement_priors,
        relations_by_placement,
        paired_relations,
        disjunctive_factors,
    )
    score += _event_relation_bound(
        assignment, event_domains, event_relations
    )
    return score


def _block_top_k(
    graph: RawReadSoftFactorGraph,
    block_id: int,
    start: int,
    end: int,
    event_ids: tuple[str, ...],
    relations_by_event: dict[
        str, tuple[tuple[str, SparseCompatibilityRelation], ...]
    ],
    all_paired_relations: tuple[SparseCompatibilityRelation, ...],
    all_event_relations: tuple[SparseCompatibilityRelation, ...],
    all_disjunctive_factors: tuple[SparseDisjunctiveCompatibilityFactor, ...],
    top_k: int,
) -> LocalBlockTopKResult:
    components = {row.component_id: row for row in graph.components}
    event_domains = {
        event_id: tuple(
            row.alternative_id for row in components[event_id].alternatives
        )
        for event_id in event_ids
    }
    event_priors = {
        (event_id, row.alternative_id): row.prior_log_weight
        for event_id in event_ids for row in components[event_id].alternatives
    }
    selected_placements = {
        placement_id
        for event_id in event_ids
        for placement_id, _relation in relations_by_event.get(event_id, ())
    }
    disjunctive_factors = tuple(
        factor for factor in all_disjunctive_factors
        if any(component_id in event_ids for component_id in factor.component_ids)
    )
    selected_placements.update(
        component_id
        for factor in disjunctive_factors
        for component_id in factor.component_ids
        if component_id.startswith("read-placement:")
    )
    changed = True
    while changed:
        changed = False
        for relation in all_paired_relations:
            if (
                relation.left_component_id in selected_placements
                or relation.right_component_id in selected_placements
            ):
                previous = len(selected_placements)
                selected_placements.update((
                    relation.left_component_id, relation.right_component_id
                ))
                changed = changed or len(selected_placements) != previous
    incident_placements = tuple(sorted(selected_placements))
    paired_relations = tuple(
        relation for relation in all_paired_relations
        if relation.left_component_id in selected_placements
        and relation.right_component_id in selected_placements
    )
    event_relations = tuple(
        relation for relation in all_event_relations
        if relation.left_component_id in event_ids
        and relation.right_component_id in event_ids
    )
    placement_domains = {
        placement_id: tuple(
            row.alternative_id for row in components[placement_id].alternatives
        )
        for placement_id in incident_placements
    }
    placement_priors = {
        (placement_id, row.alternative_id): row.prior_log_weight
        for placement_id in incident_placements
        for row in components[placement_id].alternatives
    }
    relations_by_placement: dict[
        str, list[tuple[str, SparseCompatibilityRelation]]
    ] = {placement_id: [] for placement_id in incident_placements}
    for event_id in event_ids:
        for placement_id, relation in relations_by_event.get(event_id, ()):
            relations_by_placement[placement_id].append((event_id, relation))
    canonical_relations = {
        placement_id: tuple(sorted(rows, key=lambda row: row[0]))
        for placement_id, rows in relations_by_placement.items()
    }
    placement_groups = _placement_groups(
        incident_placements, paired_relations, disjunctive_factors
    )
    maximum_placement_assignments = max(
        (
            math.prod(len(placement_domains[row]) for row in group)
            for group in placement_groups
        ),
        default=0,
    )

    # Most-connected events are assigned first so bounds tighten early.  This
    # affects work only; canonical hypothesis ordering is score/hash based.
    event_order = tuple(sorted(
        event_ids,
        key=lambda event_id: (
            -len(relations_by_event.get(event_id, ()))
            - sum(
                event_id in (
                    relation.left_component_id,
                    relation.right_component_id,
                )
                for relation in event_relations
            ),
            event_id,
        ),
    ))
    complete_space_size = math.prod(len(event_domains[row]) for row in event_order)
    initial_bound = _local_score_bound(
        {}, event_order, event_domains, event_priors,
        placement_domains, placement_priors, placement_groups,
        canonical_relations, paired_relations, event_relations,
        disjunctive_factors,
    )
    queue: list[tuple[float, int, tuple[tuple[str, str], ...]]] = [
        (-initial_bound, 0, ())
    ]
    expanded = 0
    maximum_queue = 1
    complete: list[tuple[float, tuple[tuple[str, str], ...]]] = []
    while queue and len(complete) < top_k:
        negative_bound, depth, selected = heapq.heappop(queue)
        expanded += 1
        assignment = dict(selected)
        if depth == len(event_order):
            complete.append((-negative_bound, tuple(sorted(selected))))
            continue
        event_id = event_order[depth]
        for alternative in event_domains[event_id]:
            following = (*selected, (event_id, alternative))
            bound = _local_score_bound(
                dict(following), event_order, event_domains, event_priors,
                placement_domains, placement_priors, placement_groups,
                canonical_relations, paired_relations, event_relations,
                disjunctive_factors,
            )
            heapq.heappush(queue, (-bound, depth + 1, following))
        maximum_queue = max(maximum_queue, len(queue))

    complete.sort(key=lambda row: (-row[0], row[1]))
    best = complete[0][0]
    hypotheses = tuple(
        LocalBlockHypothesis(
            rank=index,
            event_alternatives=assignment,
            log_weight=score,
            delta_from_best=score - best,
            hypothesis_sha256=_hash(assignment),
        )
        for index, (score, assignment) in enumerate(complete, 1)
    )
    residual_bound = -queue[0][0] if queue else None
    return LocalBlockTopKResult(
        block_id=block_id,
        start_coordinate=start,
        end_coordinate=end,
        event_component_ids=event_ids,
        incident_read_placement_ids=incident_placements,
        paired_placement_relation_ids=tuple(
            row.relation_id for row in paired_relations
        ),
        paired_event_relation_ids=tuple(
            row.relation_id for row in event_relations
        ),
        disjunctive_factor_ids=tuple(
            row.factor_id for row in disjunctive_factors
        ),
        hypotheses=hypotheses,
        residual_equivalence_present=bool(queue),
        best_unexpanded_log_weight_upper_bound=residual_bound,
        residual_delta_upper_bound_from_best=(
            residual_bound - best if residual_bound is not None else None
        ),
        expanded_partial_state_count=expanded,
        maximum_priority_queue_size=maximum_queue,
        complete_hypothesis_space_size=complete_space_size,
        complete_hypotheses_materialized=len(hypotheses),
        maximum_placement_network_assignment_count=maximum_placement_assignments,
    )


def infer_local_top_k(
    graph: RawReadSoftFactorGraph,
    config: LocalTopKConfig | None = None,
) -> LocalTopKInferenceResult:
    """Return no more than K hypotheses independently for each local block."""
    config = config or LocalTopKConfig()
    relations_by_event = _relations_by_event(graph)
    paired_relations = _paired_placement_relations(graph)
    event_relations = _paired_event_relations(graph)
    disjunctive_factors = _disjunctive_factors(graph)
    resolution_blocks = _joint_resolution_blocks(
        graph, event_relations, disjunctive_factors
    )
    blocks = tuple(
        _block_top_k(
            graph, block_id, start, end, event_ids,
            relations_by_event,
            paired_relations,
            event_relations,
            disjunctive_factors,
            config.top_k,
        )
        for block_id, (start, end, event_ids) in enumerate(
            resolution_blocks
        )
    )
    payload = [asdict(row) for row in blocks]
    return LocalTopKInferenceResult(
        blocks=blocks,
        top_k=config.top_k,
        state_sha256=_hash(payload),
        audit={
            "local_block_count": len(blocks),
            "maximum_hypotheses_per_block": max(
                (len(row.hypotheses) for row in blocks), default=0
            ),
            "total_materialized_hypotheses": sum(
                len(row.hypotheses) for row in blocks
            ),
            "total_complete_hypothesis_space_size": sum(
                row.complete_hypothesis_space_size for row in blocks
            ),
            "expanded_partial_state_count": sum(
                row.expanded_partial_state_count for row in blocks
            ),
            "maximum_priority_queue_size": max(
                (row.maximum_priority_queue_size for row in blocks), default=0
            ),
            "blocks_with_residual_equivalence": sum(
                row.residual_equivalence_present for row in blocks
            ),
            "paired_placement_relation_count": len(paired_relations),
            "paired_event_relation_count": len(event_relations),
            "paired_event_relation_evaluation_count": sum(
                len(row.paired_event_relation_ids) for row in blocks
            ),
            "paired_event_relations_evaluated_once": sum(
                len(row.paired_event_relation_ids) for row in blocks
            ) == len(event_relations),
            "disjunctive_factor_count": len(disjunctive_factors),
            "disjunctive_factor_evaluation_count": sum(
                len(row.disjunctive_factor_ids) for row in blocks
            ),
            "disjunctive_factors_evaluated_once": sum(
                len(row.disjunctive_factor_ids) for row in blocks
            ) == len(disjunctive_factors),
            "phase_connected_resolution_block_count": len(resolution_blocks),
            "maximum_placement_network_assignment_count": max(
                (
                    row.maximum_placement_network_assignment_count
                    for row in blocks
                ),
                default=0,
            ),
            "global_hypothesis_combinations_materialized": False,
            "read_placement_combinations_materialized": False,
            "inactive_inconsistency_states_materialized": False,
            "biological_hard_thresholds_used": False,
            "rank_pruning_used": False,
            "truth_used": False,
        },
    )


def local_top_k_contains_sequence_event(
    graph: RawReadSoftFactorGraph,
    result: LocalTopKInferenceResult,
    sequence: str,
    *,
    kmer: int,
) -> bool:
    """Post-hoc test that a non-major truth event occurs in a local Top-K."""
    truth_walk = sequence_to_kmer_walk(sequence, kmer)
    components = {row.component_id: row for row in graph.components}
    assignments_by_event: dict[str, set[str]] = {}
    for block in result.blocks:
        for hypothesis in block.hypotheses:
            for event_id, alternative_id in hypothesis.event_alternatives:
                assignments_by_event.setdefault(event_id, set()).add(alternative_id)
    for event_id, selected in assignments_by_event.items():
        component = components[event_id]
        start = component.boundary.start_coordinate
        end = component.boundary.end_coordinate
        if start < 0 or end >= len(truth_walk):
            continue
        expected = truth_walk[start : end + 1]
        for alternative in component.alternatives:
            if (
                alternative.alternative_id != "major"
                and alternative.alternative_id in selected
                and alternative.sphere_walk == expected
            ):
                return True
    return False
