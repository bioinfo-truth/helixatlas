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
import json
import math
from dataclasses import asdict, dataclass

from .local_complexity_audit import raw_read_resolution_blocks
from .local_equivalence_merger import SparseCompatibilityRelation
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
    hypotheses: tuple[LocalBlockHypothesis, ...]
    residual_equivalence_present: bool
    best_unexpanded_log_weight_upper_bound: float | None
    residual_delta_upper_bound_from_best: float | None
    expanded_partial_state_count: int
    maximum_priority_queue_size: int
    complete_hypothesis_space_size: int
    complete_hypotheses_materialized: int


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
            output.setdefault(relation.right_component_id, []).append(
                (relation.left_component_id, relation)
            )
    return {
        event_id: tuple(sorted(rows, key=lambda row: row[1].relation_id))
        for event_id, rows in output.items()
    }


def _local_score_bound(
    assignment: dict[str, str],
    event_order: tuple[str, ...],
    event_domains: dict[str, tuple[str, ...]],
    event_priors: dict[tuple[str, str], float],
    placement_domains: dict[str, tuple[str, ...]],
    placement_priors: dict[tuple[str, str], float],
    relations_by_placement: dict[
        str, tuple[tuple[str, SparseCompatibilityRelation], ...]
    ],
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
    for placement_id, domain in placement_domains.items():
        placement_scores = []
        for placement_alternative in domain:
            value = placement_priors[(placement_id, placement_alternative)]
            for event_id, relation in relations_by_placement.get(placement_id, ()):
                if event_id in assignment:
                    value += relation.score(
                        placement_alternative, assignment[event_id]
                    )
                else:
                    value += max(
                        relation.score(placement_alternative, event_alternative)
                        for event_alternative in event_domains[event_id]
                    )
            placement_scores.append(value)
        score += max(placement_scores)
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
    incident_placements = tuple(sorted({
        placement_id
        for event_id in event_ids
        for placement_id, _relation in relations_by_event.get(event_id, ())
    }))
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

    # Most-connected events are assigned first so bounds tighten early.  This
    # affects work only; canonical hypothesis ordering is score/hash based.
    event_order = tuple(sorted(
        event_ids,
        key=lambda event_id: (
            -len(relations_by_event.get(event_id, ())), event_id
        ),
    ))
    complete_space_size = math.prod(len(event_domains[row]) for row in event_order)
    initial_bound = _local_score_bound(
        {}, event_order, event_domains, event_priors,
        placement_domains, placement_priors, canonical_relations,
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
                placement_domains, placement_priors, canonical_relations,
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
    )


def infer_local_top_k(
    graph: RawReadSoftFactorGraph,
    config: LocalTopKConfig | None = None,
) -> LocalTopKInferenceResult:
    """Return no more than K hypotheses independently for each local block."""
    config = config or LocalTopKConfig()
    relations_by_event = _relations_by_event(graph)
    blocks = tuple(
        _block_top_k(
            graph, block_id, start, end, event_ids,
            relations_by_event, config.top_k,
        )
        for block_id, (start, end, event_ids) in enumerate(
            raw_read_resolution_blocks(graph.components)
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
