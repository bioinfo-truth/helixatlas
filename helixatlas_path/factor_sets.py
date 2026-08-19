"""Bounded construction of source-disjoint overlapping pathlet-factor sets.

Pairwise read-overlap proposals are edges on physical molecule IDs.  A valid
factor set is a matching on that molecule graph and a connected component on
the possible path-interval graph.  Every maximal valid set is retained; scores
are not used to select or rank one matching over another.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from dataclasses import dataclass

from .path_language import (
    PathletLikelihoodFactor,
    PathletLikelihoodPlugin,
)
from .pathlet_denoise import (
    PathletDenoiseConfig,
    discover_quality_aware_pathlet_factors,
)
from .repeat_generalization import collapse_exact_duplicate_families
from .solver import PairObservation


@dataclass(frozen=True)
class FactorSetConfig:
    minimum_factors_per_set: int = 2
    maximum_input_factors: int = 20
    maximum_candidate_subsets: int = 100_000
    maximum_factor_sets: int = 512
    maximum_pair_comparisons: int = 2_000
    maximum_pairwise_candidate_states: int = 100_000


@dataclass(frozen=True)
class PairwisePathletFactorDiscovery:
    factors: tuple[PathletLikelihoodFactor, ...]
    audit: dict


@dataclass(frozen=True)
class IndependentOverlappingFactorSet:
    factor_set_id: str
    factors: tuple[PathletLikelihoodFactor, ...]
    source_ids: tuple[str, ...]
    span_start: int
    span_end: int

    @property
    def factor_ids(self) -> tuple[str, ...]:
        return tuple(factor.constraint_id for factor in self.factors)

    def plugin(self) -> PathletLikelihoodPlugin:
        return PathletLikelihoodPlugin(
            plugin_id=f"{self.factor_set_id}:plugin",
            factors=self.factors,
        )

    def to_dict(self) -> dict:
        return {
            "factor_set_id": self.factor_set_id,
            "factor_ids": list(self.factor_ids),
            "source_ids": list(self.source_ids),
            "span": [self.span_start, self.span_end],
        }


@dataclass(frozen=True)
class FactorSetDiscovery:
    factor_sets: tuple[IndependentOverlappingFactorSet, ...]
    audit: dict


def _factor_span(factor: PathletLikelihoodFactor) -> tuple[int, int]:
    return (
        min(row.start_min for row in factor.alternatives),
        max(
            row.start_max + len(row.base_log_potentials)
            for row in factor.alternatives
        ),
    )


def _overlaps(first: tuple[int, int], second: tuple[int, int]) -> bool:
    return first[0] < second[1] and second[0] < first[1]


def _is_source_disjoint(
    factors: tuple[PathletLikelihoodFactor, ...],
) -> bool:
    observed = set()
    for factor in factors:
        selected = set(factor.source_ids)
        if len(selected) != len(factor.source_ids) or observed & selected:
            return False
        observed.update(selected)
    return True


def _is_interval_connected(
    factors: tuple[PathletLikelihoodFactor, ...],
) -> bool:
    spans = [_factor_span(factor) for factor in factors]
    reached = {0}
    stack = [0]
    while stack:
        selected = stack.pop()
        for index, span in enumerate(spans):
            if index not in reached and _overlaps(spans[selected], span):
                reached.add(index)
                stack.append(index)
    return len(reached) == len(factors)


def discover_pairwise_quality_pathlet_factors(
    pairs: list[PairObservation],
    major_context: str,
    path_start: int,
    path_end: int,
    denoise_config: PathletDenoiseConfig,
    set_config: FactorSetConfig | None = None,
    scope: str = "pairwise-pathlet",
) -> PairwisePathletFactorDiscovery:
    """Expose one denoise factor per molecule-pair proposal component.

    The returned factors may share source IDs and therefore are alternatives,
    not a plugin that can be applied all at once.  Exact duplicate observations
    are collapsed globally before molecule pairs are considered.
    """
    set_config = set_config or FactorSetConfig()
    if min(
        set_config.maximum_pair_comparisons,
        set_config.maximum_pairwise_candidate_states,
    ) < 1:
        raise ValueError("pairwise search bounds must be positive")
    molecules, duplicate_audit = collapse_exact_duplicate_families(pairs)
    pair_comparisons = math.comb(len(molecules), 2)
    if pair_comparisons > set_config.maximum_pair_comparisons:
        return PairwisePathletFactorDiscovery((), {
            "status": "resource_bound_exceeded",
            "reason": "pair_comparison_bound_exceeded",
            "pair_comparisons": pair_comparisons,
            "maximum_pair_comparisons": (
                set_config.maximum_pair_comparisons
            ),
            "factor_count": 0,
            "rank_pruning_used": False,
            "reference_candidate_count": 0,
            "duplicates": duplicate_audit,
        })

    factors = []
    candidate_states = 0
    positive_pairs = 0
    for first, second in itertools.combinations(molecules, 2):
        pair_payload = json.dumps(
            sorted((first.pair_id, second.pair_id)), separators=(",", ":")
        ).encode("ascii")
        pair_digest = hashlib.sha256(pair_payload).hexdigest()[:16]
        discovery = discover_quality_aware_pathlet_factors(
            [first, second],
            major_context,
            path_start,
            path_end,
            denoise_config,
            f"{scope}:{pair_digest}",
        )
        candidate_states += discovery.audit["candidate_states"]
        if candidate_states > set_config.maximum_pairwise_candidate_states:
            return PairwisePathletFactorDiscovery((), {
                "status": "resource_bound_exceeded",
                "reason": "pairwise_candidate_state_bound_exceeded",
                "pair_comparisons": pair_comparisons,
                "candidate_states": candidate_states,
                "maximum_pairwise_candidate_states": (
                    set_config.maximum_pairwise_candidate_states
                ),
                "factor_count": 0,
                "rank_pruning_used": False,
                "reference_candidate_count": 0,
                "duplicates": duplicate_audit,
            })
        if discovery.audit["status"] == "resource_bound_exceeded":
            return PairwisePathletFactorDiscovery((), {
                "status": "resource_bound_exceeded",
                "reason": "pairwise_denoise_resource_bound_exceeded",
                "pair_reason": discovery.audit["reason"],
                "pair_comparisons": pair_comparisons,
                "candidate_states": candidate_states,
                "factor_count": 0,
                "rank_pruning_used": False,
                "reference_candidate_count": 0,
                "duplicates": duplicate_audit,
            })
        if discovery.plugin is not None:
            positive_pairs += 1
            factors.extend(discovery.plugin.factors)
            if len(factors) > set_config.maximum_input_factors:
                return PairwisePathletFactorDiscovery((), {
                    "status": "resource_bound_exceeded",
                    "reason": "pairwise_factor_bound_exceeded",
                    "pair_comparisons": pair_comparisons,
                    "candidate_states": candidate_states,
                    "observed_factors": len(factors),
                    "maximum_input_factors": (
                        set_config.maximum_input_factors
                    ),
                    "factor_count": 0,
                    "rank_pruning_used": False,
                    "reference_candidate_count": 0,
                    "duplicates": duplicate_audit,
                })

    ordered = tuple(sorted(factors))
    return PairwisePathletFactorDiscovery(ordered, {
        "status": (
            "pairwise_factors_emitted"
            if ordered else "no_pairwise_pathlet_factor"
        ),
        "reason": None if ordered else "no_molecule_pair_passed_denoise_gates",
        "pair_comparisons": pair_comparisons,
        "positive_molecule_pairs": positive_pairs,
        "candidate_states": candidate_states,
        "factor_count": len(ordered),
        "source_molecule_count": len(molecules),
        "rank_pruning_used": False,
        "reference_candidate_count": 0,
        "duplicates": duplicate_audit,
    })


def discover_independent_overlapping_factor_sets(
    factors: tuple[PathletLikelihoodFactor, ...],
    config: FactorSetConfig | None = None,
    scope: str = "independent-overlap",
) -> FactorSetDiscovery:
    """Enumerate every maximal source-disjoint interval-connected factor set."""
    config = config or FactorSetConfig()
    if min(
        config.minimum_factors_per_set,
        config.maximum_input_factors,
        config.maximum_candidate_subsets,
        config.maximum_factor_sets,
    ) < 1:
        raise ValueError("all factor-set bounds must be positive")
    ordered = tuple(sorted(factors))
    identifiers = [factor.constraint_id for factor in ordered]
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("factor constraint IDs must be unique")
    if len(ordered) > config.maximum_input_factors:
        return FactorSetDiscovery((), {
            "status": "resource_bound_exceeded",
            "reason": "input_factor_bound_exceeded",
            "input_factor_count": len(ordered),
            "maximum_input_factors": config.maximum_input_factors,
            "rank_pruning_used": False,
        })

    minimum = config.minimum_factors_per_set
    subset_count = sum(
        math.comb(len(ordered), size)
        for size in range(minimum, len(ordered) + 1)
    )
    if subset_count > config.maximum_candidate_subsets:
        return FactorSetDiscovery((), {
            "status": "resource_bound_exceeded",
            "reason": "candidate_subset_bound_exceeded",
            "input_factor_count": len(ordered),
            "candidate_subsets": subset_count,
            "maximum_candidate_subsets": config.maximum_candidate_subsets,
            "rank_pruning_used": False,
        })

    valid = []
    for size in range(minimum, len(ordered) + 1):
        for selected in itertools.combinations(ordered, size):
            if _is_source_disjoint(selected) and _is_interval_connected(selected):
                valid.append(selected)
    valid_ids = [frozenset(row.constraint_id for row in selected) for selected in valid]
    maximal = [
        selected
        for selected, selected_ids in zip(valid, valid_ids, strict=True)
        if not any(selected_ids < other_ids for other_ids in valid_ids)
    ]
    if len(maximal) > config.maximum_factor_sets:
        return FactorSetDiscovery((), {
            "status": "resource_bound_exceeded",
            "reason": "factor_set_bound_exceeded",
            "input_factor_count": len(ordered),
            "candidate_subsets": subset_count,
            "valid_factor_sets": len(valid),
            "maximal_factor_sets": len(maximal),
            "maximum_factor_sets": config.maximum_factor_sets,
            "rank_pruning_used": False,
        })

    output = []
    for selected in maximal:
        payload = json.dumps(
            [row.constraint_id for row in selected],
            separators=(",", ":"),
        ).encode("ascii")
        digest = hashlib.sha256(payload).hexdigest()[:16]
        spans = [_factor_span(factor) for factor in selected]
        output.append(IndependentOverlappingFactorSet(
            factor_set_id=f"{scope}:set:{digest}",
            factors=selected,
            source_ids=tuple(sorted(
                source_id
                for factor in selected
                for source_id in factor.source_ids
            )),
            span_start=min(row[0] for row in spans),
            span_end=max(row[1] for row in spans),
        ))
    output.sort(key=lambda row: row.factor_set_id)
    covered = {
        factor.constraint_id for row in output for factor in row.factors
    }
    return FactorSetDiscovery(tuple(output), {
        "status": (
            "factor_sets_emitted" if output else "no_independent_overlap_set"
        ),
        "reason": (
            None if output
            else "no_source_disjoint_interval_connected_subset_met_minimum"
        ),
        "input_factor_count": len(ordered),
        "candidate_subsets": subset_count,
        "valid_factor_sets": len(valid),
        "maximal_factor_sets": len(output),
        "covered_factor_count": len(covered),
        "uncovered_factor_ids": sorted(set(identifiers) - covered),
        "minimum_factors_per_set": minimum,
        "rank_pruning_used": False,
        "reference_candidate_count": 0,
    })
