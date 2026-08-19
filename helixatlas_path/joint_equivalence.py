"""Bounded exact inference of factorized path-evidence equivalence classes.

The solver never enumerates a strain catalog.  It decomposes soft likelihood
factors by their possibly overlapping path intervals, solves each interacting
component exactly, and retains independent components as an implicit Cartesian
product.  Rank truncation is forbidden: every configured bound returns an
explicit resource-bound abstention.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import defaultdict
from dataclasses import asdict, dataclass, field, replace

import numpy as np

from .path_language import DNA, PathLanguage, PathletLikelihoodFactor


@dataclass(frozen=True)
class JointEquivalenceConfig:
    maximum_factors_per_component: int = 8
    maximum_choice_combinations_per_component: int = 20_000
    maximum_placement_states: int = 100_000
    maximum_retained_states_per_component: int = 20_000
    maximum_hypotheses_per_component: int = 512
    maximum_closed_reference_paths: int = 10_000
    maximum_component_log_weight_drop: float = 2.0
    numerical_tolerance: float = 1e-9


@dataclass(frozen=True)
class JointEquivalenceComponent:
    factor_ids: tuple[str, ...]
    source_ids: tuple[str, ...]
    span_start: int
    span_end: int
    optimal_log_weight: float
    all_null_log_weight: float
    gain_over_all_null: float
    retained_state_count: int
    retained_hypotheses: tuple[dict, ...]
    marginal_allowed_bases: tuple[str, ...]
    retained_null_factor_ids: tuple[str, ...]

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class JointPathEquivalence:
    status: str
    reason: str
    language_membership_sha256: str
    language_state_sha256: str
    components: tuple[JointEquivalenceComponent, ...]
    marginal_allowed_bases: tuple[str, ...]
    optimal_log_weight: float | None
    all_null_log_weight: float | None
    gain_over_all_null: float | None
    exact_sequence: str | None
    factorized_state_count: int | None
    reference_candidate_count: int
    audit: dict
    _language: PathLanguage = field(repr=False, compare=False)
    _optimal_reference_paths: tuple[str, ...] | None = field(
        default=None, repr=False, compare=False
    )
    _maximum_component_log_weight_drop: float = field(
        default=2.0, repr=False, compare=False
    )
    _numerical_tolerance: float = field(default=1e-9, repr=False, compare=False)

    def accepts(self, sequence: str) -> bool:
        """Return whether a sequence belongs to the optimal evidence class."""
        if self.status not in {
            "factorized_path_equivalence",
            "closed_reference_equivalence",
            "uninformative",
        }:
            return False
        if not self._language.accepts(sequence):
            return False
        if self._optimal_reference_paths is not None:
            return sequence in self._optimal_reference_paths
        for component in self.components:
            score = sum(
                _factor_sequence_log_weight(factor, sequence)
                for factor in _component_factors(
                    self._language, component.factor_ids
                )
            )
            if score < (
                component.optimal_log_weight
                - self._maximum_component_log_weight_drop
                - self._numerical_tolerance
            ):
                return False
        return True

    def to_dict(self) -> dict:
        return {
            "status": self.status,
            "reason": self.reason,
            "language_membership_sha256": self.language_membership_sha256,
            "language_state_sha256": self.language_state_sha256,
            "component_count": len(self.components),
            "components": [component.to_dict() for component in self.components],
            "marginal_allowed_bases": list(self.marginal_allowed_bases),
            "optimal_log_weight": self.optimal_log_weight,
            "all_null_log_weight": self.all_null_log_weight,
            "gain_over_all_null": self.gain_over_all_null,
            "exact_sequence": self.exact_sequence,
            "exact_sequence_sha256": (
                hashlib.sha256(self.exact_sequence.encode("ascii")).hexdigest()
                if self.exact_sequence is not None else None
            ),
            "factorized_state_count": self.factorized_state_count,
            "reference_candidate_count": self.reference_candidate_count,
            "audit": self.audit,
        }


@dataclass
class OffsetContractionDiagnostic:
    equivalence: JointPathEquivalence
    audit: dict


def _component_factors(
    language: PathLanguage, factor_ids: tuple[str, ...]
) -> tuple[PathletLikelihoodFactor, ...]:
    selected = set(factor_ids)
    return tuple(
        factor for factor in language.likelihood_factors
        if factor.constraint_id in selected
    )


def _factor_sequence_log_weight(
    factor: PathletLikelihoodFactor, sequence: str
) -> float:
    selected = factor.null_log_weight
    for alternative in factor.alternatives:
        for start in range(alternative.start_min, alternative.start_max + 1):
            value = sum(
                potentials[DNA.index(sequence[start + offset])]
                for offset, potentials in enumerate(
                    alternative.base_log_potentials
                )
            )
            selected = max(selected, value)
    return selected


def _factor_span(factor: PathletLikelihoodFactor) -> tuple[int, int]:
    return (
        min(alternative.start_min for alternative in factor.alternatives),
        max(
            alternative.start_max + len(alternative.base_log_potentials)
            for alternative in factor.alternatives
        ),
    )


def _overlaps(first: tuple[int, int], second: tuple[int, int]) -> bool:
    return first[0] < second[1] and second[0] < first[1]


def _factor_components(
    factors: tuple[PathletLikelihoodFactor, ...]
) -> tuple[tuple[PathletLikelihoodFactor, ...], ...]:
    spans = {factor.constraint_id: _factor_span(factor) for factor in factors}
    adjacency = {factor.constraint_id: set() for factor in factors}
    by_id = {factor.constraint_id: factor for factor in factors}
    for index, first in enumerate(factors):
        for second in factors[index + 1 :]:
            if _overlaps(spans[first.constraint_id], spans[second.constraint_id]):
                adjacency[first.constraint_id].add(second.constraint_id)
                adjacency[second.constraint_id].add(first.constraint_id)
    output = []
    remaining = set(adjacency)
    while remaining:
        seed = min(remaining)
        stack = [seed]
        selected = set()
        while stack:
            factor_id = stack.pop()
            if factor_id in selected:
                continue
            selected.add(factor_id)
            stack.extend(sorted(adjacency[factor_id] - selected, reverse=True))
        remaining -= selected
        output.append(tuple(by_id[factor_id] for factor_id in sorted(selected)))
    return tuple(sorted(output, key=lambda rows: rows[0].constraint_id))


def _ranges(values: list[int]) -> list[list[int]]:
    output = []
    for value in sorted(set(values)):
        if not output or output[-1][1] != value:
            output.append([value, value + 1])
        else:
            output[-1][1] = value + 1
    return output


def _hypotheses(
    factors: tuple[PathletLikelihoodFactor, ...],
    states: list[dict],
) -> tuple[dict, ...]:
    grouped: dict[tuple[int, ...], list[tuple[int | None, ...]]] = defaultdict(list)
    for state in states:
        grouped[state["alternative_indices"]].append(state["starts"])
    output = []
    for alternative_indices, starts in sorted(grouped.items()):
        choices = []
        active = []
        for factor, alternative_index in zip(
            factors, alternative_indices, strict=True
        ):
            if alternative_index < 0:
                choices.append({
                    "factor_id": factor.constraint_id,
                    "mode": "null",
                    "alternative_index": None,
                })
            else:
                choices.append({
                    "factor_id": factor.constraint_id,
                    "mode": "pathlet",
                    "alternative_index": alternative_index,
                })
                active.append(factor.constraint_id)
        row = {
            "factor_choices": choices,
            "retained_placement_count": len(starts),
        }
        if len(active) == 1:
            active_index = next(
                index for index, value in enumerate(alternative_indices)
                if value >= 0
            )
            row["retained_start_ranges"] = {
                active[0]: _ranges([
                    placement[active_index] for placement in starts
                ])
            }
        elif len(active) == 2:
            active_indices = [
                index for index, value in enumerate(alternative_indices)
                if value >= 0
            ]
            relation: dict[int, list[int]] = defaultdict(list)
            for placement in starts:
                relation[placement[active_indices[0]]].append(
                    placement[active_indices[1]]
                )
            rows = []
            for first_start in sorted(relation):
                second_ranges = _ranges(relation[first_start])
                if (
                    rows
                    and rows[-1]["first_start_range"][1] == first_start
                    and rows[-1]["second_start_ranges"] == second_ranges
                ):
                    rows[-1]["first_start_range"][1] = first_start + 1
                else:
                    rows.append({
                        "first_start_range": [first_start, first_start + 1],
                        "second_start_ranges": second_ranges,
                    })
            row["retained_start_relation"] = {
                "factor_ids": active,
                "rows": rows,
            }
        elif active:
            row["retained_start_tuples"] = [
                [value for value in placement] for placement in sorted(starts)
            ]
        output.append(row)
    return tuple(output)


def _represented_state_count(hypotheses: tuple[dict, ...]) -> int:
    """Count exact relation blocks rather than raw offset Cartesian states."""
    count = 0
    for row in hypotheses:
        if "retained_start_relation" in row:
            count += len(row["retained_start_relation"]["rows"])
        elif "retained_start_ranges" in row:
            count += sum(
                len(ranges) for ranges in row["retained_start_ranges"].values()
            )
        elif "retained_start_tuples" in row:
            count += len(row["retained_start_tuples"])
        else:
            count += 1
    return count


def _evaluate_placement(
    factors: tuple[PathletLikelihoodFactor, ...],
    alternative_indices: tuple[int, ...],
    starts: tuple[int | None, ...],
    allowed_bases: tuple[str, ...],
    span_start: int,
    span_end: int,
    base_allowance: float,
    include_winners: bool,
) -> tuple[float, tuple[str, ...] | None]:
    potentials = [
        [0.0, 0.0, 0.0, 0.0]
        for _ in range(span_end - span_start)
    ]
    score = 0.0
    for factor, alternative_index, start in zip(
        factors, alternative_indices, starts, strict=True
    ):
        if alternative_index < 0:
            score += factor.null_log_weight
            continue
        alternative = factor.alternatives[alternative_index]
        for offset, values in enumerate(alternative.base_log_potentials):
            target = potentials[start + offset - span_start]
            for base_index, value in enumerate(values):
                target[base_index] += value
    winners = []
    for position, values in enumerate(potentials, span_start):
        selected = [DNA.index(base) for base in allowed_bases[position]]
        maximum = max(values[index] for index in selected)
        score += maximum
        if include_winners:
            winners.append("".join(
                DNA[index] for index in selected
                if maximum - values[index] <= base_allowance
            ))
    return score, tuple(winners) if include_winners else None


def _factor_states(
    factor: PathletLikelihoodFactor,
    span_start: int,
    span_end: int,
) -> tuple[list[tuple[int, int | None]], np.ndarray, np.ndarray]:
    """Materialize all states of one factor for vectorized pair inference."""
    identities: list[tuple[int, int | None]] = [(-1, None)]
    for alternative_index, alternative in enumerate(factor.alternatives):
        identities.extend(
            (alternative_index, start)
            for start in range(alternative.start_min, alternative.start_max + 1)
        )
    potentials = np.zeros(
        (len(identities), span_end - span_start, len(DNA)), dtype=np.float64
    )
    scalar = np.zeros(len(identities), dtype=np.float64)
    scalar[0] = factor.null_log_weight
    for state_index, (alternative_index, start) in enumerate(identities[1:], 1):
        alternative = factor.alternatives[alternative_index]
        values = np.asarray(alternative.base_log_potentials, dtype=np.float64)
        offset = start - span_start
        potentials[state_index, offset : offset + len(values), :] = values
    return identities, potentials, scalar


def _solve_two_factor_component(
    factors: tuple[PathletLikelihoodFactor, PathletLikelihoodFactor],
    allowed_bases: tuple[str, ...],
    config: JointEquivalenceConfig,
    state_budget: list[int],
) -> tuple[JointEquivalenceComponent | None, dict | None]:
    """Solve a two-factor component exactly with shared vectorized scoring.

    Pair-witness unions repeatedly solve two-factor components.  The generic
    solver rebuilds a Python potential matrix for every placement pair; this
    implementation scores the same Cartesian product position-wise in NumPy.
    It preserves every state and the identical log-weight-drop equivalence.
    """
    choice_combinations = math.prod(
        1 + len(factor.alternatives) for factor in factors
    )
    if choice_combinations > config.maximum_choice_combinations_per_component:
        return None, {
            "reason": "component_choice_bound_exceeded",
            "observed": choice_combinations,
            "maximum": config.maximum_choice_combinations_per_component,
        }
    spans = [_factor_span(factor) for factor in factors]
    span_start = min(row[0] for row in spans)
    span_end = max(row[1] for row in spans)
    first_ids, first_potentials, first_scalar = _factor_states(
        factors[0], span_start, span_end
    )
    second_ids, second_potentials, second_scalar = _factor_states(
        factors[1], span_start, span_end
    )
    placement_count = len(first_ids) * len(second_ids)
    if state_budget[0] + placement_count > config.maximum_placement_states:
        return None, {
            "reason": "placement_state_bound_exceeded",
            "observed": state_budget[0] + placement_count,
            "maximum": config.maximum_placement_states,
        }
    state_budget[0] += placement_count
    scores = first_scalar[:, None] + second_scalar[None, :]
    for offset, bases in enumerate(allowed_bases[span_start:span_end]):
        indices = [DNA.index(base) for base in bases]
        scores += np.max(
            first_potentials[:, None, offset, indices]
            + second_potentials[None, :, offset, indices],
            axis=2,
        )
    best = float(np.max(scores))
    threshold = (
        best
        - config.maximum_component_log_weight_drop
        - config.numerical_tolerance
    )
    retained_indices = np.argwhere(scores >= threshold)
    retained = []
    retained_first = []
    retained_second = []
    allowances = []
    for first_index, second_index in retained_indices:
        first_identity = first_ids[int(first_index)]
        second_identity = second_ids[int(second_index)]
        score = float(scores[int(first_index), int(second_index)])
        retained.append({
            "score": score,
            "alternative_indices": (first_identity[0], second_identity[0]),
            "starts": (first_identity[1], second_identity[1]),
        })
        retained_first.append(int(first_index))
        retained_second.append(int(second_index))
        allowances.append(max(
            0.0,
            config.maximum_component_log_weight_drop - (best - score),
        ) + config.numerical_tolerance)
    hypotheses = _hypotheses(factors, retained)
    represented_states = _represented_state_count(hypotheses)
    if represented_states > config.maximum_retained_states_per_component:
        return None, {
            "reason": "retained_state_bound_exceeded",
            "observed": represented_states,
            "raw_retained_placements": len(retained_indices),
            "maximum": config.maximum_retained_states_per_component,
        }
    if len(hypotheses) > config.maximum_hypotheses_per_component:
        return None, {
            "reason": "hypothesis_bound_exceeded",
            "observed": len(hypotheses),
            "maximum": config.maximum_hypotheses_per_component,
        }
    first_index_array = np.asarray(retained_first, dtype=np.int64)
    second_index_array = np.asarray(retained_second, dtype=np.int64)
    allowance_array = np.asarray(allowances, dtype=np.float64)
    marginal = []
    for offset, allowed in enumerate(allowed_bases[span_start:span_end]):
        indices = np.asarray([DNA.index(base) for base in allowed], dtype=np.int64)
        combined = (
            first_potentials[first_index_array, offset, :]
            + second_potentials[second_index_array, offset, :]
        )
        best_allowed = np.max(combined[:, indices], axis=1)
        observed = []
        for base in DNA:
            base_index = DNA.index(base)
            if base in allowed and np.any(
                best_allowed - combined[:, base_index]
                <= allowance_array
            ):
                observed.append(base)
        marginal.append("".join(observed))
    null_ids = {
        factor.constraint_id
        for factor_index, factor in enumerate(factors)
        if any(
            state["alternative_indices"][factor_index] < 0
            for state in retained
        )
    }
    all_null = sum(factor.null_log_weight for factor in factors)
    return JointEquivalenceComponent(
        factor_ids=tuple(factor.constraint_id for factor in factors),
        source_ids=tuple(sorted({
            source for factor in factors for source in factor.source_ids
        })),
        span_start=span_start,
        span_end=span_end,
        optimal_log_weight=best,
        all_null_log_weight=all_null,
        gain_over_all_null=best - all_null,
        retained_state_count=represented_states,
        retained_hypotheses=hypotheses,
        marginal_allowed_bases=tuple(marginal),
        retained_null_factor_ids=tuple(sorted(null_ids)),
    ), None


def _solve_component(
    factors: tuple[PathletLikelihoodFactor, ...],
    allowed_bases: tuple[str, ...],
    config: JointEquivalenceConfig,
    state_budget: list[int],
) -> tuple[JointEquivalenceComponent | None, dict | None]:
    if len(factors) > config.maximum_factors_per_component:
        return None, {
            "reason": "component_factor_bound_exceeded",
            "observed": len(factors),
            "maximum": config.maximum_factors_per_component,
        }
    if len(factors) == 2:
        return _solve_two_factor_component(
            factors, allowed_bases, config, state_budget
        )
    spans = [_factor_span(factor) for factor in factors]
    span_start = min(row[0] for row in spans)
    span_end = max(row[1] for row in spans)
    choices = [
        tuple([-1, *range(len(factor.alternatives))]) for factor in factors
    ]
    choice_combinations = math.prod(len(row) for row in choices)
    if choice_combinations > config.maximum_choice_combinations_per_component:
        return None, {
            "reason": "component_choice_bound_exceeded",
            "observed": choice_combinations,
            "maximum": config.maximum_choice_combinations_per_component,
        }

    best = -math.inf
    scored_states: list[dict] = []
    for alternative_indices in itertools.product(*choices):
        start_options = []
        for factor, alternative_index in zip(
            factors, alternative_indices, strict=True
        ):
            if alternative_index < 0:
                start_options.append((None,))
            else:
                alternative = factor.alternatives[alternative_index]
                start_options.append(tuple(range(
                    alternative.start_min, alternative.start_max + 1
                )))
        placement_count = math.prod(len(row) for row in start_options)
        if state_budget[0] + placement_count > config.maximum_placement_states:
            return None, {
                "reason": "placement_state_bound_exceeded",
                "observed": state_budget[0] + placement_count,
                "maximum": config.maximum_placement_states,
            }
        state_budget[0] += placement_count
        for starts in itertools.product(*start_options):
            score, _ = _evaluate_placement(
                factors,
                tuple(alternative_indices),
                tuple(starts),
                allowed_bases,
                span_start,
                span_end,
                config.numerical_tolerance,
                False,
            )
            scored_states.append({
                "score": score,
                "alternative_indices": tuple(alternative_indices),
                "starts": tuple(starts),
            })
            best = max(best, score)
    retained = [
        row for row in scored_states
        if row["score"] >= (
            best
            - config.maximum_component_log_weight_drop
            - config.numerical_tolerance
        )
    ]
    if len(retained) > config.maximum_retained_states_per_component:
        return None, {
            "reason": "retained_state_bound_exceeded",
            "observed": len(retained),
            "maximum": config.maximum_retained_states_per_component,
        }
    for state in retained:
        allowance = max(
            0.0,
            config.maximum_component_log_weight_drop - (best - state["score"]),
        ) + config.numerical_tolerance
        _, winners = _evaluate_placement(
            factors,
            state["alternative_indices"],
            state["starts"],
            allowed_bases,
            span_start,
            span_end,
            allowance,
            True,
        )
        state["winners"] = winners
    hypotheses = _hypotheses(factors, retained)
    if len(hypotheses) > config.maximum_hypotheses_per_component:
        return None, {
            "reason": "hypothesis_bound_exceeded",
            "observed": len(hypotheses),
            "maximum": config.maximum_hypotheses_per_component,
        }
    marginal = []
    for offset in range(span_end - span_start):
        observed = set()
        for state in retained:
            observed.update(state["winners"][offset])
        marginal.append("".join(base for base in DNA if base in observed))
    null_ids = set()
    for factor_index, factor in enumerate(factors):
        if any(
            state["alternative_indices"][factor_index] < 0
            for state in retained
        ):
            null_ids.add(factor.constraint_id)
    all_null = sum(factor.null_log_weight for factor in factors)
    component = JointEquivalenceComponent(
        factor_ids=tuple(factor.constraint_id for factor in factors),
        source_ids=tuple(sorted({
            source for factor in factors for source in factor.source_ids
        })),
        span_start=span_start,
        span_end=span_end,
        optimal_log_weight=best,
        all_null_log_weight=all_null,
        gain_over_all_null=best - all_null,
        retained_state_count=len(retained),
        retained_hypotheses=hypotheses,
        marginal_allowed_bases=tuple(marginal),
        retained_null_factor_ids=tuple(sorted(null_ids)),
    )
    return component, None


def _result(
    language: PathLanguage,
    status: str,
    reason: str,
    config: JointEquivalenceConfig,
    *,
    components: tuple[JointEquivalenceComponent, ...] = (),
    marginal_allowed_bases: tuple[str, ...] | None = None,
    optimal_log_weight: float | None = None,
    all_null_log_weight: float | None = None,
    factorized_state_count: int | None = None,
    audit: dict | None = None,
    optimal_reference_paths: tuple[str, ...] | None = None,
) -> JointPathEquivalence:
    marginal = marginal_allowed_bases or language.allowed_bases
    exact = (
        "".join(marginal)
        if all(len(values) == 1 for values in marginal)
        else None
    )
    return JointPathEquivalence(
        status=status,
        reason=reason,
        language_membership_sha256=language.membership_sha256,
        language_state_sha256=language.state_sha256,
        components=components,
        marginal_allowed_bases=marginal,
        optimal_log_weight=optimal_log_weight,
        all_null_log_weight=all_null_log_weight,
        gain_over_all_null=(
            optimal_log_weight - all_null_log_weight
            if optimal_log_weight is not None and all_null_log_weight is not None
            else None
        ),
        exact_sequence=exact,
        factorized_state_count=factorized_state_count,
        reference_candidate_count=language.reference_candidate_count,
        audit=audit or {},
        _language=language,
        _optimal_reference_paths=optimal_reference_paths,
        _maximum_component_log_weight_drop=(
            config.maximum_component_log_weight_drop
        ),
        _numerical_tolerance=config.numerical_tolerance,
    )


def infer_joint_path_equivalence(
    language: PathLanguage,
    config: JointEquivalenceConfig | None = None,
) -> JointPathEquivalence:
    """Infer an exact bounded soft-optimal equivalence without hardening it."""
    config = config or JointEquivalenceConfig()
    bounds = (
        config.maximum_factors_per_component,
        config.maximum_choice_combinations_per_component,
        config.maximum_placement_states,
        config.maximum_retained_states_per_component,
        config.maximum_hypotheses_per_component,
        config.maximum_closed_reference_paths,
    )
    if min(bounds) < 1:
        raise ValueError("all joint-equivalence bounds must be positive")
    if min(
        config.maximum_component_log_weight_drop,
        config.numerical_tolerance,
    ) < 0.0:
        raise ValueError("joint-equivalence tolerances must be non-negative")
    if language.is_empty:
        return _result(
            language, "empty", "hard_path_language_is_empty", config,
            audit={"conflict_constraint_ids": list(
                language.conflict_constraint_ids
            )},
        )

    source_owner = {}
    repeated_sources = set()
    for factor in sorted(language.likelihood_factors):
        if len(set(factor.source_ids)) != len(factor.source_ids):
            repeated_sources.update(
                source_id for source_id in factor.source_ids
                if factor.source_ids.count(source_id) > 1
            )
        for source_id in factor.source_ids:
            owner = source_owner.get(source_id)
            if owner is not None and owner != factor.constraint_id:
                repeated_sources.add(source_id)
            source_owner[source_id] = factor.constraint_id
    if repeated_sources:
        return _result(
            language,
            "invalid_evidence_graph",
            "source_molecule_reused_across_independent_factors",
            config,
            audit={"repeated_source_ids": sorted(repeated_sources)},
        )

    references = language.admissible_reference_paths
    if references is not None:
        if len(references) > config.maximum_closed_reference_paths:
            return _result(
                language, "resource_bound_exceeded",
                "closed_reference_path_bound_exceeded", config,
                audit={
                    "observed": len(references),
                    "maximum": config.maximum_closed_reference_paths,
                },
            )
        scores = [(language.sequence_log_weight(path), path) for path in references]
        optimum = max(score for score, _ in scores)
        selected = tuple(sorted(
            path for score, path in scores
            if score >= (
                optimum
                - config.maximum_component_log_weight_drop
                - config.numerical_tolerance
            )
        ))
        marginal = tuple(
            "".join(base for base in DNA if any(
                path[position] == base for path in selected
            ))
            for position in range(language.path_length)
        )
        return _result(
            language,
            "closed_reference_equivalence",
            "closed_reference_paths_scored_exactly",
            config,
            marginal_allowed_bases=marginal,
            optimal_log_weight=optimum,
            all_null_log_weight=(
                sum(term.log_weight for term in language.soft_terms)
                + sum(
                    factor.null_log_weight
                    for factor in language.likelihood_factors
                )
            ),
            factorized_state_count=len(selected),
            audit={
                "optimal_reference_path_count": len(selected),
                "optimal_reference_path_sha256": [
                    hashlib.sha256(path.encode("ascii")).hexdigest()
                    for path in selected
                ],
            },
            optimal_reference_paths=selected,
        )

    factors = tuple(sorted(language.likelihood_factors))
    if not factors:
        return _result(
            language,
            "uninformative",
            "no_pathlet_likelihood_factors",
            config,
            optimal_log_weight=sum(
                term.log_weight for term in language.soft_terms
            ),
            all_null_log_weight=sum(
                term.log_weight for term in language.soft_terms
            ),
            factorized_state_count=1,
            audit={
                "factor_count": 0,
                "hard_membership_preserved": True,
            },
        )

    state_budget = [0]
    components = []
    for factors_in_component in _factor_components(factors):
        component, failure = _solve_component(
            factors_in_component, language.allowed_bases, config, state_budget
        )
        if failure is not None:
            return _result(
                language,
                "resource_bound_exceeded",
                failure["reason"],
                config,
                audit={
                    **failure,
                    "placement_states_examined": state_budget[0],
                    "rank_pruning_used": False,
                },
            )
        components.append(component)
    marginal = list(language.allowed_bases)
    for component in components:
        for offset, values in enumerate(component.marginal_allowed_bases):
            marginal[component.span_start + offset] = values
    scalar = sum(term.log_weight for term in language.soft_terms)
    optimum = scalar + sum(row.optimal_log_weight for row in components)
    all_null = scalar + sum(row.all_null_log_weight for row in components)
    state_count = math.prod(row.retained_state_count for row in components)
    payload = {
        "language_state_sha256": language.state_sha256,
        "component_ids": [list(row.factor_ids) for row in components],
        "optimal_log_weight": optimum,
        "all_null_log_weight": all_null,
        "marginal_allowed_bases": marginal,
    }
    equivalence_sha256 = hashlib.sha256(json.dumps(
        payload, sort_keys=True, separators=(",", ":")
    ).encode("ascii")).hexdigest()
    return _result(
        language,
        "factorized_path_equivalence",
        "all_interacting_factor_components_solved_exactly",
        config,
        components=tuple(components),
        marginal_allowed_bases=tuple(marginal),
        optimal_log_weight=optimum,
        all_null_log_weight=all_null,
        factorized_state_count=state_count,
        audit={
            "factor_count": len(factors),
            "component_count": len(components),
            "placement_states_examined": state_budget[0],
            "rank_pruning_used": False,
            "source_molecule_count": len(source_owner),
            "equivalence_sha256": equivalence_sha256,
            "hard_membership_preserved": True,
        },
    )


def measure_offset_contraction(
    language: PathLanguage,
    config: JointEquivalenceConfig | None = None,
) -> OffsetContractionDiagnostic:
    """Compare joint retained states with source-isolated factor products.

    The diagnostic does not alter the language or select a representative path.
    A ratio below one means overlap compatibility contracted the independent
    Cartesian product; a ratio above one means joint conflict introduced extra
    null/error explanations.
    """
    config = config or JointEquivalenceConfig()
    joint = infer_joint_path_equivalence(language, config)
    if joint.status != "factorized_path_equivalence":
        return OffsetContractionDiagnostic(joint, {
            "status": "not_measurable",
            "reason": f"joint_inference_{joint.status}",
            "rank_pruning_used": False,
        })

    standalone = {}
    factor_rows = []
    for factor in sorted(language.likelihood_factors):
        isolated_language = replace(
            language,
            likelihood_factors=(factor,),
        )
        isolated = infer_joint_path_equivalence(isolated_language, config)
        if isolated.status != "factorized_path_equivalence":
            return OffsetContractionDiagnostic(joint, {
                "status": "not_measurable",
                "reason": f"isolated_factor_{isolated.status}",
                "factor_id": factor.constraint_id,
                "rank_pruning_used": False,
            })
        standalone[factor.constraint_id] = isolated.factorized_state_count
        factor_rows.append({
            "factor_id": factor.constraint_id,
            "source_ids": list(factor.source_ids),
            "standalone_retained_states": isolated.factorized_state_count,
            "possible_interval": list(_factor_span(factor)),
        })

    component_rows = []
    for component in joint.components:
        product = math.prod(standalone[factor_id] for factor_id in component.factor_ids)
        retained = component.retained_state_count
        component_rows.append({
            "factor_ids": list(component.factor_ids),
            "span": [component.span_start, component.span_end],
            "standalone_state_product": product,
            "joint_retained_states": retained,
            "joint_to_standalone_ratio": retained / product,
            "states_removed_by_joint_compatibility": product - retained,
            "contracted": retained < product,
            "expanded_by_conflict": retained > product,
            "retained_null_factor_ids": list(
                component.retained_null_factor_ids
            ),
        })
    standalone_product = math.prod(standalone.values())
    joint_states = joint.factorized_state_count
    return OffsetContractionDiagnostic(joint, {
        "status": "measured",
        "reason": "joint_vs_source_isolated_factor_state_product",
        "factor_count": len(factor_rows),
        "component_count": len(component_rows),
        "standalone_state_product": standalone_product,
        "joint_factorized_states": joint_states,
        "joint_to_standalone_ratio": joint_states / standalone_product,
        "states_removed_by_joint_compatibility": (
            standalone_product - joint_states
        ),
        "contracted": joint_states < standalone_product,
        "expanded_by_conflict": joint_states > standalone_product,
        "factors": factor_rows,
        "components": component_rows,
        "rank_pruning_used": False,
        "language_membership_unchanged": (
            language.membership_sha256 == joint.language_membership_sha256
        ),
        "language_state_unchanged": (
            language.state_sha256 == joint.language_state_sha256
        ),
    })
