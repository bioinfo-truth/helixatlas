"""Exact local oracle for threshold-free path-equivalence merging.

The oracle is deliberately small and explicit.  It never builds a global
strain-path Cartesian product.  Path alternatives, inconsistency causes and
sparse long-range relations are solved only inside the connected component of
the local factor graph that the evidence actually touches.

Biological evidence is always soft.  An alternative can disappear only via an
explicit logical conflict (for example, an impossible sphere transition).
Resource limits and ranked truncation are intentionally absent from this
reference implementation; production implementations can later reproduce the
same answers with quotient-state compression and message passing.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import defaultdict
from dataclasses import asdict, dataclass, field


INCONSISTENCY_STATES = (
    "sequencing_error",
    "minor_strain",
    "repeat_ambiguity",
    "library_artifact",
    "missing_path",
    "unresolved",
)
APPLICABILITY_STATES = frozenset({"informative", "neutral", "unresolved"})


def _hash(payload: object) -> str:
    encoded = json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


def _logsumexp(values: list[float]) -> float:
    maximum = max(values)
    return maximum + math.log(sum(math.exp(value - maximum) for value in values))


@dataclass(frozen=True, order=True)
class EvidenceAtom:
    """One non-reusable observation channel from a physical molecule."""

    atom_id: str
    molecule_id: str
    channel: str

    def __post_init__(self) -> None:
        if not self.atom_id or not self.molecule_id or not self.channel:
            raise ValueError("evidence atoms require non-empty identifiers")


@dataclass(frozen=True, order=True)
class BoundarySignature:
    """Future-relevant boundary of one local sphere interval."""

    region_id: str
    start_coordinate: int
    end_coordinate: int
    entrance_node: str
    exit_node: str

    def __post_init__(self) -> None:
        if self.end_coordinate <= self.start_coordinate:
            raise ValueError("local boundaries require a positive interval")
        if not self.region_id or not self.entrance_node or not self.exit_node:
            raise ValueError("local boundaries require region and sphere nodes")


@dataclass(frozen=True, order=True)
class LocalPathAlternative:
    alternative_id: str
    sphere_walk: tuple[str, ...]
    coordinate_labels: tuple[str, ...] = ()
    prior_log_weight: float = 0.0
    source_ids: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if not self.alternative_id or not self.sphere_walk:
            raise ValueError("local alternatives require an id and sphere walk")
        if not math.isfinite(self.prior_log_weight):
            raise ValueError("alternative prior weights must be finite")


@dataclass(frozen=True, order=True)
class LocalEquivalenceComponent:
    component_id: str
    boundary: BoundarySignature
    alternatives: tuple[LocalPathAlternative, ...]

    def __post_init__(self) -> None:
        if not self.component_id or not self.alternatives:
            raise ValueError("local components require an id and alternatives")
        ids = [row.alternative_id for row in self.alternatives]
        if len(ids) != len(set(ids)):
            raise ValueError("alternative ids must be unique within a component")
        for alternative in self.alternatives:
            if alternative.sphere_walk[0] != self.boundary.entrance_node:
                raise ValueError("alternative does not start at the component entrance")
            if alternative.sphere_walk[-1] != self.boundary.exit_node:
                raise ValueError("alternative does not end at the component exit")


@dataclass(frozen=True, order=True)
class LocalInconsistencyEvent:
    event_id: str
    component_id: str
    prior_log_weights: tuple[tuple[str, float], ...] = tuple(
        (state, 0.0) for state in INCONSISTENCY_STATES
    )

    def __post_init__(self) -> None:
        if not self.event_id or not self.component_id:
            raise ValueError("inconsistency events require identifiers")
        states = [state for state, _ in self.prior_log_weights]
        if set(states) != set(INCONSISTENCY_STATES) or len(states) != len(
            INCONSISTENCY_STATES
        ):
            raise ValueError("inconsistency events require every canonical state once")
        if any(not math.isfinite(weight) for _, weight in self.prior_log_weights):
            raise ValueError("inconsistency prior weights must be finite")


@dataclass(frozen=True, order=True)
class AlternativeWeight:
    component_id: str
    alternative_id: str
    log_weight: float

    def __post_init__(self) -> None:
        if not math.isfinite(self.log_weight):
            raise ValueError("biological evidence weights must be finite")


@dataclass(frozen=True, order=True)
class StateWeight:
    event_id: str
    state: str
    log_weight: float

    def __post_init__(self) -> None:
        if self.state not in INCONSISTENCY_STATES:
            raise ValueError(f"unknown inconsistency state {self.state!r}")
        if not math.isfinite(self.log_weight):
            raise ValueError("state evidence weights must be finite")


@dataclass(frozen=True, order=True)
class StateAlternativeCoupling:
    event_id: str
    state: str
    component_id: str
    alternative_id: str
    log_weight: float

    def __post_init__(self) -> None:
        if self.state not in INCONSISTENCY_STATES:
            raise ValueError(f"unknown inconsistency state {self.state!r}")
        if not math.isfinite(self.log_weight):
            raise ValueError("state/path coupling weights must be finite")


@dataclass(frozen=True, order=True)
class SparseCompatibilityRelation:
    """A local sparse factor, typically supplied by paired-link evidence."""

    relation_id: str
    left_component_id: str
    right_component_id: str
    pair_log_weights: tuple[tuple[str, str, float], ...] = ()
    default_log_weight: float = 0.0
    logically_impossible_pairs: tuple[tuple[str, str], ...] = ()
    _pair_log_weight_index: dict[tuple[str, str], float] = field(
        init=False, repr=False, compare=False
    )
    _logically_impossible_pair_index: frozenset[tuple[str, str]] = field(
        init=False, repr=False, compare=False
    )

    def __post_init__(self) -> None:
        if self.left_component_id == self.right_component_id:
            raise ValueError("sparse relations must connect distinct components")
        if not math.isfinite(self.default_log_weight):
            raise ValueError("relation default weights must be finite")
        keys = [(left, right) for left, right, _ in self.pair_log_weights]
        if len(keys) != len(set(keys)):
            raise ValueError("relation alternative pairs must be unique")
        if any(not math.isfinite(weight) for _, _, weight in self.pair_log_weights):
            raise ValueError("relation evidence weights must be finite")
        object.__setattr__(
            self,
            "_pair_log_weight_index",
            {
                (left_id, right_id): weight
                for left_id, right_id, weight in self.pair_log_weights
            },
        )
        object.__setattr__(
            self,
            "_logically_impossible_pair_index",
            frozenset(self.logically_impossible_pairs),
        )

    def score(self, left: str, right: str) -> float:
        return self._pair_log_weight_index.get(
            (left, right), self.default_log_weight
        )

    def is_logically_possible(self, left: str, right: str) -> bool:
        return (left, right) not in self._logically_impossible_pair_index


@dataclass(frozen=True, order=True)
class SparseDisjunctiveFactorTerm:
    """One mutually exclusive interpretation of a local molecule factor."""

    assignments: tuple[tuple[str, str], ...]

    def __post_init__(self) -> None:
        if not self.assignments:
            raise ValueError("disjunctive factor terms require assignments")
        component_ids = [component_id for component_id, _ in self.assignments]
        if len(component_ids) != len(set(component_ids)):
            raise ValueError("a factor term may assign each component only once")
        if any(not component_id or not alternative_id for component_id, alternative_id in self.assignments):
            raise ValueError("factor assignments require non-empty identifiers")
        if self.assignments != tuple(sorted(self.assignments)):
            raise ValueError("factor term assignments must be canonical")

    def compatible(self, selected: dict[str, str]) -> bool:
        return all(
            component_id not in selected or selected[component_id] == alternative_id
            for component_id, alternative_id in self.assignments
        )

    def satisfied(self, selected: dict[str, str]) -> bool:
        return all(selected.get(component_id) == alternative_id for component_id, alternative_id in self.assignments)


@dataclass(frozen=True, order=True)
class SparseDisjunctiveCompatibilityFactor:
    """One bounded opinion that is invariant to equivalent interpretations.

    Terms are alternatives, not additive evidence channels.  A complete local
    assignment receives ``log_weight`` when any term is satisfied, even when
    several terms are satisfied.  This is max/OR quotient semantics.
    """

    factor_id: str
    terms: tuple[SparseDisjunctiveFactorTerm, ...]
    log_weight: float
    default_log_weight: float = 0.0

    def __post_init__(self) -> None:
        if not self.factor_id or not self.terms:
            raise ValueError("disjunctive factors require an id and terms")
        if len(self.terms) != len(set(self.terms)):
            raise ValueError("disjunctive factor terms must be unique")
        if self.terms != tuple(sorted(self.terms)):
            raise ValueError("disjunctive factor terms must be canonical")
        if not math.isfinite(self.log_weight) or not math.isfinite(self.default_log_weight):
            raise ValueError("disjunctive factor weights must be finite")
        if self.log_weight < self.default_log_weight:
            raise ValueError("disjunctive factor match weight must bound its default")

    @property
    def component_ids(self) -> tuple[str, ...]:
        return tuple(sorted({
            component_id
            for term in self.terms
            for component_id, _alternative_id in term.assignments
        }))

    def score(self, selected: dict[str, str]) -> float:
        return (
            self.log_weight
            if any(term.satisfied(selected) for term in self.terms)
            else self.default_log_weight
        )

    def upper_bound(self, selected: dict[str, str]) -> float:
        return (
            self.log_weight
            if any(term.compatible(selected) for term in self.terms)
            else self.default_log_weight
        )


@dataclass(frozen=True, order=True)
class LogicalAlternativeConflict:
    component_id: str
    alternative_id: str
    reason: str

    def __post_init__(self) -> None:
        if not self.reason.startswith("logical:"):
            raise ValueError("candidate elimination requires an explicit logical reason")


@dataclass(frozen=True, order=True)
class LocalRefinementProposal:
    component_id: str
    event_id: str
    alternative: LocalPathAlternative
    reason: str = "unexplained_residual"


@dataclass(frozen=True, order=True)
class LocalEvidenceOpinion:
    opinion_id: str
    plugin_id: str
    applicability: str
    evidence_atoms: tuple[EvidenceAtom, ...] = ()
    alternative_weights: tuple[AlternativeWeight, ...] = ()
    state_weights: tuple[StateWeight, ...] = ()
    state_alternative_couplings: tuple[StateAlternativeCoupling, ...] = ()
    relations: tuple[SparseCompatibilityRelation, ...] = ()
    disjunctive_factors: tuple[SparseDisjunctiveCompatibilityFactor, ...] = ()
    refinements: tuple[LocalRefinementProposal, ...] = ()
    logical_conflicts: tuple[LogicalAlternativeConflict, ...] = ()

    def __post_init__(self) -> None:
        if self.applicability not in APPLICABILITY_STATES:
            raise ValueError(f"unknown plugin applicability {self.applicability!r}")
        payload_count = sum(map(len, (
            self.alternative_weights,
            self.state_weights,
            self.state_alternative_couplings,
            self.relations,
            self.disjunctive_factors,
            self.refinements,
            self.logical_conflicts,
        )))
        if self.applicability != "informative" and payload_count:
            raise ValueError("neutral/unresolved opinions cannot modify local state")


@dataclass(frozen=True)
class LocalAssignment:
    selected_values: tuple[tuple[str, str], ...]
    log_weight: float
    log_posterior: float
    posterior_mass: float


@dataclass(frozen=True)
class LocalInferenceGroup:
    group_id: str
    variable_ids: tuple[str, ...]
    component_ids: tuple[str, ...]
    event_ids: tuple[str, ...]
    assignments: tuple[LocalAssignment, ...]
    log_normalizer: float


@dataclass(frozen=True)
class LocalAlternativePosterior:
    component_id: str
    alternative_id: str
    unary_log_weight: float
    posterior_mass: float
    eliminated: bool
    elimination_reason: str | None


@dataclass(frozen=True)
class LocalStatePosterior:
    event_id: str
    state: str
    posterior_mass: float


@dataclass(frozen=True)
class LocalEquivalenceMergeResult:
    status: str
    reason: str
    components: tuple[LocalEquivalenceComponent, ...]
    groups: tuple[LocalInferenceGroup, ...]
    alternative_posteriors: tuple[LocalAlternativePosterior, ...]
    state_posteriors: tuple[LocalStatePosterior, ...]
    refinements_applied: tuple[LocalRefinementProposal, ...]
    logical_conflicts: tuple[LogicalAlternativeConflict, ...]
    opinion_ids: tuple[str, ...]
    evidence_atom_ids: tuple[str, ...]
    audit: dict
    state_sha256: str = field(init=False)

    def __post_init__(self) -> None:
        payload = {
            "status": self.status,
            "reason": self.reason,
            "components": [asdict(row) for row in self.components],
            "groups": [asdict(row) for row in self.groups],
            "alternative_posteriors": [
                asdict(row) for row in self.alternative_posteriors
            ],
            "state_posteriors": [asdict(row) for row in self.state_posteriors],
            "refinements_applied": [asdict(row) for row in self.refinements_applied],
            "logical_conflicts": [asdict(row) for row in self.logical_conflicts],
            "opinion_ids": self.opinion_ids,
            "evidence_atom_ids": self.evidence_atom_ids,
            "audit": self.audit,
        }
        object.__setattr__(self, "state_sha256", _hash(payload))

    def component_posterior(self, component_id: str) -> dict[str, float]:
        return {
            row.alternative_id: row.posterior_mass
            for row in self.alternative_posteriors
            if row.component_id == component_id and not row.eliminated
        }

    def event_posterior(self, event_id: str) -> dict[str, float]:
        return {
            row.state: row.posterior_mass
            for row in self.state_posteriors
            if row.event_id == event_id
        }

    def to_dict(self) -> dict:
        return {
            "status": self.status,
            "reason": self.reason,
            "components": [asdict(row) for row in self.components],
            "groups": [asdict(row) for row in self.groups],
            "alternative_posteriors": [
                asdict(row) for row in self.alternative_posteriors
            ],
            "state_posteriors": [asdict(row) for row in self.state_posteriors],
            "refinements_applied": [asdict(row) for row in self.refinements_applied],
            "logical_conflicts": [asdict(row) for row in self.logical_conflicts],
            "opinion_ids": list(self.opinion_ids),
            "evidence_atom_ids": list(self.evidence_atom_ids),
            "audit": self.audit,
            "state_sha256": self.state_sha256,
        }


def _validate_unique_ids(rows: tuple, attribute: str, label: str) -> None:
    values = [getattr(row, attribute) for row in rows]
    if len(values) != len(set(values)):
        raise ValueError(f"{label} ids must be unique")


def _canonical_opinions(
    opinions: tuple[LocalEvidenceOpinion, ...],
) -> tuple[LocalEvidenceOpinion, ...]:
    _validate_unique_ids(opinions, "opinion_id", "opinion")
    atom_owner: dict[str, str] = {}
    observation_owner: dict[tuple[str, str], str] = {}
    atom_content: dict[str, EvidenceAtom] = {}
    for opinion in opinions:
        for atom in opinion.evidence_atoms:
            previous = atom_content.get(atom.atom_id)
            if previous is not None and previous != atom:
                raise ValueError(f"evidence atom {atom.atom_id!r} changed content")
            if atom.atom_id in atom_owner:
                raise ValueError(
                    f"evidence atom {atom.atom_id!r} was reused by opinions "
                    f"{atom_owner[atom.atom_id]!r} and {opinion.opinion_id!r}"
                )
            observation_key = (atom.molecule_id, atom.channel)
            if observation_key in observation_owner:
                raise ValueError(
                    "physical observation channel "
                    f"{observation_key!r} was reused by opinions "
                    f"{observation_owner[observation_key]!r} and "
                    f"{opinion.opinion_id!r}"
                )
            atom_content[atom.atom_id] = atom
            atom_owner[atom.atom_id] = opinion.opinion_id
            observation_owner[observation_key] = opinion.opinion_id
    return tuple(sorted(opinions, key=lambda row: row.opinion_id))


def _apply_refinements(
    components: tuple[LocalEquivalenceComponent, ...],
    refinements: tuple[LocalRefinementProposal, ...],
) -> tuple[LocalEquivalenceComponent, ...]:
    by_id = {row.component_id: row for row in components}
    for refinement in refinements:
        component = by_id.get(refinement.component_id)
        if component is None:
            raise ValueError(f"unknown refinement component {refinement.component_id!r}")
        alternatives = {row.alternative_id: row for row in component.alternatives}
        previous = alternatives.get(refinement.alternative.alternative_id)
        if previous is not None and previous != refinement.alternative:
            raise ValueError("refinement reused an alternative id with different content")
        alternatives[refinement.alternative.alternative_id] = refinement.alternative
        by_id[component.component_id] = LocalEquivalenceComponent(
            component.component_id,
            component.boundary,
            tuple(sorted(alternatives.values())),
        )
    return tuple(sorted(by_id.values(), key=lambda row: row.component_id))


def _connected_variable_groups(
    components: tuple[LocalEquivalenceComponent, ...],
    events: tuple[LocalInconsistencyEvent, ...],
    relations: tuple[SparseCompatibilityRelation, ...],
    disjunctive_factors: tuple[SparseDisjunctiveCompatibilityFactor, ...],
    couplings: tuple[StateAlternativeCoupling, ...],
) -> tuple[tuple[str, ...], ...]:
    variables = {
        *(f"component:{row.component_id}" for row in components),
        *(f"event:{row.event_id}" for row in events),
    }
    adjacency = {variable: set() for variable in variables}

    # Coordinate-adjacent sphere intervals form one local resolution component.
    for index, left in enumerate(components):
        for right in components[index + 1 :]:
            touching = (
                left.boundary.region_id == right.boundary.region_id
                and (
                    (
                        left.boundary.end_coordinate == right.boundary.start_coordinate
                        and left.boundary.exit_node == right.boundary.entrance_node
                    )
                    or (
                        right.boundary.end_coordinate == left.boundary.start_coordinate
                        and right.boundary.exit_node == left.boundary.entrance_node
                    )
                )
            )
            if touching:
                first = f"component:{left.component_id}"
                second = f"component:{right.component_id}"
                adjacency[first].add(second)
                adjacency[second].add(first)
    for event in events:
        first = f"component:{event.component_id}"
        second = f"event:{event.event_id}"
        adjacency[first].add(second)
        adjacency[second].add(first)
    for relation in relations:
        first = f"component:{relation.left_component_id}"
        second = f"component:{relation.right_component_id}"
        adjacency[first].add(second)
        adjacency[second].add(first)
    for factor in disjunctive_factors:
        factor_variables = [
            f"component:{component_id}" for component_id in factor.component_ids
        ]
        for first in factor_variables:
            for second in factor_variables:
                if first != second:
                    adjacency[first].add(second)
    for coupling in couplings:
        first = f"component:{coupling.component_id}"
        second = f"event:{coupling.event_id}"
        adjacency[first].add(second)
        adjacency[second].add(first)

    output = []
    remaining = set(variables)
    while remaining:
        seed = min(remaining)
        selected = set()
        stack = [seed]
        while stack:
            variable = stack.pop()
            if variable in selected:
                continue
            selected.add(variable)
            stack.extend(sorted(adjacency[variable] - selected, reverse=True))
        remaining -= selected
        output.append(tuple(sorted(selected)))
    return tuple(sorted(output))


def merge_local_equivalence_opinions(
    components: tuple[LocalEquivalenceComponent, ...],
    events: tuple[LocalInconsistencyEvent, ...] = (),
    opinions: tuple[LocalEvidenceOpinion, ...] = (),
) -> LocalEquivalenceMergeResult:
    """Exactly merge local opinions without biological admission thresholds."""
    components = tuple(sorted(components, key=lambda row: row.component_id))
    events = tuple(sorted(events, key=lambda row: row.event_id))
    _validate_unique_ids(components, "component_id", "component")
    _validate_unique_ids(events, "event_id", "event")
    canonical = _canonical_opinions(tuple(opinions))
    component_ids = {row.component_id for row in components}
    if any(row.component_id not in component_ids for row in events):
        raise ValueError("inconsistency event refers to an unknown component")

    refinements = tuple(sorted(
        (row for opinion in canonical for row in opinion.refinements)
    ))
    components = _apply_refinements(components, refinements)
    component_by_id = {row.component_id: row for row in components}
    alternative_ids = {
        row.component_id: {alternative.alternative_id for alternative in row.alternatives}
        for row in components
    }
    event_by_id = {row.event_id: row for row in events}

    alternative_weights = tuple(
        row for opinion in canonical for row in opinion.alternative_weights
    )
    state_weights = tuple(row for opinion in canonical for row in opinion.state_weights)
    couplings = tuple(
        row for opinion in canonical for row in opinion.state_alternative_couplings
    )
    relations = tuple(sorted(row for opinion in canonical for row in opinion.relations))
    disjunctive_factors = tuple(sorted(
        row for opinion in canonical for row in opinion.disjunctive_factors
    ))
    conflicts = tuple(sorted(
        row for opinion in canonical for row in opinion.logical_conflicts
    ))
    _validate_unique_ids(relations, "relation_id", "relation")
    _validate_unique_ids(disjunctive_factors, "factor_id", "disjunctive factor")

    for row in alternative_weights:
        if row.alternative_id not in alternative_ids.get(row.component_id, set()):
            raise ValueError("alternative opinion refers to an unknown local alternative")
    for row in state_weights:
        if row.event_id not in event_by_id:
            raise ValueError("state opinion refers to an unknown inconsistency event")
    for row in couplings:
        if row.event_id not in event_by_id:
            raise ValueError("coupling refers to an unknown inconsistency event")
        if row.alternative_id not in alternative_ids.get(row.component_id, set()):
            raise ValueError("coupling refers to an unknown local alternative")
    for row in conflicts:
        if row.alternative_id not in alternative_ids.get(row.component_id, set()):
            raise ValueError("logical conflict refers to an unknown local alternative")
    for relation in relations:
        if relation.left_component_id not in component_by_id or relation.right_component_id not in component_by_id:
            raise ValueError("sparse relation refers to an unknown component")
        for left, right, _ in relation.pair_log_weights:
            if left not in alternative_ids[relation.left_component_id] or right not in alternative_ids[relation.right_component_id]:
                raise ValueError("sparse relation refers to an unknown alternative")
        for left, right in relation.logically_impossible_pairs:
            if left not in alternative_ids[relation.left_component_id] or right not in alternative_ids[relation.right_component_id]:
                raise ValueError("logical relation refers to an unknown alternative")
    for factor in disjunctive_factors:
        for term in factor.terms:
            for component_id, alternative_id in term.assignments:
                if alternative_id not in alternative_ids.get(component_id, set()):
                    raise ValueError(
                        "disjunctive factor refers to an unknown local alternative"
                    )

    eliminated = {(row.component_id, row.alternative_id): row.reason for row in conflicts}
    domains: dict[str, tuple[str, ...]] = {}
    for component in components:
        domain = tuple(
            row.alternative_id for row in component.alternatives
            if (component.component_id, row.alternative_id) not in eliminated
        )
        if not domain:
            return LocalEquivalenceMergeResult(
                status="logical_conflict",
                reason="all_local_alternatives_are_logically_impossible",
                components=components,
                groups=(),
                alternative_posteriors=tuple(
                    LocalAlternativePosterior(
                        component.component_id,
                        row.alternative_id,
                        row.prior_log_weight,
                        0.0,
                        True,
                        eliminated.get((component.component_id, row.alternative_id)),
                    )
                    for component in components for row in component.alternatives
                ),
                state_posteriors=(),
                refinements_applied=refinements,
                logical_conflicts=conflicts,
                opinion_ids=tuple(row.opinion_id for row in canonical),
                evidence_atom_ids=tuple(sorted(
                    atom.atom_id for row in canonical for atom in row.evidence_atoms
                )),
                audit={
                    "biological_hard_thresholds_used": False,
                    "global_cartesian_product_materialized": False,
                    "rank_pruning_used": False,
                },
            )
        domains[f"component:{component.component_id}"] = domain
    for event in events:
        domains[f"event:{event.event_id}"] = tuple(INCONSISTENCY_STATES)

    unary: dict[tuple[str, str], float] = defaultdict(float)
    for component in components:
        for alternative in component.alternatives:
            unary[(f"component:{component.component_id}", alternative.alternative_id)] += alternative.prior_log_weight
    for event in events:
        for state, weight in event.prior_log_weights:
            unary[(f"event:{event.event_id}", state)] += weight
    for row in alternative_weights:
        unary[(f"component:{row.component_id}", row.alternative_id)] += row.log_weight
    for row in state_weights:
        unary[(f"event:{row.event_id}", row.state)] += row.log_weight

    coupling_index: dict[tuple[str, str, str, str], float] = defaultdict(float)
    for row in couplings:
        coupling_index[(row.component_id, row.alternative_id, row.event_id, row.state)] += row.log_weight

    variable_groups = _connected_variable_groups(
        components, events, relations, disjunctive_factors, couplings
    )
    inference_groups = []
    marginals: dict[tuple[str, str], float] = defaultdict(float)
    total_assignment_count = 0
    maximum_local_assignment_count = 0
    for variable_ids in variable_groups:
        raw_assignments: list[tuple[tuple[tuple[str, str], ...], float]] = []
        for values in itertools.product(*(domains[variable] for variable in variable_ids)):
            selected = dict(zip(variable_ids, values, strict=True))
            possible = True
            score = sum(unary[(variable, value)] for variable, value in selected.items())
            for relation in relations:
                left_key = f"component:{relation.left_component_id}"
                right_key = f"component:{relation.right_component_id}"
                if left_key not in selected or right_key not in selected:
                    continue
                left = selected[left_key]
                right = selected[right_key]
                if not relation.is_logically_possible(left, right):
                    possible = False
                    break
                score += relation.score(left, right)
            if not possible:
                continue
            raw_selected = {
                variable.removeprefix("component:"): value
                for variable, value in selected.items()
                if variable.startswith("component:")
            }
            for factor in disjunctive_factors:
                if all(
                    f"component:{component_id}" in selected
                    for component_id in factor.component_ids
                ):
                    score += factor.score(raw_selected)
            for (component_id, alternative_id, event_id, state), weight in coupling_index.items():
                if (
                    selected.get(f"component:{component_id}") == alternative_id
                    and selected.get(f"event:{event_id}") == state
                ):
                    score += weight
            raw_assignments.append((tuple(sorted(selected.items())), score))
        if not raw_assignments:
            return LocalEquivalenceMergeResult(
                status="logical_conflict",
                reason="local_relations_have_no_logically_possible_assignment",
                components=components,
                groups=(),
                alternative_posteriors=(),
                state_posteriors=(),
                refinements_applied=refinements,
                logical_conflicts=conflicts,
                opinion_ids=tuple(row.opinion_id for row in canonical),
                evidence_atom_ids=tuple(sorted(
                    atom.atom_id for row in canonical for atom in row.evidence_atoms
                )),
                audit={
                    "biological_hard_thresholds_used": False,
                    "global_cartesian_product_materialized": False,
                    "rank_pruning_used": False,
                },
            )
        normalizer = _logsumexp([score for _, score in raw_assignments])
        assignments = []
        for selected, score in raw_assignments:
            log_posterior = score - normalizer
            mass = math.exp(log_posterior)
            assignments.append(LocalAssignment(selected, score, log_posterior, mass))
            for variable, value in selected:
                marginals[(variable, value)] += mass
        assignments.sort(key=lambda row: row.selected_values)
        component_group_ids = tuple(
            variable.removeprefix("component:") for variable in variable_ids
            if variable.startswith("component:")
        )
        event_group_ids = tuple(
            variable.removeprefix("event:") for variable in variable_ids
            if variable.startswith("event:")
        )
        inference_groups.append(LocalInferenceGroup(
            group_id=_hash(variable_ids)[:16],
            variable_ids=variable_ids,
            component_ids=component_group_ids,
            event_ids=event_group_ids,
            assignments=tuple(assignments),
            log_normalizer=normalizer,
        ))
        total_assignment_count += len(assignments)
        maximum_local_assignment_count = max(maximum_local_assignment_count, len(assignments))

    alternative_posteriors = []
    for component in components:
        for alternative in component.alternatives:
            key = (component.component_id, alternative.alternative_id)
            alternative_posteriors.append(LocalAlternativePosterior(
                component.component_id,
                alternative.alternative_id,
                unary[(f"component:{component.component_id}", alternative.alternative_id)],
                0.0 if key in eliminated else marginals[(f"component:{component.component_id}", alternative.alternative_id)],
                key in eliminated,
                eliminated.get(key),
            ))
    state_posteriors = tuple(
        LocalStatePosterior(
            event.event_id,
            state,
            marginals[(f"event:{event.event_id}", state)],
        )
        for event in events for state in INCONSISTENCY_STATES
    )
    atom_ids = tuple(sorted(atom.atom_id for row in canonical for atom in row.evidence_atoms))
    return LocalEquivalenceMergeResult(
        status="local_equivalence",
        reason="all_biological_explanations_retained_with_local_relative_weights",
        components=components,
        groups=tuple(inference_groups),
        alternative_posteriors=tuple(alternative_posteriors),
        state_posteriors=state_posteriors,
        refinements_applied=refinements,
        logical_conflicts=conflicts,
        opinion_ids=tuple(row.opinion_id for row in canonical),
        evidence_atom_ids=atom_ids,
        audit={
            "biological_hard_thresholds_used": False,
            "global_cartesian_product_materialized": False,
            "rank_pruning_used": False,
            "local_group_count": len(inference_groups),
            "total_materialized_local_assignments": total_assignment_count,
            "maximum_local_assignment_count": maximum_local_assignment_count,
            "component_count": len(components),
            "event_count": len(events),
            "opinion_count": len(canonical),
            "informative_opinion_count": sum(
                row.applicability == "informative" for row in canonical
            ),
            "neutral_opinion_count": sum(
                row.applicability == "neutral" for row in canonical
            ),
            "unresolved_opinion_count": sum(
                row.applicability == "unresolved" for row in canonical
            ),
            "logical_elimination_count": len(eliminated),
            "logical_relation_exclusion_count": sum(
                len(row.logically_impossible_pairs) for row in relations
            ),
            "disjunctive_factor_count": len(disjunctive_factors),
            "disjunctive_factor_term_count": sum(
                len(row.terms) for row in disjunctive_factors
            ),
            "refinement_count": len(refinements),
        },
    )
