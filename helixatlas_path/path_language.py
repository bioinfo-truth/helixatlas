"""Immutable path languages and auditable evidence-constraint plugins.

The language, rather than a ranked candidate, is the primary inference state.
Hard constraints intersect membership; soft/open-world evidence changes the
state and provenance without deleting paths.  Canonical hashes exclude plugin
application order so commutative hard evidence can be scheduled by cost.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from dataclasses import asdict, dataclass, replace
from typing import Protocol


DNA = "ACGT"


def _bases(values: str) -> str:
    selected = set(values)
    if selected - set(DNA):
        raise ValueError("base constraints must contain only A/C/G/T")
    return "".join(base for base in DNA if base in selected)


def _hash(payload: object) -> str:
    encoded = json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


def _merge_constraints(existing, *added):
    by_id = {row.constraint_id: row for row in existing}
    for row in added:
        previous = by_id.get(row.constraint_id)
        if previous is not None and previous != row:
            raise ValueError(
                f"constraint id {row.constraint_id!r} was reused with different content"
            )
        by_id[row.constraint_id] = row
    return tuple(sorted(by_id.values()))


def _intervals(mask: list[bool]) -> list[list[int]]:
    output: list[list[int]] = []
    for position, selected in enumerate(mask):
        if not selected:
            continue
        if not output or output[-1][1] != position:
            output.append([position, position + 1])
        else:
            output[-1][1] = position + 1
    return output


def _fixed_segments(allowed: tuple[str, ...]) -> list[dict]:
    output = []
    start = None
    sequence: list[str] = []
    for position, bases in enumerate((*allowed, "")):
        if len(bases) == 1:
            if start is None:
                start = position
            sequence.append(bases)
        elif start is not None:
            output.append({
                "start": start,
                "end": position,
                "sequence": "".join(sequence),
            })
            start = None
            sequence = []
    return output


@dataclass(frozen=True, order=True)
class BaseSetConstraint:
    constraint_id: str
    allowed_bases: tuple[str, ...]
    source_type: str = "base_evidence"


@dataclass(frozen=True, order=True)
class OrderedPathletConstraint:
    constraint_id: str
    source_id: str
    start: int
    sequence: str
    source_type: str = "short_read"
    hard_bases: bool = False


@dataclass(frozen=True, order=True)
class FragmentIntervalConstraint:
    constraint_id: str
    pair_id: str
    left_start: int
    right_start: int
    unsequenced_start: int
    unsequenced_end: int
    insert_z: float
    source_type: str = "paired_fragment"


@dataclass(frozen=True, order=True)
class ReferencePathConstraint:
    constraint_id: str
    mode: str
    paths: tuple[str, ...]


@dataclass(frozen=True, order=True)
class SoftEvidenceTerm:
    constraint_id: str
    family: str
    log_weight: float
    payload_sha256: str


@dataclass(frozen=True, order=True)
class PathletPotential:
    """One positioned latent-pathlet explanation inside a soft factor.

    Potentials are ordered A/C/G/T log weights normalized so the best base at
    each position has weight zero.  Start bounds are inclusive.  They describe
    relative evidence only and never change language membership.
    """

    start_min: int
    start_max: int
    base_log_potentials: tuple[tuple[float, float, float, float], ...]
    log_bayes_vs_major: float
    base_event_count: int
    maximum_cycle_window_fraction: float
    consensus_sha256: str


@dataclass(frozen=True, order=True)
class PathletLikelihoodFactor:
    constraint_id: str
    source_ids: tuple[str, ...]
    alternatives: tuple[PathletPotential, ...]
    null_log_weight: float
    family: str = "quality_aware_pathlet_denoise"
    payload_sha256: str = ""


@dataclass(frozen=True)
class PluginApplication:
    plugin_id: str
    plugin_kind: str
    before_membership_sha256: str
    after_membership_sha256: str
    before_state_sha256: str
    after_state_sha256: str
    membership_changed: bool
    state_changed: bool
    empty_after: bool


@dataclass(frozen=True)
class PathLanguage:
    """A canonical, lazily materialized equal-length path language."""

    path_length: int
    entrance_anchor_bases: int = 0
    exit_anchor_bases: int = 0
    base_constraints: tuple[BaseSetConstraint, ...] = ()
    pathlet_constraints: tuple[OrderedPathletConstraint, ...] = ()
    fragment_constraints: tuple[FragmentIntervalConstraint, ...] = ()
    reference_constraints: tuple[ReferencePathConstraint, ...] = ()
    soft_terms: tuple[SoftEvidenceTerm, ...] = ()
    likelihood_factors: tuple[PathletLikelihoodFactor, ...] = ()
    provenance: tuple[PluginApplication, ...] = ()

    def __post_init__(self) -> None:
        if self.path_length < 1:
            raise ValueError("path length must be positive")
        if self.entrance_anchor_bases < 0 or self.exit_anchor_bases < 0:
            raise ValueError("anchor lengths must be non-negative")
        if self.entrance_anchor_bases + self.exit_anchor_bases > self.path_length:
            raise ValueError("entrance and exit anchors overlap")
        for row in self.base_constraints:
            if len(row.allowed_bases) != self.path_length:
                raise ValueError("base constraint length differs from path length")
            for values in row.allowed_bases:
                _bases(values)
        for row in self.pathlet_constraints:
            if row.start < 0 or row.start + len(row.sequence) > self.path_length:
                raise ValueError("pathlet lies outside the path language")
            if set(row.sequence) - set(DNA):
                raise ValueError("pathlets must contain only A/C/G/T")
        for row in self.reference_constraints:
            if row.mode not in {"open_world", "closed_world"}:
                raise ValueError("reference mode must be open_world or closed_world")
            if any(
                len(path) != self.path_length or set(path) - set(DNA)
                for path in row.paths
            ):
                raise ValueError("reference paths must match the language length")
        for factor in self.likelihood_factors:
            if not factor.alternatives:
                raise ValueError("pathlet likelihood factors need alternatives")
            if not math.isfinite(factor.null_log_weight):
                raise ValueError("factor null log weight must be finite")
            for alternative in factor.alternatives:
                length = len(alternative.base_log_potentials)
                if length < 1:
                    raise ValueError("pathlet potentials cannot be empty")
                if (
                    alternative.start_min < 0
                    or alternative.start_max < alternative.start_min
                    or alternative.start_max + length > self.path_length
                ):
                    raise ValueError("pathlet potential lies outside the language")
                if not math.isfinite(alternative.log_bayes_vs_major):
                    raise ValueError("pathlet Bayes evidence must be finite")
                if not 0.0 <= alternative.maximum_cycle_window_fraction <= 1.0:
                    raise ValueError("cycle-window fraction must lie in [0, 1]")
                for values in alternative.base_log_potentials:
                    if len(values) != 4 or any(not math.isfinite(v) for v in values):
                        raise ValueError("base potentials must be four finite values")

    @classmethod
    def unconstrained(
        cls,
        path_length: int,
        entrance_anchor_bases: int = 0,
        exit_anchor_bases: int = 0,
    ) -> "PathLanguage":
        return cls(
            path_length=path_length,
            entrance_anchor_bases=entrance_anchor_bases,
            exit_anchor_bases=exit_anchor_bases,
        )

    def _base_membership(self) -> tuple[str, ...]:
        allowed = [set(DNA) for _ in range(self.path_length)]
        for constraint in self.base_constraints:
            for position, values in enumerate(constraint.allowed_bases):
                allowed[position] &= set(values)
        for pathlet in self.pathlet_constraints:
            if not pathlet.hard_bases:
                continue
            for offset, base in enumerate(pathlet.sequence):
                allowed[pathlet.start + offset] &= {base}
        return tuple("".join(base for base in DNA if base in values) for values in allowed)

    def _closed_reference_paths(
        self, allowed: tuple[str, ...]
    ) -> tuple[str, ...] | None:
        closed = [
            set(row.paths) for row in self.reference_constraints
            if row.mode == "closed_world"
        ]
        if not closed:
            return None
        selected = set.intersection(*closed) if len(closed) > 1 else closed[0]
        selected = {
            path for path in selected
            if all(base in values for base, values in zip(path, allowed, strict=True))
        }
        return tuple(sorted(selected))

    @property
    def allowed_bases(self) -> tuple[str, ...]:
        allowed = self._base_membership()
        references = self._closed_reference_paths(allowed)
        if not references:
            return allowed
        return tuple(
            "".join(base for base in DNA if any(path[position] == base for path in references))
            for position in range(self.path_length)
        )

    @property
    def admissible_reference_paths(self) -> tuple[str, ...] | None:
        return self._closed_reference_paths(self._base_membership())

    @property
    def is_empty(self) -> bool:
        allowed = self._base_membership()
        if any(not values for values in allowed):
            return True
        references = self._closed_reference_paths(allowed)
        return references == ()

    @property
    def conflict_constraint_ids(self) -> tuple[str, ...]:
        if not self.is_empty:
            return ()
        allowed = [set(DNA) for _ in range(self.path_length)]
        involved: set[str] = set()
        for constraint in self.base_constraints:
            for position, values in enumerate(constraint.allowed_bases):
                before = set(allowed[position])
                allowed[position] &= set(values)
                if before != allowed[position]:
                    involved.add(constraint.constraint_id)
        for pathlet in self.pathlet_constraints:
            if not pathlet.hard_bases:
                continue
            for offset, base in enumerate(pathlet.sequence):
                position = pathlet.start + offset
                before = set(allowed[position])
                allowed[position] &= {base}
                if before != allowed[position]:
                    involved.add(pathlet.constraint_id)
        if not any(not values for values in allowed):
            involved.update(
                row.constraint_id for row in self.reference_constraints
                if row.mode == "closed_world"
            )
            involved.update(row.constraint_id for row in self.base_constraints)
            involved.update(
                row.constraint_id for row in self.pathlet_constraints if row.hard_bases
            )
        return tuple(sorted(involved))

    def _membership_payload(self) -> dict:
        return {
            "path_length": self.path_length,
            "entrance_anchor_bases": self.entrance_anchor_bases,
            "exit_anchor_bases": self.exit_anchor_bases,
            "allowed_bases": self.allowed_bases,
            "admissible_reference_paths": self.admissible_reference_paths,
            "ordered_pathlets": [
                asdict(row) for row in self.pathlet_constraints
            ],
            "fragment_intervals": [
                asdict(row) for row in self.fragment_constraints
            ],
            "empty": self.is_empty,
        }

    @property
    def membership_sha256(self) -> str:
        return _hash(self._membership_payload())

    @property
    def state_sha256(self) -> str:
        return _hash({
            "membership": self._membership_payload(),
            "reference_constraints": [
                asdict(row) for row in self.reference_constraints
            ],
            "soft_terms": [asdict(row) for row in self.soft_terms],
            "likelihood_factors": [
                asdict(row) for row in self.likelihood_factors
            ],
        })

    def sequence_log_weight(self, sequence: str) -> float:
        """Return max-product soft evidence without changing membership.

        Each factor retains a path-independent error/null explanation.  Its
        mutually exclusive pathlet alternatives and allowed starts compete by
        maximum score; independent factors then add in log space.
        """
        if len(sequence) != self.path_length or set(sequence) - set(DNA):
            raise ValueError("weighted sequences must match the language")
        score = sum(term.log_weight for term in self.soft_terms)
        for factor in self.likelihood_factors:
            selected = factor.null_log_weight
            for alternative in factor.alternatives:
                length = len(alternative.base_log_potentials)
                for start in range(
                    alternative.start_min, alternative.start_max + 1
                ):
                    value = sum(
                        potentials[DNA.index(sequence[start + offset])]
                        for offset, potentials in enumerate(
                            alternative.base_log_potentials
                        )
                    )
                    selected = max(selected, value)
            score += selected
        return score

    @property
    def status(self) -> str:
        if self.is_empty:
            return "empty"
        return "exact" if self.exact_sequence is not None else "conditional"

    @property
    def exact_sequence(self) -> str | None:
        if self.is_empty:
            return None
        references = self.admissible_reference_paths
        if references is not None and len(references) == 1:
            return references[0]
        allowed = self.allowed_bases
        return "".join(allowed) if all(len(values) == 1 for values in allowed) else None

    @property
    def reference_candidate_count(self) -> int:
        return sum(len(row.paths) for row in self.reference_constraints)

    def accepts(self, sequence: str) -> bool:
        if self.is_empty or len(sequence) != self.path_length:
            return False
        if not all(
            base in values
            for base, values in zip(sequence, self.allowed_bases, strict=True)
        ):
            return False
        references = self.admissible_reference_paths
        return references is None or sequence in references

    def _replace_constraints(self, **updates) -> "PathLanguage":
        return replace(self, **updates)

    def with_application(self, application: PluginApplication) -> "PathLanguage":
        return replace(self, provenance=(*self.provenance, application))

    def to_conditional_identity(self) -> dict:
        if self.is_empty:
            return {
                "status": "h1_geometry_unresolved",
                "reason": "path_language_constraints_are_in_conflict",
                "classes": [],
                "conflict_constraint_ids": list(self.conflict_constraint_ids),
                "reference_candidate_count": self.reference_candidate_count,
            }
        allowed = self.allowed_bases
        fixed = [len(values) == 1 for values in allowed]
        ambiguous = [1 < len(values) < 4 for values in allowed]
        unresolved = [len(values) == 4 for values in allowed]
        exact = self.exact_sequence
        path_class = {
            "status": "exact" if exact is not None else "conditional",
            "path_length": self.path_length,
            "language_sha256": self.membership_sha256,
            "exact_sequence": exact,
            "exact_sequence_sha256": (
                hashlib.sha256(exact.encode("ascii")).hexdigest() if exact else None
            ),
            "allowed_bases": list(allowed),
            "fixed_segments": _fixed_segments(allowed),
            "ambiguous_intervals": _intervals(ambiguous),
            "unresolved_intervals": _intervals(unresolved),
            "fixed_position_count": sum(fixed),
            "fixed_internal_position_count": sum(fixed[
                self.entrance_anchor_bases :
                self.path_length - self.exit_anchor_bases
                if self.exit_anchor_bases else self.path_length
            ]),
            "ambiguous_position_count": sum(ambiguous),
            "unresolved_position_count": sum(unresolved),
            "compatible_fragment_count": len({
                row.pair_id for row in self.fragment_constraints
            }),
            "likelihood_factor_count": len(self.likelihood_factors),
            "likelihood_factor_ids": [
                row.constraint_id for row in self.likelihood_factors
            ],
            "observed_pathlets": [asdict(row) for row in self.pathlet_constraints],
            "fragment_constraints": [asdict(row) for row in self.fragment_constraints],
            "state_sha256": self.state_sha256,
        }
        return {
            "status": "exact_identity" if exact is not None else "conditional_identity",
            "reason": (
                "path_language_converged_to_one_sequence"
                if exact is not None else "path_language_retains_multiple_members"
            ),
            "classes": [path_class],
            "conflict_constraint_ids": [],
            "reference_candidate_count": self.reference_candidate_count,
        }


@dataclass(frozen=True)
class ConstraintResult:
    plugin_id: str
    plugin_kind: str
    before_membership_sha256: str
    after_membership_sha256: str
    before_state_sha256: str
    after_state_sha256: str
    membership_changed: bool
    state_changed: bool
    empty_after: bool
    conflict_constraint_ids: tuple[str, ...]


@dataclass(frozen=True)
class ConstraintOpinion:
    """One plugin's additive opinion on a shared path-language snapshot.

    Plugins publish opinions independently.  They cannot remove constraints
    already present in the input snapshot, and the proposed constraints are
    not made visible to another plugin until :func:`merge_constraint_opinions`
    reaches the round barrier.
    """

    plugin_id: str
    plugin_kind: str
    input_membership_sha256: str
    input_state_sha256: str
    proposed_membership_sha256: str
    proposed_state_sha256: str
    constraint_mode: str
    status: str
    evidence_ids: tuple[str, ...]
    base_constraints: tuple[BaseSetConstraint, ...] = ()
    pathlet_constraints: tuple[OrderedPathletConstraint, ...] = ()
    fragment_constraints: tuple[FragmentIntervalConstraint, ...] = ()
    reference_constraints: tuple[ReferencePathConstraint, ...] = ()
    soft_terms: tuple[SoftEvidenceTerm, ...] = ()
    likelihood_factors: tuple[PathletLikelihoodFactor, ...] = ()
    result: ConstraintResult | None = None

    @property
    def constraint_ids(self) -> tuple[str, ...]:
        rows = (
            *self.base_constraints,
            *self.pathlet_constraints,
            *self.fragment_constraints,
            *self.reference_constraints,
            *self.soft_terms,
            *self.likelihood_factors,
        )
        return tuple(sorted(row.constraint_id for row in rows))

    def to_dict(self) -> dict:
        return {
            "plugin_id": self.plugin_id,
            "plugin_kind": self.plugin_kind,
            "input_membership_sha256": self.input_membership_sha256,
            "input_state_sha256": self.input_state_sha256,
            "proposed_membership_sha256": self.proposed_membership_sha256,
            "proposed_state_sha256": self.proposed_state_sha256,
            "constraint_mode": self.constraint_mode,
            "status": self.status,
            "constraint_ids": list(self.constraint_ids),
            "evidence_ids": list(self.evidence_ids),
            "empty_proposal": bool(self.result and self.result.empty_after),
            "conflict_constraint_ids": (
                list(self.result.conflict_constraint_ids) if self.result else []
            ),
        }


@dataclass(frozen=True)
class ConstraintMergeResult:
    """Audit record for one order-independent plugin merge barrier."""

    input_membership_sha256: str
    input_state_sha256: str
    output_membership_sha256: str
    output_state_sha256: str
    plugin_ids: tuple[str, ...]
    membership_changed: bool
    state_changed: bool
    output_is_input_subset: bool
    empty_after: bool
    conflict_constraint_ids: tuple[str, ...]

    def to_dict(self) -> dict:
        payload = asdict(self)
        payload["plugin_ids"] = list(self.plugin_ids)
        payload["conflict_constraint_ids"] = list(
            self.conflict_constraint_ids
        )
        return payload


class ConstraintPlugin(Protocol):
    plugin_id: str
    plugin_kind: str

    def apply(self, language: PathLanguage) -> tuple[PathLanguage, ConstraintResult]: ...


_CONSTRAINT_FIELDS = (
    "base_constraints",
    "pathlet_constraints",
    "fragment_constraints",
    "reference_constraints",
    "soft_terms",
    "likelihood_factors",
)


def _added_constraints(before: PathLanguage, after: PathLanguage, field: str):
    """Return a plugin delta and reject mutation/removal of prior evidence."""
    before_rows = {row.constraint_id: row for row in getattr(before, field)}
    after_rows = {row.constraint_id: row for row in getattr(after, field)}
    for constraint_id, row in before_rows.items():
        if constraint_id not in after_rows:
            raise ValueError(
                f"plugin removed existing constraint {constraint_id!r}"
            )
        if after_rows[constraint_id] != row:
            raise ValueError(
                f"plugin changed existing constraint {constraint_id!r}"
            )
    return tuple(
        after_rows[constraint_id]
        for constraint_id in sorted(set(after_rows) - set(before_rows))
    )


def _opinion_mode(opinion: dict[str, tuple]) -> str:
    hard = bool(opinion["base_constraints"])
    hard = hard or any(
        row.hard_bases for row in opinion["pathlet_constraints"]
    )
    hard = hard or any(
        row.mode == "closed_world" for row in opinion["reference_constraints"]
    )
    soft = bool(
        opinion["fragment_constraints"]
        or opinion["soft_terms"]
        or opinion["likelihood_factors"]
    )
    soft = soft or any(
        not row.hard_bases for row in opinion["pathlet_constraints"]
    )
    soft = soft or any(
        row.mode == "open_world" for row in opinion["reference_constraints"]
    )
    if hard and soft:
        return "mixed"
    if hard:
        return "hard"
    if soft:
        return "soft"
    return "uninformative"


def _opinion_evidence_ids(opinion: dict[str, tuple]) -> tuple[str, ...]:
    identifiers = {
        row.source_id for row in opinion["pathlet_constraints"]
    }
    identifiers.update(
        row.pair_id for row in opinion["fragment_constraints"]
    )
    for row in opinion["likelihood_factors"]:
        identifiers.update(row.source_ids)
    return tuple(sorted(identifiers))


def _finish_plugin(
    before: PathLanguage,
    semantic_after: PathLanguage,
    plugin_id: str,
    plugin_kind: str,
) -> tuple[PathLanguage, ConstraintResult]:
    result = ConstraintResult(
        plugin_id=plugin_id,
        plugin_kind=plugin_kind,
        before_membership_sha256=before.membership_sha256,
        after_membership_sha256=semantic_after.membership_sha256,
        before_state_sha256=before.state_sha256,
        after_state_sha256=semantic_after.state_sha256,
        membership_changed=(
            before.membership_sha256 != semantic_after.membership_sha256
        ),
        state_changed=before.state_sha256 != semantic_after.state_sha256,
        empty_after=semantic_after.is_empty,
        conflict_constraint_ids=semantic_after.conflict_constraint_ids,
    )
    application = PluginApplication(
        plugin_id=plugin_id,
        plugin_kind=plugin_kind,
        before_membership_sha256=result.before_membership_sha256,
        after_membership_sha256=result.after_membership_sha256,
        before_state_sha256=result.before_state_sha256,
        after_state_sha256=result.after_state_sha256,
        membership_changed=result.membership_changed,
        state_changed=result.state_changed,
        empty_after=result.empty_after,
    )
    return semantic_after.with_application(application), result


@dataclass(frozen=True)
class BaseConstraintPlugin:
    plugin_id: str
    allowed_bases: tuple[str, ...]
    source_type: str = "quality_consensus"
    plugin_kind: str = "hard_base_filter"

    def apply(self, language: PathLanguage) -> tuple[PathLanguage, ConstraintResult]:
        constraint = BaseSetConstraint(
            self.plugin_id, tuple(_bases(values) for values in self.allowed_bases),
            self.source_type,
        )
        after = language._replace_constraints(
            base_constraints=_merge_constraints(language.base_constraints, constraint)
        )
        return _finish_plugin(language, after, self.plugin_id, self.plugin_kind)


@dataclass(frozen=True)
class OrderedPathletPlugin:
    plugin_id: str
    pathlets: tuple[OrderedPathletConstraint, ...]
    plugin_kind: str = "ordered_pathlet_filter"

    def apply(self, language: PathLanguage) -> tuple[PathLanguage, ConstraintResult]:
        after = language._replace_constraints(
            pathlet_constraints=_merge_constraints(
                language.pathlet_constraints, *self.pathlets
            )
        )
        return _finish_plugin(language, after, self.plugin_id, self.plugin_kind)


@dataclass(frozen=True)
class FragmentGeometryPlugin:
    plugin_id: str
    intervals: tuple[FragmentIntervalConstraint, ...]
    plugin_kind: str = "paired_fragment_filter"

    def apply(self, language: PathLanguage) -> tuple[PathLanguage, ConstraintResult]:
        after = language._replace_constraints(
            fragment_constraints=_merge_constraints(
                language.fragment_constraints, *self.intervals
            )
        )
        return _finish_plugin(language, after, self.plugin_id, self.plugin_kind)


@dataclass(frozen=True)
class PairedPathletConstraintPlugin:
    plugin_id: str
    pathlets: tuple[OrderedPathletConstraint, ...]
    intervals: tuple[FragmentIntervalConstraint, ...]
    plugin_kind: str = "paired_pathlet_filter"

    def apply(self, language: PathLanguage) -> tuple[PathLanguage, ConstraintResult]:
        after = language._replace_constraints(
            pathlet_constraints=_merge_constraints(
                language.pathlet_constraints, *self.pathlets
            ),
            fragment_constraints=_merge_constraints(
                language.fragment_constraints, *self.intervals
            ),
        )
        return _finish_plugin(language, after, self.plugin_id, self.plugin_kind)


@dataclass(frozen=True)
class ReferencePathPlugin:
    plugin_id: str
    paths: tuple[str, ...]
    mode: str = "open_world"
    plugin_kind: str = "reference_filter"

    def apply(self, language: PathLanguage) -> tuple[PathLanguage, ConstraintResult]:
        constraint = ReferencePathConstraint(
            self.plugin_id, self.mode, tuple(sorted(set(self.paths)))
        )
        after = language._replace_constraints(
            reference_constraints=_merge_constraints(
                language.reference_constraints, constraint
            )
        )
        return _finish_plugin(language, after, self.plugin_id, self.plugin_kind)


@dataclass(frozen=True)
class LongReadConstraintPlugin:
    plugin_id: str
    read_id: str
    start: int
    sequence: str
    hard_bases: bool = True
    plugin_kind: str = "long_read_filter"

    def apply(self, language: PathLanguage) -> tuple[PathLanguage, ConstraintResult]:
        constraint = OrderedPathletConstraint(
            constraint_id=self.plugin_id,
            source_id=self.read_id,
            start=self.start,
            sequence=self.sequence,
            source_type="long_read",
            hard_bases=self.hard_bases,
        )
        after = language._replace_constraints(
            pathlet_constraints=_merge_constraints(
                language.pathlet_constraints, constraint
            )
        )
        return _finish_plugin(language, after, self.plugin_id, self.plugin_kind)


@dataclass(frozen=True)
class PathletLikelihoodPlugin:
    plugin_id: str
    factors: tuple[PathletLikelihoodFactor, ...]
    plugin_kind: str = "soft_pathlet_likelihood"

    def apply(self, language: PathLanguage) -> tuple[PathLanguage, ConstraintResult]:
        after = language._replace_constraints(
            likelihood_factors=_merge_constraints(
                language.likelihood_factors, *self.factors
            )
        )
        return _finish_plugin(language, after, self.plugin_id, self.plugin_kind)


@dataclass(frozen=True)
class SoftEvidencePlugin:
    plugin_id: str
    family: str
    log_weight: float
    payload_sha256: str
    plugin_kind: str = "soft_evidence"

    def apply(self, language: PathLanguage) -> tuple[PathLanguage, ConstraintResult]:
        term = SoftEvidenceTerm(
            self.plugin_id, self.family, self.log_weight, self.payload_sha256
        )
        after = language._replace_constraints(
            soft_terms=_merge_constraints(language.soft_terms, term)
        )
        return _finish_plugin(language, after, self.plugin_id, self.plugin_kind)


def publish_constraint_opinions(
    language: PathLanguage,
    plugins: tuple[ConstraintPlugin, ...] | list[ConstraintPlugin],
) -> tuple[ConstraintOpinion, ...]:
    """Evaluate every plugin against the same immutable input snapshot."""
    identifiers = [plugin.plugin_id for plugin in plugins]
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("plugin ids must be unique within one merge round")
    output = []
    for plugin in plugins:
        proposed, result = plugin.apply(language)
        additions = {
            field: _added_constraints(language, proposed, field)
            for field in _CONSTRAINT_FIELDS
        }
        mode = _opinion_mode(additions)
        if result.empty_after:
            status = "conflict"
        elif result.state_changed:
            status = "informative"
        else:
            status = "uninformative"
        output.append(ConstraintOpinion(
            plugin_id=plugin.plugin_id,
            plugin_kind=plugin.plugin_kind,
            input_membership_sha256=language.membership_sha256,
            input_state_sha256=language.state_sha256,
            proposed_membership_sha256=proposed.membership_sha256,
            proposed_state_sha256=proposed.state_sha256,
            constraint_mode=mode,
            status=status,
            evidence_ids=_opinion_evidence_ids(additions),
            result=result,
            **additions,
        ))
    return tuple(output)


def merge_constraint_opinions(
    language: PathLanguage,
    opinions: tuple[ConstraintOpinion, ...] | list[ConstraintOpinion],
) -> tuple[PathLanguage, ConstraintMergeResult]:
    """Merge one round of independently published additive opinions.

    All opinions must refer to the exact same input revision.  The merger only
    adds constraints, so the output language is necessarily a semantic subset
    of (or equal to) the input language.  Empty intersections remain explicit.
    """
    ordered = tuple(sorted(opinions, key=lambda row: row.plugin_id))
    if len({row.plugin_id for row in ordered}) != len(ordered):
        raise ValueError("plugin opinions must have unique plugin ids")
    for opinion in ordered:
        if (
            opinion.input_membership_sha256 != language.membership_sha256
            or opinion.input_state_sha256 != language.state_sha256
        ):
            raise ValueError(
                f"stale plugin opinion from {opinion.plugin_id!r}"
            )

    updates = {}
    for field in _CONSTRAINT_FIELDS:
        additions = tuple(
            row
            for opinion in ordered
            for row in getattr(opinion, field)
        )
        updates[field] = _merge_constraints(
            getattr(language, field), *additions
        )
    semantic_after = language._replace_constraints(**updates)
    applications = tuple(
        PluginApplication(
            plugin_id=opinion.plugin_id,
            plugin_kind=opinion.plugin_kind,
            before_membership_sha256=opinion.input_membership_sha256,
            after_membership_sha256=opinion.proposed_membership_sha256,
            before_state_sha256=opinion.input_state_sha256,
            after_state_sha256=opinion.proposed_state_sha256,
            membership_changed=bool(
                opinion.result and opinion.result.membership_changed
            ),
            state_changed=bool(opinion.result and opinion.result.state_changed),
            empty_after=bool(opinion.result and opinion.result.empty_after),
        )
        for opinion in ordered
    )
    merged = replace(
        semantic_after,
        provenance=(*language.provenance, *applications),
    )
    result = ConstraintMergeResult(
        input_membership_sha256=language.membership_sha256,
        input_state_sha256=language.state_sha256,
        output_membership_sha256=merged.membership_sha256,
        output_state_sha256=merged.state_sha256,
        plugin_ids=tuple(row.plugin_id for row in ordered),
        membership_changed=language.membership_sha256 != merged.membership_sha256,
        state_changed=language.state_sha256 != merged.state_sha256,
        output_is_input_subset=True,
        empty_after=merged.is_empty,
        conflict_constraint_ids=merged.conflict_constraint_ids,
    )
    return merged, result


def apply_constraint_plugins(
    language: PathLanguage,
    plugins: tuple[ConstraintPlugin, ...] | list[ConstraintPlugin],
) -> tuple[PathLanguage, list[ConstraintResult]]:
    """Compatibility wrapper around publish-then-merge round semantics."""
    opinions = publish_constraint_opinions(language, plugins)
    merged, _ = merge_constraint_opinions(language, opinions)
    return merged, [
        opinion.result for opinion in opinions if opinion.result is not None
    ]


def certify_plugin_order_invariance(
    language: PathLanguage,
    plugins: tuple[ConstraintPlugin, ...] | list[ConstraintPlugin],
) -> dict:
    if len(plugins) > 7:
        raise ValueError("order certificate is bounded to at most seven plugins")
    rows = []
    for ordering in itertools.permutations(plugins):
        resolved, _ = apply_constraint_plugins(language, ordering)
        rows.append({
            "plugin_order": [plugin.plugin_id for plugin in ordering],
            "membership_sha256": resolved.membership_sha256,
            "state_sha256": resolved.state_sha256,
            "status": resolved.status,
        })
    membership = {row["membership_sha256"] for row in rows}
    states = {row["state_sha256"] for row in rows}
    return {
        "order_count": len(rows),
        "membership_order_invariant": len(membership) == 1,
        "state_order_invariant": len(states) == 1,
        "membership_sha256": next(iter(membership)) if len(membership) == 1 else None,
        "state_sha256": next(iter(states)) if len(states) == 1 else None,
        "rows": rows,
    }


def plugins_from_conditional_class(
    path_class: dict,
    plugin_prefix: str = "conditional",
) -> tuple[ConstraintPlugin, ...]:
    allowed = tuple(path_class["allowed_bases"])
    base = BaseConstraintPlugin(f"{plugin_prefix}:bases", allowed)
    pathlets = tuple(
        OrderedPathletConstraint(
            constraint_id=(
                f"{plugin_prefix}:pathlet:{index}:"
                f"{row.get('pair_id', row.get('source_id', 'unknown'))}"
            ),
            source_id=row.get("pair_id", row.get("source_id", "unknown")),
            start=int(row["start"]),
            sequence=row["sequence"],
            source_type=row.get("source_type", "short_read"),
            hard_bases=False,
        )
        for index, row in enumerate(path_class.get("observed_pathlets", []))
    )
    intervals = []
    for index, row in enumerate(path_class.get("fragment_constraints", [])):
        gap = row.get("unsequenced_interval") or [0, 0]
        intervals.append(FragmentIntervalConstraint(
            constraint_id=(
                f"{plugin_prefix}:fragment:{index}:{row.get('pair_id', 'unknown')}"
            ),
            pair_id=row.get("pair_id", "unknown"),
            left_start=int(row.get("left_start", 0)),
            right_start=int(row.get("right_start", 0)),
            unsequenced_start=int(gap[0]),
            unsequenced_end=int(gap[1]),
            insert_z=float(row.get("insert_z") or 0.0),
        ))
    paired = PairedPathletConstraintPlugin(
        f"{plugin_prefix}:paired_pathlets", pathlets, tuple(intervals)
    )
    soft = SoftEvidencePlugin(
        f"{plugin_prefix}:quality_likelihood",
        "quality_weighted_consensus",
        0.0,
        path_class.get("language_sha256", _hash(allowed)),
    )
    return base, paired, soft
