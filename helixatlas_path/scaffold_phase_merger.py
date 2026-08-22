"""Molecule-normalized phase opinions from persistent fragment scaffolds.

Only the new cross-event fact supplied by a physical fragment is scored: one
endpoint supports an existing alternative in one path event while the other
endpoint supports an existing alternative in a distinct event.  Read sequence,
quality, cover growth, insert fit, and single-end lifts are intentionally absent
because upstream plugins already own those evidence channels.
"""

from __future__ import annotations

import hashlib
import math
from collections import Counter
from dataclasses import dataclass, replace

from .late_paired_link import FragmentScaffold
from .local_equivalence_merger import (
    EvidenceAtom,
    LocalEvidenceOpinion,
    SparseDisjunctiveCompatibilityFactor,
    SparseDisjunctiveFactorTerm,
)
from .raw_read_soft_factors import RawReadSoftFactorGraph


def _digest(value: str) -> str:
    return hashlib.sha256(value.encode("utf-8")).hexdigest()[:16]


@dataclass(frozen=True)
class ScaffoldPhaseConfig:
    phase_log_weight_per_molecule: float = 1.0

    def __post_init__(self) -> None:
        if (
            not math.isfinite(self.phase_log_weight_per_molecule)
            or self.phase_log_weight_per_molecule <= 0.0
        ):
            raise ValueError("phase weight per molecule must be finite and positive")


@dataclass(frozen=True)
class ScaffoldPhaseResult:
    input_graph: RawReadSoftFactorGraph
    opinions: tuple[LocalEvidenceOpinion, ...]
    output_graph: RawReadSoftFactorGraph
    audit: dict

    def to_dict(self) -> dict:
        return {
            "opinion_ids": [row.opinion_id for row in self.opinions],
            "relation_ids": [
                relation.relation_id
                for row in self.opinions
                for relation in row.relations
            ],
            "factor_ids": [
                factor.factor_id
                for row in self.opinions
                for factor in row.disjunctive_factors
            ],
            "audit": self.audit,
        }


def _canonical_scaffolds(
    scaffolds: tuple[FragmentScaffold, ...],
) -> tuple[tuple[FragmentScaffold, ...], int]:
    by_molecule: dict[str, FragmentScaffold] = {}
    duplicates = 0
    for row in scaffolds:
        previous = by_molecule.get(row.molecule_id)
        if previous is None:
            by_molecule[row.molecule_id] = row
        elif previous == row:
            duplicates += 1
        else:
            raise ValueError("one physical molecule has conflicting scaffolds")
    return (
        tuple(by_molecule[key] for key in sorted(by_molecule)),
        duplicates,
    )


def publish_scaffold_phase_opinions(
    graph: RawReadSoftFactorGraph,
    scaffolds: tuple[FragmentScaffold, ...],
    config: ScaffoldPhaseConfig | None = None,
) -> ScaffoldPhaseResult:
    """Publish one unit-mass cross-event phase opinion per physical molecule."""
    config = config or ScaffoldPhaseConfig()
    frozen_components = tuple(
        (row.component_id, tuple(alt.alternative_id for alt in row.alternatives))
        for row in graph.components
    )
    domains = {
        row.component_id: {alt.alternative_id for alt in row.alternatives}
        for row in graph.components
    }
    canonical, duplicate_count = _canonical_scaffolds(scaffolds)
    opinions = []
    applicability = Counter()
    per_molecule_mass = []
    excluded_same_event = 0
    excluded_single_end = 0
    unique_constraint_count = 0
    for scaffold in canonical:
        raw_constraints = {
            (
                row.interpretation_id,
                row.first_component_id,
                row.first_alternative_id,
                row.second_component_id,
                row.second_alternative_id,
            )
            for row in scaffold.path_constraints
        }
        excluded_single_end += not raw_constraints and bool(scaffold.endpoint_lifts)
        cross_event = set()
        for (
            interpretation_id,
            left_component,
            left_alternative,
            right_component,
            right_alternative,
        ) in raw_constraints:
            if left_component == right_component:
                excluded_same_event += 1
                continue
            if left_component not in domains or right_component not in domains:
                raise ValueError(
                    "scaffold phase constraint references an unknown event"
                )
            if (
                left_alternative not in domains[left_component]
                or right_alternative not in domains[right_component]
            ):
                raise ValueError(
                    "scaffold phase constraint references an unknown alternative"
                )
            if right_component < left_component:
                left_component, right_component = right_component, left_component
                left_alternative, right_alternative = (
                    right_alternative,
                    left_alternative,
                )
            cross_event.add((
                interpretation_id,
                left_component,
                left_alternative,
                right_component,
                right_alternative,
            ))

        if cross_event:
            interpretation_by_id = {
                row.interpretation_id: row for row in scaffold.interpretations
            }
            if (
                scaffold.first_endpoint.placement_component_id is None
                or scaffold.second_endpoint.placement_component_id is None
            ):
                raise ValueError(
                    "informative scaffold phase requires endpoint placement components"
                )
            terms = set()
            for (
                interpretation_id,
                left_component,
                left_alternative,
                right_component,
                right_alternative,
            ) in sorted(cross_event):
                interpretation = interpretation_by_id.get(interpretation_id)
                if interpretation is None:
                    raise ValueError(
                        "scaffold phase constraint references an unknown interpretation"
                    )
                terms.add(SparseDisjunctiveFactorTerm(tuple(sorted((
                    (
                        scaffold.first_endpoint.placement_component_id,
                        interpretation.first_placement_id,
                    ),
                    (
                        scaffold.second_endpoint.placement_component_id,
                        interpretation.second_placement_id,
                    ),
                    (left_component, left_alternative),
                    (right_component, right_alternative),
                )))))
            factors = (SparseDisjunctiveCompatibilityFactor(
                factor_id=f"scaffold-phase:{_digest(scaffold.scaffold_id)}",
                terms=tuple(sorted(terms)),
                log_weight=config.phase_log_weight_per_molecule,
            ),)
            relations = ()
            mass = config.phase_log_weight_per_molecule
            opinion_state = "informative"
            unique_constraint_count += len(cross_event)
        else:
            relations = ()
            factors = ()
            mass = 0.0
            opinion_state = "neutral"
        opinion = LocalEvidenceOpinion(
            opinion_id=f"scaffold-phase:{_digest(scaffold.scaffold_id)}",
            plugin_id="scaffold-phase-consistency",
            applicability=opinion_state,
            evidence_atoms=(EvidenceAtom(
                f"{scaffold.molecule_id}:cross-event-phase",
                scaffold.molecule_id,
                "paired_cross_event_phase",
            ),),
            relations=relations,
            disjunctive_factors=factors,
        )
        opinions.append(opinion)
        applicability[opinion_state] += 1
        per_molecule_mass.append(mass)

    opinions_tuple = tuple(sorted(opinions))
    existing_by_id = {row.opinion_id: row for row in graph.opinions}
    already_present = 0
    appended = []
    for opinion in opinions_tuple:
        previous = existing_by_id.get(opinion.opinion_id)
        if previous is None:
            appended.append(opinion)
        elif previous != opinion:
            raise ValueError("scaffold phase opinion id changed content")
        else:
            already_present += 1
    output = replace(
        graph,
        opinions=tuple(sorted((*graph.opinions, *appended))),
        audit={
            **graph.audit,
            "scaffold_phase_opinion_count": len(opinions_tuple),
            "scaffold_phase_relation_count": sum(
                len(row.relations) for row in opinions_tuple
            ),
            "scaffold_phase_factor_count": sum(
                len(row.disjunctive_factors) for row in opinions_tuple
            ),
        },
    )
    following_components = tuple(
        (row.component_id, tuple(alt.alternative_id for alt in row.alternatives))
        for row in output.components
    )
    if following_components != frozen_components:
        raise AssertionError("scaffold phase opinions changed the frozen carrier")
    maximum_mass = max(per_molecule_mass, default=0.0)
    if maximum_mass > config.phase_log_weight_per_molecule + 1e-12:
        raise AssertionError("one molecule contributed more than unit phase mass")
    return ScaffoldPhaseResult(
        graph,
        opinions_tuple,
        output,
        {
            "physical_molecule_input_count": len(scaffolds),
            "physical_molecule_count": len(canonical),
            "exact_duplicate_scaffolds_collapsed": duplicate_count,
            "already_present_opinion_count": already_present,
            "applicability_counts": dict(sorted(applicability.items())),
            "informative_molecule_count": applicability["informative"],
            "neutral_molecule_count": applicability["neutral"],
            "cross_event_constraint_count": unique_constraint_count,
            "relation_count": sum(len(row.relations) for row in opinions_tuple),
            "factor_count": sum(
                len(row.disjunctive_factors) for row in opinions_tuple
            ),
            "factor_term_count": sum(
                len(factor.terms)
                for row in opinions_tuple
                for factor in row.disjunctive_factors
            ),
            "same_event_constraint_excluded_count": excluded_same_event,
            "single_end_scaffold_excluded_count": excluded_single_end,
            "maximum_phase_mass_per_molecule": maximum_mass,
            "configured_phase_mass_per_molecule": (
                config.phase_log_weight_per_molecule
            ),
            "read_sequence_rescored": False,
            "base_quality_rescored": False,
            "cover_growth_rescored": False,
            "insert_geometry_rescored": False,
            "candidate_set_changed": False,
            "path_candidates_created": False,
            "path_candidates_deleted": False,
            "biological_hard_thresholds_used": False,
            "single_snapshot_publication": True,
            "single_merge_barrier": True,
            "truth_used": False,
            "production_caller_changed": False,
        },
    )
