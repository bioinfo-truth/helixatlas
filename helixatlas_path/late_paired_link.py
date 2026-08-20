"""Persistent paired-fragment scaffolds over raw-read path equivalence.

Each physical molecule is first registered as a stable scaffold whose two
observed ends are separated by a symbolic, unresolved bridge.  After raw reads
have formed local path-event alternatives, the scaffold endpoints are lifted
onto those *existing* alternatives.  This records long-range phase without
inventing the unsequenced middle of a fragment.  Multi-coordinate reads also
publish a bounded insert-geometry opinion; unique-coordinate pairs retain the
structural scaffold even when that opinion is constant and therefore neutral.

The input graph remains frozen throughout publication.  Scaffolds are an
overlay, while informative placement weights enter the ordinary merge barrier.
Neither representation can manufacture or delete a path candidate.
"""

from __future__ import annotations

import hashlib
import math
from collections import Counter
from dataclasses import asdict, dataclass, replace

from .local_equivalence_merger import (
    EvidenceAtom,
    LocalEvidenceOpinion,
    SparseCompatibilityRelation,
)
from .raw_read_soft_factors import RawReadSoftFactorGraph
from .solver import PairObservation


def _digest(value: str) -> str:
    return hashlib.sha256(value.encode("utf-8")).hexdigest()[:16]


@dataclass(frozen=True)
class LatePairedLinkConfig:
    expected_insert_mean: float
    insert_sd: float
    artifact_probability_floor: float = 0.05

    def __post_init__(self) -> None:
        if self.expected_insert_mean <= 0.0:
            raise ValueError("expected insert mean must be positive")
        if self.insert_sd <= 0.0:
            raise ValueError("insert dispersion must be positive")
        if not 0.0 < self.artifact_probability_floor < 1.0:
            raise ValueError("artifact probability floor must lie in (0, 1)")


@dataclass(frozen=True, order=True)
class FragmentScaffoldEndpoint:
    """One sequenced end of a persistent physical-fragment scaffold."""

    observation_id: str
    mate: str
    read_length: int
    sphere_walk: tuple[str, ...]
    placement_component_id: str | None
    placement_ids: tuple[str, ...]


@dataclass(frozen=True, order=True)
class ScaffoldEndpointLift:
    """An endpoint placement's membership in an existing path alternative."""

    observation_id: str
    placement_id: str
    component_id: str
    alternative_id: str
    start_coordinate: int
    end_coordinate: int
    construction: str


@dataclass(frozen=True, order=True)
class FragmentScaffoldInterpretation:
    """One coordinate interpretation; the bridge sequence stays symbolic."""

    interpretation_id: str
    first_placement_id: str
    second_placement_id: str
    first_offset: int | None
    second_offset: int | None
    implied_insert: int | None
    insert_log_weight: float
    bridge_left_node: str | None
    bridge_right_node: str | None
    bridge_shift_distance: int | None
    unresolved_internal_node_count: int | None
    first_growth_cover_ids: tuple[str, ...]
    second_growth_cover_ids: tuple[str, ...]
    grown_bridge_left_coordinate: int | None
    grown_bridge_right_coordinate: int | None
    residual_bridge_shift_distance: int | None
    bridge_resolution_gain: int


@dataclass(frozen=True, order=True)
class FragmentScaffoldPathConstraint:
    """A phase-compatible pair of already-existing local path alternatives."""

    interpretation_id: str
    first_component_id: str
    first_alternative_id: str
    second_component_id: str
    second_alternative_id: str


@dataclass(frozen=True, order=True)
class FragmentScaffold:
    """Stable physical-fragment identity plus snapshot-specific endpoint lift."""

    scaffold_id: str
    molecule_id: str
    first_endpoint: FragmentScaffoldEndpoint
    second_endpoint: FragmentScaffoldEndpoint
    interpretations: tuple[FragmentScaffoldInterpretation, ...]
    endpoint_lifts: tuple[ScaffoldEndpointLift, ...]
    path_constraints: tuple[FragmentScaffoldPathConstraint, ...]
    status: str


@dataclass(frozen=True)
class LatePairedLinkResult:
    input_graph: RawReadSoftFactorGraph
    scaffolds: tuple[FragmentScaffold, ...]
    opinions: tuple[LocalEvidenceOpinion, ...]
    output_graph: RawReadSoftFactorGraph
    audit: dict

    def to_dict(self) -> dict:
        return {
            "scaffolds": [
                {
                    "scaffold_id": row.scaffold_id,
                    "molecule_id": row.molecule_id,
                    "first_endpoint": asdict(row.first_endpoint),
                    "second_endpoint": asdict(row.second_endpoint),
                    "interpretations": [
                        asdict(value) for value in row.interpretations
                    ],
                    "endpoint_lifts": [
                        asdict(value) for value in row.endpoint_lifts
                    ],
                    "path_constraints": [
                        asdict(value) for value in row.path_constraints
                    ],
                    "status": row.status,
                }
                for row in self.scaffolds
            ],
            "opinions": [
                {
                    "opinion_id": row.opinion_id,
                    "plugin_id": row.plugin_id,
                    "applicability": row.applicability,
                    "evidence_atoms": [atom.atom_id for atom in row.evidence_atoms],
                    "relation_ids": [relation.relation_id for relation in row.relations],
                }
                for row in self.opinions
            ],
            "audit": self.audit,
        }


def _canonical_pairs(
    pairs: list[PairObservation],
) -> tuple[tuple[PairObservation, ...], int]:
    by_id: dict[str, PairObservation] = {}
    duplicates = 0
    for row in pairs:
        previous = by_id.get(row.pair_id)
        if previous is None:
            by_id[row.pair_id] = row
        elif previous == row:
            duplicates += 1
        else:
            raise ValueError("one physical molecule id has conflicting read content")
    return tuple(by_id[key] for key in sorted(by_id)), duplicates


def _soft_insert_log_weight(z_score: float, artifact_floor: float) -> float:
    """Bounded insert likelihood relative to a perfect insert.

    The artifact mixture makes every finite placement possible and makes very
    distant placements converge to the same low, non-zero opinion rather than
    forcing a biologically hard z-score cutoff.
    """
    return math.log(
        artifact_floor
        + (1.0 - artifact_floor) * math.exp(-0.5 * z_score * z_score)
    )


def _placement_component_ids(graph: RawReadSoftFactorGraph) -> dict[str, str]:
    return {
        alternative.source_ids[0]: component.component_id
        for component in graph.components
        if component.component_id.startswith("read-placement:")
        for alternative in component.alternatives[:1]
        if alternative.source_ids
    }


def _build_fragment_scaffold(
    graph: RawReadSoftFactorGraph,
    pair: PairObservation,
    config: LatePairedLinkConfig,
) -> FragmentScaffold:
    """Register one scaffold, then lift its ends onto the current snapshot."""
    reads = {row.observation_id: row for row in graph.reads}
    placements_by_observation: dict[str, list] = {}
    for row in graph.placements:
        placements_by_observation.setdefault(row.observation_id, []).append(row)
    component_by_observation = _placement_component_ids(graph)
    first_id = f"{pair.pair_id}:r1"
    second_id = f"{pair.pair_id}:r2"
    scaffold_id = f"fragment-scaffold:{_digest(f'{pair.pair_id}:{pair.r1}:{pair.r2}')}"

    def endpoint(observation_id: str, mate: str) -> FragmentScaffoldEndpoint:
        read = reads.get(observation_id)
        rows = tuple(sorted(placements_by_observation.get(observation_id, ())))
        return FragmentScaffoldEndpoint(
            observation_id,
            mate,
            len(read.sequence) if read is not None else 0,
            read.sphere_walk if read is not None else (),
            component_by_observation.get(observation_id),
            tuple(row.placement_id for row in rows),
        )

    first_endpoint = endpoint(first_id, "r1")
    second_endpoint = endpoint(second_id, "r2")
    first_rows = tuple(sorted(placements_by_observation.get(first_id, ())))
    second_rows = tuple(sorted(placements_by_observation.get(second_id, ())))
    covers_by_placement: dict[str, list] = {}
    for cover in graph.covers:
        for placement_id in cover.placement_ids:
            covers_by_placement.setdefault(placement_id, []).append(cover)
    interpretations = []
    for first in first_rows:
        for second in second_rows:
            implied_insert = None
            weight = 0.0
            bridge_left_node = None
            bridge_right_node = None
            bridge_shift_distance = None
            unresolved_internal_nodes = None
            first_growth_cover_ids = ()
            second_growth_cover_ids = ()
            grown_bridge_left_coordinate = None
            grown_bridge_right_coordinate = None
            residual_bridge_shift_distance = None
            bridge_resolution_gain = 0
            if first.offset is not None and second.offset is not None:
                implied_insert = (
                    second.offset + second_endpoint.read_length - first.offset
                )
                z_score = (
                    implied_insert - config.expected_insert_mean
                ) / config.insert_sd
                weight = _soft_insert_log_weight(
                    z_score, config.artifact_probability_floor
                )
                if first_endpoint.sphere_walk and second_endpoint.sphere_walk:
                    bridge_left_node = first_endpoint.sphere_walk[-1]
                    bridge_right_node = second_endpoint.sphere_walk[0]
                    first_last_coordinate = (
                        first.offset + len(first_endpoint.sphere_walk) - 1
                    )
                    bridge_shift_distance = second.offset - first_last_coordinate
                    unresolved_internal_nodes = max(
                        0, bridge_shift_distance - 1
                    )
                    first_growth_covers = tuple(sorted(
                        row for row in covers_by_placement.get(
                            first.placement_id, ()
                        )
                        if row.end_coordinate > first_last_coordinate
                    ))
                    second_growth_covers = tuple(sorted(
                        row for row in covers_by_placement.get(
                            second.placement_id, ()
                        )
                        if row.start_coordinate < second.offset
                    ))
                    first_growth_cover_ids = tuple(
                        row.cover_id for row in first_growth_covers
                    )
                    second_growth_cover_ids = tuple(
                        row.cover_id for row in second_growth_covers
                    )
                    grown_bridge_left_coordinate = max(
                        (row.end_coordinate for row in first_growth_covers),
                        default=first_last_coordinate,
                    )
                    grown_bridge_right_coordinate = min(
                        (row.start_coordinate for row in second_growth_covers),
                        default=second.offset,
                    )
                    residual_bridge_shift_distance = max(
                        0,
                        grown_bridge_right_coordinate
                        - grown_bridge_left_coordinate,
                    )
                    bridge_resolution_gain = max(
                        0, bridge_shift_distance
                    ) - residual_bridge_shift_distance
            interpretation_id = (
                f"fragment-interpretation:{_digest(f'{scaffold_id}:{first.placement_id}:{second.placement_id}')}"
            )
            interpretations.append(FragmentScaffoldInterpretation(
                interpretation_id,
                first.placement_id,
                second.placement_id,
                first.offset,
                second.offset,
                implied_insert,
                weight,
                bridge_left_node,
                bridge_right_node,
                bridge_shift_distance,
                unresolved_internal_nodes,
                first_growth_cover_ids,
                second_growth_cover_ids,
                grown_bridge_left_coordinate,
                grown_bridge_right_coordinate,
                residual_bridge_shift_distance,
                bridge_resolution_gain,
            ))

    endpoint_lifts = tuple(sorted({
        ScaffoldEndpointLift(
            proposal.observation_id,
            proposal.placement_id,
            proposal.component_id,
            proposal.alternative_id,
            proposal.start_coordinate,
            proposal.end_coordinate,
            proposal.construction,
        )
        for proposal in graph.proposals
        if proposal.observation_id in {first_id, second_id}
    }))
    lifts_by_placement: dict[str, list[ScaffoldEndpointLift]] = {}
    for row in endpoint_lifts:
        lifts_by_placement.setdefault(row.placement_id, []).append(row)
    path_constraints = tuple(sorted({
        FragmentScaffoldPathConstraint(
            interpretation.interpretation_id,
            first.component_id,
            first.alternative_id,
            second.component_id,
            second.alternative_id,
        )
        for interpretation in interpretations
        for first in lifts_by_placement.get(
            interpretation.first_placement_id, ()
        )
        for second in lifts_by_placement.get(
            interpretation.second_placement_id, ()
        )
    }))
    if not first_endpoint.placement_ids or not second_endpoint.placement_ids:
        status = "unresolved_endpoint"
    elif endpoint_lifts:
        status = "lifted"
    else:
        status = "registered"
    return FragmentScaffold(
        scaffold_id,
        pair.pair_id,
        first_endpoint,
        second_endpoint,
        tuple(sorted(interpretations)),
        endpoint_lifts,
        path_constraints,
        status,
    )


def publish_late_paired_link_opinions(
    graph: RawReadSoftFactorGraph,
    pairs: list[PairObservation],
    config: LatePairedLinkConfig,
) -> LatePairedLinkResult:
    """Publish pair geometry against one frozen V21t graph snapshot."""
    frozen_component_ids = tuple(row.component_id for row in graph.components)
    frozen_alternatives = tuple(
        (row.component_id, tuple(alt.alternative_id for alt in row.alternatives))
        for row in graph.components
    )
    reads = {row.observation_id: row for row in graph.reads}
    placements_by_observation: dict[str, list] = {}
    for row in graph.placements:
        placements_by_observation.setdefault(row.observation_id, []).append(row)
    placement_component_by_observation = _placement_component_ids(graph)
    canonical_pairs, duplicate_count = _canonical_pairs(pairs)
    scaffolds = tuple(
        _build_fragment_scaffold(graph, pair, config) for pair in canonical_pairs
    )
    opinions = []
    applicability_counts = Counter()
    relation_weight_ranges = []
    pair_assignment_counts = []
    missing_mates = 0
    for pair in canonical_pairs:
        first_id = f"{pair.pair_id}:r1"
        second_id = f"{pair.pair_id}:r2"
        if (
            first_id not in reads
            or second_id not in reads
            or first_id not in placement_component_by_observation
            or second_id not in placement_component_by_observation
        ):
            missing_mates += 1
            opinion = LocalEvidenceOpinion(
                opinion_id=f"late-paired-link:{_digest(pair.pair_id)}",
                plugin_id="late-paired-link",
                applicability="unresolved",
                evidence_atoms=(EvidenceAtom(
                    f"{pair.pair_id}:paired-insert-geometry",
                    pair.pair_id,
                    "paired_insert_geometry",
                ),),
            )
            opinions.append(opinion)
            applicability_counts[opinion.applicability] += 1
            continue
        first_rows = sorted(placements_by_observation.get(first_id, ()))
        second_rows = sorted(placements_by_observation.get(second_id, ()))
        pair_weights = []
        for first in first_rows:
            for second in second_rows:
                if first.offset is None or second.offset is None:
                    weight = 0.0
                else:
                    implied_insert = (
                        second.offset + len(reads[second_id].sequence) - first.offset
                    )
                    z_score = (
                        implied_insert - config.expected_insert_mean
                    ) / config.insert_sd
                    weight = _soft_insert_log_weight(
                        z_score, config.artifact_probability_floor
                    )
                pair_weights.append((first.placement_id, second.placement_id, weight))
        values = [weight for _left, _right, weight in pair_weights]
        weight_range = max(values) - min(values) if values else 0.0
        relation_weight_ranges.append(weight_range)
        pair_assignment_counts.append(len(pair_weights))
        informative = bool(values and weight_range > 1e-12)
        relation = SparseCompatibilityRelation(
            relation_id=f"late-paired-link:{_digest(pair.pair_id)}",
            left_component_id=placement_component_by_observation[first_id],
            right_component_id=placement_component_by_observation[second_id],
            pair_log_weights=tuple(sorted(pair_weights)),
        )
        opinion = LocalEvidenceOpinion(
            opinion_id=f"late-paired-link:{_digest(pair.pair_id)}",
            plugin_id="late-paired-link",
            applicability="informative" if informative else "neutral",
            evidence_atoms=(EvidenceAtom(
                f"{pair.pair_id}:paired-insert-geometry",
                pair.pair_id,
                "paired_insert_geometry",
            ),),
            relations=(relation,) if informative else (),
        )
        opinions.append(opinion)
        applicability_counts[opinion.applicability] += 1
    opinions_tuple = tuple(sorted(opinions))
    output = replace(
        graph,
        opinions=tuple(sorted((*graph.opinions, *opinions_tuple))),
        audit={
            **graph.audit,
            "late_paired_link_opinion_count": len(opinions_tuple),
            "late_paired_link_relation_count": sum(
                len(row.relations) for row in opinions_tuple
            ),
        },
    )
    if tuple(row.component_id for row in output.components) != frozen_component_ids:
        raise AssertionError("paired opinions changed the frozen component carrier")
    if tuple(
        (row.component_id, tuple(alt.alternative_id for alt in row.alternatives))
        for row in output.components
    ) != frozen_alternatives:
        raise AssertionError("paired opinions changed frozen path alternatives")
    return LatePairedLinkResult(
        graph,
        scaffolds,
        opinions_tuple,
        output,
        {
            "physical_molecule_input_count": len(pairs),
            "physical_molecule_count": len(canonical_pairs),
            "exact_duplicate_molecule_rows_collapsed": duplicate_count,
            "fragment_scaffold_count": len(scaffolds),
            "registered_scaffold_count": sum(
                row.status == "registered" for row in scaffolds
            ),
            "lifted_scaffold_count": sum(
                row.status == "lifted" for row in scaffolds
            ),
            "unresolved_endpoint_scaffold_count": sum(
                row.status == "unresolved_endpoint" for row in scaffolds
            ),
            "scaffold_interpretation_count": sum(
                len(row.interpretations) for row in scaffolds
            ),
            "scaffold_endpoint_lift_count": sum(
                len(row.endpoint_lifts) for row in scaffolds
            ),
            "scaffold_path_constraint_count": sum(
                len(row.path_constraints) for row in scaffolds
            ),
            "maximum_scaffold_interpretation_count": max(
                (len(row.interpretations) for row in scaffolds), default=0
            ),
            "maximum_scaffold_path_constraint_count": max(
                (len(row.path_constraints) for row in scaffolds), default=0
            ),
            "scaffold_interpretation_with_growth_count": sum(
                interpretation.bridge_resolution_gain > 0
                for row in scaffolds
                for interpretation in row.interpretations
            ),
            "total_symbolic_bridge_resolution_gain": sum(
                interpretation.bridge_resolution_gain
                for row in scaffolds
                for interpretation in row.interpretations
            ),
            "maximum_symbolic_bridge_resolution_gain": max(
                (
                    interpretation.bridge_resolution_gain
                    for row in scaffolds
                    for interpretation in row.interpretations
                ),
                default=0,
            ),
            "symbolic_bridges_materialized_as_sequences": False,
            "persistent_scaffold_overlay": True,
            "opinion_count": len(opinions_tuple),
            "relation_count": sum(len(row.relations) for row in opinions_tuple),
            "applicability_counts": dict(sorted(applicability_counts.items())),
            "missing_mate_opinion_count": missing_mates,
            "maximum_pair_assignment_count": max(pair_assignment_counts, default=0),
            "maximum_relation_log_weight_range": max(
                relation_weight_ranges, default=0.0
            ),
            "candidate_component_count_before": len(graph.components),
            "candidate_component_count_after": len(output.components),
            "candidate_alternative_count_before": sum(
                len(row.alternatives) for row in graph.components
            ),
            "candidate_alternative_count_after": sum(
                len(row.alternatives) for row in output.components
            ),
            "candidate_set_changed": False,
            "single_snapshot_publication": True,
            "single_merge_barrier": True,
            "path_candidates_created": False,
            "path_candidates_deleted": False,
            "biological_hard_thresholds_used": False,
            "truth_used": False,
            "production_caller_changed": False,
        },
    )
