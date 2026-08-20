"""Threshold-free raw-read adapter for local sphere-path inference.

Each oriented mate becomes a local placement-equivalence variable.  Every
offset licensed by at least one exact k-mer anchor is retained; repeated
coordinates remain alternatives of the same variable, so one physical read is
never counted once per possible placement.  Reconvergent read/major differences
become local path-event variables connected to placements by sparse,
quality-aware relations.

The major path supplies local coordinates only.  No truth sequence, reference
candidate list, minimum read count, coordinate vote fraction or presence
threshold is used.  Reads without a bounded reconvergent event remain explicit
residual observations.
"""

from __future__ import annotations

import hashlib
import math
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, replace
from itertools import groupby

from pilot import reverse_complement

from .local_equivalence_merger import (
    BoundarySignature,
    EvidenceAtom,
    LocalEquivalenceComponent,
    LocalEquivalenceMergeResult,
    LocalEvidenceOpinion,
    LocalInconsistencyEvent,
    LocalPathAlternative,
    SparseCompatibilityRelation,
    merge_local_equivalence_opinions,
)
from .solver import PairObservation
from .sphere_automaton import sequence_to_kmer_walk


def _digest(value: str) -> str:
    return hashlib.sha256(value.encode("ascii")).hexdigest()[:16]


def _spell(walk: tuple[str, ...]) -> str:
    return walk[0] + "".join(node[-1] for node in walk[1:])


def _phreds(quality: str, length: int, fallback: int) -> tuple[int, ...]:
    if len(quality) != length or any(ord(char) < 33 or ord(char) > 126 for char in quality):
        return (fallback,) * length
    return tuple(ord(char) - 33 for char in quality)


def _log_match_odds(phred: int) -> float:
    error = 10 ** (-phred / 10)
    return math.log(max(1e-12, 1.0 - error) / 0.25)


def _log_event_odds(phreds: tuple[int, ...]) -> float:
    value = 0.0
    for phred in phreds:
        error = 10 ** (-phred / 10)
        value += math.log(
            max(1e-12, 1.0 - error) / max(1e-12, error / 3.0)
        )
    return value


@dataclass(frozen=True)
class RawReadSoftFactorConfig:
    kmer: int = 20
    path_start: int = 120
    path_end: int = 480
    fallback_phred: int = 20

    def __post_init__(self) -> None:
        if self.kmer < 1:
            raise ValueError("k-mer length must be positive")
        if not 0 <= self.path_start < self.path_end:
            raise ValueError("path interval must be increasing")
        if self.path_end - self.path_start < self.kmer:
            raise ValueError("path interval must contain a k-mer")
        if not 0 <= self.fallback_phred <= 93:
            raise ValueError("fallback phred must lie in [0, 93]")


@dataclass(frozen=True, order=True)
class RawReadWalk:
    observation_id: str
    molecule_id: str
    mate: str
    sequence: str
    quality: str
    sphere_walk: tuple[str, ...]


@dataclass(frozen=True, order=True)
class RawReadPlacement:
    placement_id: str
    observation_id: str
    offset: int | None
    matching_kmer_count: int
    anchor_log_weight: float
    event_ids: tuple[str, ...]
    status: str


@dataclass(frozen=True, order=True)
class RawReadResidual:
    residual_id: str
    observation_id: str
    placement_id: str
    reason: str
    read_start: int
    read_end: int


@dataclass(frozen=True, order=True)
class RawPartialPathlet:
    """One coordinate-lifted, possibly one-sided non-major read interval."""

    pathlet_id: str
    observation_id: str
    placement_id: str
    start_coordinate: int
    end_coordinate: int
    observed_walk: tuple[str, ...]
    left_major_anchor: bool
    right_major_anchor: bool
    divergent_read_bases: tuple[int, ...]
    quality_log_odds: float


@dataclass(frozen=True, order=True)
class RawOrderedPathCover:
    """A concrete local walk jointly covered by one or more partial pathlets."""

    cover_id: str
    start_coordinate: int
    end_coordinate: int
    observed_walk: tuple[str, ...]
    pathlet_ids: tuple[str, ...]
    observation_ids: tuple[str, ...]
    placement_ids: tuple[str, ...]
    join_kinds: tuple[str, ...]


@dataclass(frozen=True, order=True)
class RawPathEventProposal:
    event_id: str
    component_id: str
    observation_id: str
    placement_id: str
    alternative_id: str
    start_coordinate: int
    end_coordinate: int
    major_walk: tuple[str, ...]
    observed_walk: tuple[str, ...]
    divergent_read_bases: tuple[int, ...]
    quality_log_odds: float
    source_pathlet_ids: tuple[str, ...] = ()
    construction: str = "single_read_bounded"


@dataclass(frozen=True)
class RawReadSoftFactorGraph:
    components: tuple[LocalEquivalenceComponent, ...]
    events: tuple[LocalInconsistencyEvent, ...]
    opinions: tuple[LocalEvidenceOpinion, ...]
    reads: tuple[RawReadWalk, ...]
    placements: tuple[RawReadPlacement, ...]
    pathlets: tuple[RawPartialPathlet, ...]
    covers: tuple[RawOrderedPathCover, ...]
    proposals: tuple[RawPathEventProposal, ...]
    residuals: tuple[RawReadResidual, ...]
    audit: dict

    def to_dict(self) -> dict:
        return {
            "components": [asdict(row) for row in self.components],
            "events": [asdict(row) for row in self.events],
            "opinions": [asdict(row) for row in self.opinions],
            "reads": [asdict(row) for row in self.reads],
            "placements": [asdict(row) for row in self.placements],
            "pathlets": [asdict(row) for row in self.pathlets],
            "covers": [asdict(row) for row in self.covers],
            "proposals": [asdict(row) for row in self.proposals],
            "residuals": [asdict(row) for row in self.residuals],
            "audit": self.audit,
        }


@dataclass(frozen=True)
class RawReadSoftFactorResult:
    graph: RawReadSoftFactorGraph
    merge: LocalEquivalenceMergeResult

    @property
    def components(self) -> tuple[LocalEquivalenceComponent, ...]:
        return self.graph.components

    @property
    def events(self) -> tuple[LocalInconsistencyEvent, ...]:
        return self.graph.events

    @property
    def opinions(self) -> tuple[LocalEvidenceOpinion, ...]:
        return self.graph.opinions

    @property
    def reads(self) -> tuple[RawReadWalk, ...]:
        return self.graph.reads

    @property
    def placements(self) -> tuple[RawReadPlacement, ...]:
        return self.graph.placements

    @property
    def pathlets(self) -> tuple[RawPartialPathlet, ...]:
        return self.graph.pathlets

    @property
    def covers(self) -> tuple[RawOrderedPathCover, ...]:
        return self.graph.covers

    @property
    def proposals(self) -> tuple[RawPathEventProposal, ...]:
        return self.graph.proposals

    @property
    def residuals(self) -> tuple[RawReadResidual, ...]:
        return self.graph.residuals

    @property
    def audit(self) -> dict:
        return self.graph.audit

    def to_dict(self) -> dict:
        return {**self.graph.to_dict(), "merge": self.merge.to_dict()}


def _oriented_reads(pairs: list[PairObservation], k: int) -> tuple[RawReadWalk, ...]:
    output = []
    for pair in pairs:
        rows = (
            ("r1", pair.r1.upper(), pair.q1),
            ("r2", reverse_complement(pair.r2.upper()), pair.q2[::-1]),
        )
        for mate, sequence, quality in rows:
            if len(sequence) < k or set(sequence) - set("ACGT"):
                continue
            observation_id = f"{pair.pair_id}:{mate}"
            output.append(RawReadWalk(
                observation_id,
                pair.pair_id,
                mate,
                sequence,
                quality,
                sequence_to_kmer_walk(sequence, k),
            ))
    return tuple(sorted(output))


def _candidate_offsets(
    walk: tuple[str, ...], major_positions: dict[str, tuple[int, ...]]
) -> tuple[int, ...]:
    return tuple(sorted({
        major_position - read_position
        for read_position, node in enumerate(walk)
        for major_position in major_positions.get(node, ())
    }))


def _matching_nodes(
    walk: tuple[str, ...], major_walk: tuple[str, ...], offset: int
) -> tuple[int, ...]:
    return tuple(
        read_position
        for read_position, node in enumerate(walk)
        if 0 <= offset + read_position < len(major_walk)
        and node == major_walk[offset + read_position]
    )


def _anchor_log_weight(
    read: RawReadWalk,
    major_sequence: str,
    offset: int,
    fallback_phred: int,
) -> float:
    phreds = _phreds(read.quality, len(read.sequence), fallback_phred)
    return sum(
        _log_match_odds(phreds[read_position])
        for read_position, base in enumerate(read.sequence)
        if 0 <= offset + read_position < len(major_sequence)
        and base == major_sequence[offset + read_position]
    )


def _false_runs(values: tuple[bool, ...]) -> tuple[tuple[int, int], ...]:
    output = []
    for selected, rows in groupby(enumerate(values), key=lambda row: row[1]):
        indices = [index for index, _ in rows]
        if not selected:
            output.append((indices[0], indices[-1] + 1))
    return tuple(output)


def _partial_pathlets(
    read: RawReadWalk,
    placement_id: str,
    offset: int,
    major_walk: tuple[str, ...],
    fallback_phred: int,
) -> tuple[tuple[RawPartialPathlet, ...], tuple[RawReadResidual, ...]]:
    inside_positions = tuple(
        index for index in range(len(read.sphere_walk))
        if 0 <= offset + index < len(major_walk)
    )
    if not inside_positions:
        return (), ()
    inside_start = inside_positions[0]
    inside_end = inside_positions[-1] + 1
    matches = tuple(
        read.sphere_walk[index] == major_walk[offset + index]
        for index in range(inside_start, inside_end)
    )
    pathlets = []
    residuals = []
    phreds = _phreds(read.quality, len(read.sequence), fallback_phred)
    for relative_start, relative_end in _false_runs(matches):
        start = inside_start + relative_start
        end = inside_start + relative_end
        left_anchored = relative_start > 0 and matches[relative_start - 1]
        right_anchored = relative_end < len(matches) and matches[relative_end]
        left = start - 1 if left_anchored else start
        right = end if right_anchored else end - 1
        start_coordinate = offset + left
        end_coordinate = offset + right
        observed_walk = read.sphere_walk[left : right + 1]
        expected_walk = major_walk[start_coordinate : end_coordinate + 1]
        observed_sequence = _spell(observed_walk)
        expected_sequence = _spell(expected_walk)
        divergent = tuple(
            left + index
            for index, (observed, expected) in enumerate(
                zip(observed_sequence, expected_sequence, strict=True)
            )
            if observed != expected
        )
        if not divergent:
            continue
        pathlet_key = (
            f"{read.observation_id}:{placement_id}:{start_coordinate}:"
            f"{end_coordinate}:{'|'.join(observed_walk)}"
        )
        pathlets.append(RawPartialPathlet(
            f"pathlet:{_digest(pathlet_key)}",
            read.observation_id,
            placement_id,
            start_coordinate,
            end_coordinate,
            observed_walk,
            left_anchored,
            right_anchored,
            divergent,
            _log_event_odds(tuple(
                phreds[position] for position in divergent
                if 0 <= position < len(phreds)
            )),
        ))
        if not (left_anchored and right_anchored):
            residuals.append(RawReadResidual(
                f"residual:{_digest(f'{read.observation_id}:{placement_id}:{start}:{end}')}",
                read.observation_id,
                placement_id,
                "difference_not_bounded_by_two_exact_sphere_anchors",
                start,
                end,
            ))
    return tuple(pathlets), tuple(residuals)


@dataclass(frozen=True)
class _CoverState:
    start_coordinate: int
    end_coordinate: int
    observed_walk: tuple[str, ...]
    pathlet_ids: frozenset[str]
    right_major_anchor: bool
    join_kinds: tuple[str, ...]


def _join_pathlet(
    state: _CoverState, pathlet: RawPartialPathlet
) -> tuple[_CoverState, str] | None:
    """Extend a lifted path by overlap or one directly observed sphere shift."""
    if (
        pathlet.start_coordinate < state.start_coordinate
        or pathlet.start_coordinate > state.end_coordinate + 1
        or pathlet.end_coordinate < state.end_coordinate
        or pathlet.pathlet_id in state.pathlet_ids
    ):
        return None
    if pathlet.start_coordinate <= state.end_coordinate:
        overlap = state.end_coordinate - pathlet.start_coordinate + 1
        if state.observed_walk[-overlap:] != pathlet.observed_walk[:overlap]:
            return None
        suffix = pathlet.observed_walk[overlap:]
        join_kind = "coordinate_overlap"
    else:
        if state.observed_walk[-1][1:] != pathlet.observed_walk[0][:-1]:
            return None
        suffix = pathlet.observed_walk
        join_kind = "sphere_shift"
    if not suffix and not pathlet.right_major_anchor:
        return None
    return (
        _CoverState(
            state.start_coordinate,
            max(state.end_coordinate, pathlet.end_coordinate),
            state.observed_walk + suffix,
            state.pathlet_ids | {pathlet.pathlet_id},
            state.right_major_anchor or pathlet.right_major_anchor,
            state.join_kinds + (join_kind,),
        ),
        join_kind,
    )


def _ordered_path_covers(
    pathlets: tuple[RawPartialPathlet, ...],
) -> tuple[tuple[RawOrderedPathCover, ...], dict]:
    """Compose concrete, locally observed A->...->C path covers.

    The search starts only at an exact major anchor and stops at the first
    compatible exact reconvergence.  States are quotient-compressed by lifted
    interval and concrete sphere walk; provenance is unioned after structural
    discovery rather than multiplied as read subsets.
    """
    by_id = {row.pathlet_id: row for row in pathlets}
    seeds = [row for row in pathlets if row.left_major_anchor]
    states: dict[tuple, _CoverState] = {}
    provenance: dict[tuple, set[str]] = defaultdict(set)
    frontier = []
    for row in seeds:
        state = _CoverState(
            row.start_coordinate,
            row.end_coordinate,
            row.observed_walk,
            frozenset({row.pathlet_id}),
            row.right_major_anchor,
            (),
        )
        key = (
            state.start_coordinate,
            state.end_coordinate,
            state.observed_walk,
            state.right_major_anchor,
        )
        provenance[key].add(row.pathlet_id)
        if key not in states:
            states[key] = state
            frontier.append(key)

    completed_keys = set()
    expanded = 0
    shift_joins = 0
    overlap_joins = 0
    while frontier:
        key = frontier.pop(0)
        state = states[key]
        if state.right_major_anchor:
            completed_keys.add(key)
            continue
        for pathlet in pathlets:
            joined = _join_pathlet(state, pathlet)
            if joined is None:
                continue
            following, join_kind = joined
            following_key = (
                following.start_coordinate,
                following.end_coordinate,
                following.observed_walk,
                following.right_major_anchor,
            )
            provenance[following_key].update(provenance[key])
            provenance[following_key].add(pathlet.pathlet_id)
            if following_key in states:
                continue
            states[following_key] = following
            frontier.append(following_key)
            expanded += 1
            shift_joins += join_kind == "sphere_shift"
            overlap_joins += join_kind == "coordinate_overlap"

    covers = []
    for key in sorted(completed_keys):
        state = states[key]
        selected_ids = tuple(sorted(provenance[key]))
        selected = [by_id[pathlet_id] for pathlet_id in selected_ids]
        cover_key = (
            f"{state.start_coordinate}:{state.end_coordinate}:"
            f"{'|'.join(state.observed_walk)}:{','.join(selected_ids)}"
        )
        covers.append(RawOrderedPathCover(
            f"cover:{_digest(cover_key)}",
            state.start_coordinate,
            state.end_coordinate,
            state.observed_walk,
            selected_ids,
            tuple(sorted({row.observation_id for row in selected})),
            tuple(sorted({row.placement_id for row in selected})),
            state.join_kinds,
        ))
    unique = {
        (
            row.start_coordinate,
            row.end_coordinate,
            row.observed_walk,
            row.pathlet_ids,
        ): row
        for row in covers
    }
    covers_tuple = tuple(sorted(unique.values()))
    return covers_tuple, {
        "path_cover_state_count": len(states),
        "path_cover_expanded_state_count": expanded,
        "path_cover_shift_join_count": shift_joins,
        "path_cover_overlap_join_count": overlap_joins,
        "path_cover_count": len(covers_tuple),
        "multi_read_path_cover_count": sum(
            len(row.observation_ids) > 1 for row in covers_tuple
        ),
        "maximum_pathlets_per_cover": max(
            (len(row.pathlet_ids) for row in covers_tuple), default=0
        ),
        "global_path_combinations_materialized": False,
    }


def _cover_proposals(
    covers: tuple[RawOrderedPathCover, ...],
    pathlets: tuple[RawPartialPathlet, ...],
    major_walk: tuple[str, ...],
) -> tuple[RawPathEventProposal, ...]:
    by_id = {row.pathlet_id: row for row in pathlets}
    output = []
    for cover in covers:
        major = major_walk[cover.start_coordinate : cover.end_coordinate + 1]
        if (
            len(major) != len(cover.observed_walk)
            or not major
            or cover.observed_walk == major
            or cover.observed_walk[0] != major[0]
            or cover.observed_walk[-1] != major[-1]
        ):
            continue
        event_key = (
            f"{cover.start_coordinate}:{cover.end_coordinate}:"
            f"{major[0]}:{major[-1]}"
        )
        component_id = f"path-event:{_digest(event_key)}"
        event_id = f"inconsistency:{_digest(event_key)}"
        alternative_id = f"walk:{_digest('|'.join(cover.observed_walk))}"
        selected = [by_id[pathlet_id] for pathlet_id in cover.pathlet_ids]
        by_placement: dict[str, list[RawPartialPathlet]] = defaultdict(list)
        for row in selected:
            by_placement[row.placement_id].append(row)
        for placement_id, rows in sorted(by_placement.items()):
            observation_id = rows[0].observation_id
            output.append(RawPathEventProposal(
                event_id,
                component_id,
                observation_id,
                placement_id,
                alternative_id,
                cover.start_coordinate,
                cover.end_coordinate,
                major,
                cover.observed_walk,
                tuple(sorted({
                    position for row in rows for position in row.divergent_read_bases
                })),
                sum(row.quality_log_odds for row in rows),
                tuple(sorted(row.pathlet_id for row in rows)),
                (
                    "single_read_bounded"
                    if len(cover.observation_ids) == 1
                    else "multi_read_ordered_path_cover"
                ),
            ))
    return tuple(sorted(set(output)))


def extract_raw_read_soft_factor_graph(
    pairs: list[PairObservation],
    major_context: str,
    config: RawReadSoftFactorConfig | None = None,
) -> RawReadSoftFactorGraph:
    """Extract the local factor graph without running any joint inference."""
    config = config or RawReadSoftFactorConfig()
    if config.path_end > len(major_context):
        raise ValueError("path interval lies outside the major context")
    major_sequence = major_context[config.path_start : config.path_end]
    major_walk = sequence_to_kmer_walk(major_sequence, config.kmer)
    positions: dict[str, list[int]] = defaultdict(list)
    for position, node in enumerate(major_walk):
        positions[node].append(position)
    major_positions = {node: tuple(rows) for node, rows in positions.items()}
    reads = _oriented_reads(pairs, config.kmer)

    placement_components = []
    placements = []
    pathlets = []
    residuals = []
    placement_alternatives: dict[str, tuple[LocalPathAlternative, ...]] = {}
    for read in reads:
        offsets = _candidate_offsets(read.sphere_walk, major_positions)
        raw_rows = []
        if offsets:
            for offset in offsets:
                matches = _matching_nodes(read.sphere_walk, major_walk, offset)
                raw_rows.append((
                    offset,
                    matches,
                    _anchor_log_weight(
                        read, major_sequence, offset, config.fallback_phred
                    ),
                ))
        else:
            raw_rows.append((None, (), 0.0))
        maximum_anchor_weight = max(row[2] for row in raw_rows)
        alternatives = []
        read_placements = []
        for offset, matches, anchor_weight in raw_rows:
            label = "unplaced" if offset is None else f"offset:{offset}"
            placement_id = f"placement:{_digest(f'{read.observation_id}:{label}') }"
            pathlet_rows = ()
            residual_rows = ()
            if offset is not None:
                pathlet_rows, residual_rows = _partial_pathlets(
                    read, placement_id, offset, major_walk, config.fallback_phred
                )
                pathlets.extend(pathlet_rows)
                residuals.extend(residual_rows)
            alternatives.append(LocalPathAlternative(
                placement_id,
                read.sphere_walk,
                (label,),
                anchor_weight - maximum_anchor_weight,
                (read.observation_id,),
            ))
            read_placements.append(RawReadPlacement(
                placement_id,
                read.observation_id,
                offset,
                len(matches),
                anchor_weight - maximum_anchor_weight,
                (),
                "unplaced" if offset is None else "coordinate_alternative",
            ))
        component_id = f"read-placement:{_digest(read.observation_id)}"
        placement_alternatives[read.observation_id] = tuple(sorted(alternatives))
        placement_components.append(LocalEquivalenceComponent(
            component_id,
            BoundarySignature(
                f"observation:{read.observation_id}",
                0,
                len(read.sphere_walk) - 1,
                read.sphere_walk[0],
                read.sphere_walk[-1],
            ),
            tuple(sorted(alternatives)),
        ))
        placements.extend(read_placements)

    pathlets_tuple = tuple(sorted(set(pathlets)))
    covers, cover_audit = _ordered_path_covers(pathlets_tuple)
    proposals = _cover_proposals(covers, pathlets_tuple, major_walk)
    event_ids_by_placement: dict[str, set[str]] = defaultdict(set)
    for proposal in proposals:
        event_ids_by_placement[proposal.placement_id].add(proposal.event_id)
    placements = [
        replace(
            row,
            event_ids=tuple(sorted(event_ids_by_placement[row.placement_id])),
        )
        for row in placements
    ]
    proposals_by_observation: dict[str, list[RawPathEventProposal]] = defaultdict(list)
    for proposal in proposals:
        proposals_by_observation[proposal.observation_id].append(proposal)
    proposals_by_component: dict[str, list[RawPathEventProposal]] = defaultdict(list)
    for proposal in proposals:
        proposals_by_component[proposal.component_id].append(proposal)
    event_components = []
    events = []
    for component_id, rows in sorted(proposals_by_component.items()):
        first = rows[0]
        alternatives = {
            "major": LocalPathAlternative("major", first.major_walk)
        }
        for row in rows:
            previous = alternatives.get(row.alternative_id)
            alternative = LocalPathAlternative(
                row.alternative_id,
                row.observed_walk,
                source_ids=(row.observation_id,),
            )
            if previous is not None and previous.sphere_walk != alternative.sphere_walk:
                raise ValueError("event alternative id collision")
            if previous is None:
                alternatives[row.alternative_id] = alternative
            else:
                alternatives[row.alternative_id] = LocalPathAlternative(
                    previous.alternative_id,
                    previous.sphere_walk,
                    previous.coordinate_labels,
                    previous.prior_log_weight,
                    tuple(sorted(set(previous.source_ids + alternative.source_ids))),
                )
        event_components.append(LocalEquivalenceComponent(
            component_id,
            BoundarySignature(
                "major-local-path",
                first.start_coordinate,
                first.end_coordinate,
                first.major_walk[0],
                first.major_walk[-1],
            ),
            tuple(sorted(alternatives.values())),
        ))
        events.append(LocalInconsistencyEvent(first.event_id, component_id))

    event_component_by_id = {
        row.component_id: row for row in event_components
    }
    placement_component_by_observation = {
        read.observation_id: component
        for read, component in zip(reads, placement_components, strict=True)
    }
    opinions = []
    for read in reads:
        relations = []
        for component_id, rows in sorted(proposals_by_component.items()):
            selected = [row for row in rows if row.observation_id == read.observation_id]
            if not selected:
                continue
            by_placement: dict[str, list[RawPathEventProposal]] = defaultdict(list)
            for row in selected:
                by_placement[row.placement_id].append(row)
            pair_weights = []
            for placement in placement_alternatives[read.observation_id]:
                placement_proposals = by_placement.get(placement.alternative_id, ())
                supported = {
                    row.alternative_id for row in placement_proposals
                }
                strength = max(
                    (row.quality_log_odds for row in placement_proposals),
                    default=0.0,
                )
                for event_alternative in event_component_by_id[component_id].alternatives:
                    weight = 0.0
                    if (
                        placement_proposals
                        and event_alternative.alternative_id not in supported
                    ):
                        weight = -strength
                    pair_weights.append((
                        placement.alternative_id,
                        event_alternative.alternative_id,
                        weight,
                    ))
            relations.append(SparseCompatibilityRelation(
                relation_id=f"raw-read:{_digest(f'{read.observation_id}:{component_id}')}",
                left_component_id=placement_component_by_observation[
                    read.observation_id
                ].component_id,
                right_component_id=component_id,
                pair_log_weights=tuple(sorted(pair_weights)),
            ))
        opinions.append(LocalEvidenceOpinion(
            opinion_id=f"raw-read:{read.observation_id}",
            plugin_id="raw-read-soft-factor",
            applicability="informative" if relations else "unresolved",
            evidence_atoms=(EvidenceAtom(
                f"{read.observation_id}:sequence-and-quality",
                read.molecule_id,
                f"{read.mate}_sequence_and_quality",
            ),),
            relations=tuple(relations),
        ))

    components = tuple(sorted((*placement_components, *event_components), key=lambda row: row.component_id))
    events_tuple = tuple(sorted(events))
    opinions_tuple = tuple(sorted(opinions))
    placements_tuple = tuple(sorted(placements))
    residuals_tuple = tuple(sorted(set(residuals)))
    placement_counts = Counter(
        row.observation_id for row in placements_tuple
    )
    unplaced_observations = {
        row.observation_id for row in placements_tuple if row.offset is None
    }
    return RawReadSoftFactorGraph(
        components,
        events_tuple,
        opinions_tuple,
        reads,
        placements_tuple,
        pathlets_tuple,
        covers,
        proposals,
        residuals_tuple,
        {
            "read_count": len(reads),
            "read_placement_component_count": len(placement_components),
            "placement_count": len(placements_tuple),
            "multi_coordinate_read_count": sum(
                count > 1 for count in placement_counts.values()
            ),
            "unplaced_read_count": len(unplaced_observations),
            "partial_pathlet_count": len(pathlets_tuple),
            "one_sided_partial_pathlet_count": sum(
                not (row.left_major_anchor and row.right_major_anchor)
                for row in pathlets_tuple
            ),
            "path_event_component_count": len(event_components),
            "path_event_alternative_count": sum(
                len(row.alternatives) - 1 for row in event_components
            ),
            "proposal_count": len(proposals),
            "residual_count": len(residuals_tuple),
            "biological_hard_thresholds_used": False,
            "minimum_read_support_used": False,
            "coordinate_vote_threshold_used": False,
            "truth_used": False,
            "reference_candidate_count": 0,
            "global_cartesian_product_materialized": False,
            "rank_pruning_used": False,
            **cover_audit,
        },
    )


def build_raw_read_soft_factors(
    pairs: list[PairObservation],
    major_context: str,
    config: RawReadSoftFactorConfig | None = None,
) -> RawReadSoftFactorResult:
    """Build and exactly merge raw-read local factors for small oracle cases."""
    graph = extract_raw_read_soft_factor_graph(pairs, major_context, config)
    # Raw-read opinions currently constrain placement/path alternatives only.
    # Their inconsistency-cause variables have no state weights or couplings,
    # so summing each independent six-state domain contributes the same
    # constant to every path assignment.  Keep those events in ``graph`` for
    # provenance/audit, but integrate the inactive nuisance variables out of
    # this exact small-case oracle instead of materializing their Cartesian
    # product.
    merge = merge_local_equivalence_opinions(
        graph.components, (), graph.opinions
    )
    return RawReadSoftFactorResult(graph, merge)


def raw_soft_factors_accept_sequence(
    result: RawReadSoftFactorResult,
    sequence: str,
    *,
    path_start: int = 0,
    kmer: int = 20,
) -> bool:
    """Post-hoc check that every truth divergence has a retained local walk.

    This evaluator is intentionally separate from adapter construction.  It may
    be used with a truth sequence only after the threshold-free state is frozen.
    """
    truth_walk = sequence_to_kmer_walk(sequence, kmer)
    event_components = {
        row.component_id: row
        for row in result.components if row.component_id.startswith("path-event:")
    }
    if not event_components:
        return False
    matched = False
    for component in event_components.values():
        start = component.boundary.start_coordinate - path_start
        end = component.boundary.end_coordinate - path_start
        if start < 0 or end >= len(truth_walk):
            continue
        expected = truth_walk[start : end + 1]
        for alternative in component.alternatives:
            posterior = result.merge.component_posterior(component.component_id).get(
                alternative.alternative_id, 0.0
            )
            if alternative.sphere_walk == expected and posterior > 0.0:
                matched = True
    return matched
