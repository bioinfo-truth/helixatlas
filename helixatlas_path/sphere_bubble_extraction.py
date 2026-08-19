"""Compile real pair-independent sphere evidence into auditable bubble events.

Event proposal uses oriented reads without mate linkage.  Exact read duplicates
collapse by content.  Local relations require co-observation on one read; paired
relations are added separately and can only connect already extracted events.
"""

from __future__ import annotations

import hashlib
import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from itertools import combinations, pairwise

from pilot import reverse_complement

from .solver import PairObservation
from .sphere_automaton import sequence_to_kmer_walk
from .sphere_evidence import PairIndependentSphereEvidence, SphereEvidenceConfig
from .resolution_equivalence import ResolutionPathEquivalence
from .sphere_joint_denoise import SphereBubbleEvent, SphereBubblePathRelation


@dataclass(frozen=True)
class BubbleExtractionConfig:
    fallback_phred: int = 20
    minimum_anchor_kmers: int = 2
    minimum_offset_vote_fraction: float = 0.80
    minimum_coordinate_vote_fraction: float = 1.0
    minimum_factor_edge_read_support: int = 2
    # Compatibility-only input for frozen V21m/V21n contracts.  Complete-read
    # support is not an extraction criterion after V21o.
    minimum_complete_supporting_reads: int | None = None
    maximum_events: int = 64
    maximum_relations: int = 128
    maximum_observation_states: int = 512

    def __post_init__(self) -> None:
        if not 0 <= self.fallback_phred <= 93:
            raise ValueError("fallback Phred must lie in [0, 93]")
        if self.minimum_anchor_kmers < 1:
            raise ValueError("minimum anchor count must be positive")
        if not 0.5 < self.minimum_offset_vote_fraction <= 1:
            raise ValueError("offset vote fraction must lie in (0.5, 1]")
        if not 0.5 < self.minimum_coordinate_vote_fraction <= 1:
            raise ValueError("coordinate vote fraction must lie in (0.5, 1]")
        if min(
            self.minimum_factor_edge_read_support,
            self.maximum_events,
            self.maximum_relations,
            self.maximum_observation_states,
        ) < 1:
            raise ValueError("extraction bounds must be positive")
        if (
            self.minimum_complete_supporting_reads is not None
            and self.minimum_complete_supporting_reads < 1
        ):
            raise ValueError("legacy complete-read support must be positive")


@dataclass(frozen=True, order=True)
class ObservedFactorPathlet:
    """One unique read's exact, coordinate-lifted interval on a linear factor."""

    read_id: str
    factor_start_edge: int
    factor_end_edge: int
    read_start_edge: int
    coordinate_start: int

    @property
    def edge_count(self) -> int:
        return self.factor_end_edge - self.factor_start_edge


@dataclass(frozen=True, order=True)
class ObservedFactorCover:
    """All observed pathlets supporting one factor-coordinate explanation."""

    coordinate_start: int
    pathlets: tuple[ObservedFactorPathlet, ...]
    edge_read_support: tuple[int, ...]
    minimum_required_support: int

    @property
    def complete(self) -> bool:
        return bool(self.edge_read_support) and all(
            support >= self.minimum_required_support
            for support in self.edge_read_support
        )


@dataclass(frozen=True, order=True)
class ObservedFactorCoverClass:
    """A symbolic set of local cover explanations; never a ranked path list."""

    factor_id: str
    factor_edge_count: int
    alternatives: tuple[ObservedFactorCover, ...]
    status: str
    unanchored_pathlet_count: int = 0

    @property
    def complete_alternatives(self) -> tuple[ObservedFactorCover, ...]:
        return tuple(row for row in self.alternatives if row.complete)


@dataclass(frozen=True, order=True)
class ExtractedSphereBubbleEvent:
    event_id: str
    factor_id: str
    coordinate_start: int
    factor_edge_count: int
    alternate_sequence_sha256: str
    major_sequence_sha256: str
    divergent_offsets: tuple[int, ...]
    supporting_read_ids: tuple[str, ...]
    major_supporting_read_ids: tuple[str, ...]
    alternate_phred: tuple[int, ...]
    joint_likelihood_eligible: bool

    @property
    def alternate_support(self) -> int:
        return len(self.supporting_read_ids)

    @property
    def major_support(self) -> int:
        return len(self.major_supporting_read_ids)

    def sphere_event(self) -> SphereBubbleEvent:
        if not self.joint_likelihood_eligible:
            raise ValueError("compound or incomplete event is not V21l eligible")
        return SphereBubbleEvent(
            self.event_id,
            self.major_support,
            self.alternate_support,
            self.alternate_phred,
            self.supporting_read_ids,
        )


@dataclass(frozen=True, order=True)
class ExtractedSphereBubbleRelation:
    relation_id: str
    relation_type: str
    event_ids: tuple[str, ...]
    shared_read_ids: tuple[str, ...] = ()
    paired_fragment_ids: tuple[str, ...] = ()

    def sphere_relation(self) -> SphereBubblePathRelation:
        return SphereBubblePathRelation(
            self.relation_id,
            self.event_ids,
            self.shared_read_ids,
            len(self.paired_fragment_ids),
        )


@dataclass(frozen=True, order=True)
class AbstainedSphereFactor:
    factor_id: str
    factor_edge_count: int
    reason: str


@dataclass(frozen=True)
class SphereBubbleExtractionResult:
    events: tuple[ExtractedSphereBubbleEvent, ...]
    local_relations: tuple[ExtractedSphereBubbleRelation, ...]
    paired_relations: tuple[ExtractedSphereBubbleRelation, ...]
    abstained_factors: tuple[AbstainedSphereFactor, ...]
    semantic_sha256: str
    audit: dict


@dataclass(frozen=True)
class _OrientedRead:
    read_id: str
    sequence: str
    phred: tuple[int, ...]
    walk: tuple[str, ...]
    offset: int | None


def _digest(label: str, *parts: object) -> str:
    payload = json.dumps(parts, separators=(",", ":"), sort_keys=True)
    return f"{label}:{hashlib.sha256(payload.encode('utf-8')).hexdigest()[:20]}"


def _phred(quality: str, length: int, fallback: int) -> tuple[int, ...]:
    if len(quality) != length or any(not 33 <= ord(value) <= 126 for value in quality):
        return (fallback,) * length
    return tuple(ord(value) - 33 for value in quality)


def _major_positions(major_walk: tuple[str, ...]) -> dict[str, tuple[int, ...]]:
    rows: dict[str, list[int]] = defaultdict(list)
    for index, node in enumerate(major_walk):
        rows[node].append(index)
    return {node: tuple(values) for node, values in rows.items()}


def _project_offset(
    walk: tuple[str, ...],
    positions: dict[str, tuple[int, ...]],
    config: BubbleExtractionConfig,
) -> int | None:
    votes = Counter(
        values[0] - read_position
        for read_position, node in enumerate(walk)
        if len(values := positions.get(node, ())) == 1
    )
    if not votes:
        return None
    best = votes.most_common()
    top_count = best[0][1]
    if sum(count == top_count for _offset, count in best) != 1:
        return None
    if top_count < config.minimum_anchor_kmers:
        return None
    if top_count / sum(votes.values()) < config.minimum_offset_vote_fraction:
        return None
    return best[0][0]


def _read_rows(
    pairs: list[PairObservation],
    major_context: str,
    kmer: int,
    config: BubbleExtractionConfig,
    resolution_offsets: dict[tuple[str, ...], int] | None = None,
) -> tuple[tuple[_OrientedRead, ...], tuple[tuple[str, str, str], ...], dict]:
    major_walk = sequence_to_kmer_walk(major_context, kmer)
    positions = _major_positions(major_walk)
    unique: dict[str, _OrientedRead] = {}
    labels: dict[str, set[str]] = defaultdict(set)
    fragments = set()
    for pair in pairs:
        oriented = (
            ("R1", pair.r1, pair.q1),
            ("R2", reverse_complement(pair.r2), pair.q2[::-1]),
        )
        read_ids = []
        for mate, sequence, quality in oriented:
            phred = _phred(quality, len(sequence), config.fallback_phred)
            read_id = _digest("read", sequence, phred)
            walk = sequence_to_kmer_walk(sequence, kmer)
            direct_offset = _project_offset(walk, positions, config)
            unique.setdefault(
                read_id,
                _OrientedRead(
                    read_id,
                    sequence,
                    phred,
                    walk,
                    (
                        resolution_offsets.get(walk, direct_offset)
                        if resolution_offsets is not None
                        else direct_offset
                    ),
                ),
            )
            labels[read_id].add(f"{pair.pair_id}/{mate}")
            read_ids.append(read_id)
        fragment_id = _digest("fragment", *sorted(read_ids))
        fragments.add((fragment_id, read_ids[0], read_ids[1]))
    return (
        tuple(sorted(unique.values(), key=lambda row: row.read_id)),
        tuple(sorted(fragments)),
        {
            "raw_read_count": 2 * len(pairs),
            "unique_read_count": len(unique),
            "exact_duplicate_read_count": 2 * len(pairs) - len(unique),
            "read_provenance": {
                read_id: sorted(values) for read_id, values in sorted(labels.items())
            },
        },
    )


def _linear_factor_walk(edges: tuple[tuple[str, str], ...]) -> tuple[str, ...] | None:
    successors: dict[str, list[str]] = defaultdict(list)
    indegree = Counter()
    nodes = set()
    for left, right in edges:
        successors[left].append(right)
        indegree[right] += 1
        nodes.update((left, right))
    starts = [node for node in nodes if indegree[node] == 0]
    if (
        len(starts) != 1
        or any(len(values) != 1 for values in successors.values())
        or any(indegree[node] > 1 for node in nodes)
    ):
        return None
    walk = [starts[0]]
    visited = set()
    while walk[-1] in successors:
        edge = (walk[-1], successors[walk[-1]][0])
        if edge in visited:
            return None
        visited.add(edge)
        walk.append(edge[1])
    return tuple(walk) if len(visited) == len(edges) else None


def _occurrences(needle: tuple[str, ...], haystack: tuple[str, ...]) -> tuple[int, ...]:
    return tuple(
        start
        for start in range(len(haystack) - len(needle) + 1)
        if haystack[start : start + len(needle)] == needle
    )


def _maximal_factor_pathlets(
    factor_walk: tuple[str, ...], read: _OrientedRead
) -> tuple[ObservedFactorPathlet, ...]:
    """Return maximal exact shared edge-runs without aligning base strings."""
    if read.offset is None or len(factor_walk) < 2 or len(read.walk) < 2:
        return ()
    factor_edges = tuple(pairwise(factor_walk))
    read_edges = tuple(pairwise(read.walk))
    positions: dict[tuple[str, str], list[int]] = defaultdict(list)
    for factor_index, edge in enumerate(factor_edges):
        positions[edge].append(factor_index)
    rows = set()
    for read_index, edge in enumerate(read_edges):
        for factor_index in positions.get(edge, ()):
            if (
                read_index > 0
                and factor_index > 0
                and read_edges[read_index - 1] == factor_edges[factor_index - 1]
            ):
                continue
            length = 1
            while (
                read_index + length < len(read_edges)
                and factor_index + length < len(factor_edges)
                and read_edges[read_index + length]
                == factor_edges[factor_index + length]
            ):
                length += 1
            rows.add(
                ObservedFactorPathlet(
                    read.read_id,
                    factor_index,
                    factor_index + length,
                    read_index,
                    read.offset + read_index - factor_index,
                )
            )
    # Retain alternate placements, but remove strictly contained runs from the
    # same read and coordinate explanation.  This is a quotient, not ranking.
    maximal = []
    for row in rows:
        if any(
            other.read_id == row.read_id
            and other.coordinate_start == row.coordinate_start
            and other.factor_start_edge <= row.factor_start_edge
            and other.factor_end_edge >= row.factor_end_edge
            and other != row
            for other in rows
        ):
            continue
        maximal.append(row)
    return tuple(sorted(maximal))


def _factor_cover_class(
    factor_id: str,
    factor_walk: tuple[str, ...] | None,
    reads: tuple[_OrientedRead, ...],
    minimum_support: int,
    factor_edge_count: int,
) -> ObservedFactorCoverClass:
    if factor_walk is None:
        return ObservedFactorCoverClass(
            factor_id,
            factor_edge_count,
            (),
            "nonlinear_multi_explanation",
        )
    pathlets = tuple(
        row
        for read in reads
        for row in _maximal_factor_pathlets(factor_walk, read)
    )
    return compile_observed_factor_cover_class(
        factor_id,
        factor_edge_count,
        pathlets,
        minimum_support,
    )


def compile_observed_factor_cover_class(
    factor_id: str,
    factor_edge_count: int,
    pathlets: tuple[ObservedFactorPathlet, ...],
    minimum_support: int = 2,
) -> ObservedFactorCoverClass:
    """Quotient observed pathlets by coordinate without selecting a winner."""
    if factor_edge_count < 1 or minimum_support < 1:
        raise ValueError("factor edge count and minimum support must be positive")
    by_coordinate: dict[int, list[ObservedFactorPathlet]] = defaultdict(list)
    for row in set(pathlets):
        if not (
            0 <= row.factor_start_edge
            < row.factor_end_edge
            <= factor_edge_count
        ):
            raise ValueError("pathlet lies outside the factor interval")
        by_coordinate[row.coordinate_start].append(row)
    alternatives = []
    for coordinate, rows in sorted(by_coordinate.items()):
        edge_support = tuple(
            len(
                {
                    row.read_id
                    for row in rows
                    if row.factor_start_edge <= edge_index < row.factor_end_edge
                }
            )
            for edge_index in range(factor_edge_count)
        )
        alternatives.append(
            ObservedFactorCover(
                coordinate,
                tuple(sorted(rows)),
                edge_support,
                minimum_support,
            )
        )
    complete = sum(row.complete for row in alternatives)
    status = (
        "unique_complete_cover"
        if complete == 1
        else "multiple_complete_covers"
        if complete > 1
        else "incomplete_local_cover"
        if alternatives
        else "no_anchored_pathlets"
    )
    return ObservedFactorCoverClass(
        factor_id,
        factor_edge_count,
        tuple(alternatives),
        status,
        0,
    )


def _resolution_offsets(
    equivalence: ResolutionPathEquivalence | None,
    path_start: int,
) -> dict[tuple[str, ...], int] | None:
    if equivalence is None:
        return None
    return {
        row.walk: path_start + row.offset
        for row in equivalence.lifted_walks
    }


def build_observed_factor_cover_classes(
    evidence: PairIndependentSphereEvidence,
    pairs: list[PairObservation],
    major_context: str,
    sphere_config: SphereEvidenceConfig | None = None,
    extraction_config: BubbleExtractionConfig | None = None,
    resolution_equivalence: ResolutionPathEquivalence | None = None,
) -> tuple[tuple[ObservedFactorCoverClass, ...], dict]:
    """Build pair-independent local covers from observed sphere pathlets."""
    sphere_config = sphere_config or SphereEvidenceConfig()
    config = extraction_config or BubbleExtractionConfig()
    reads, _fragments, read_audit = _read_rows(
        pairs,
        major_context,
        sphere_config.kmer,
        config,
        _resolution_offsets(resolution_equivalence, sphere_config.path_start),
    )
    classes = tuple(
        _factor_cover_class(
            factor.factor_id,
            _linear_factor_walk(factor.edges),
            reads,
            config.minimum_factor_edge_read_support,
            len(factor.edges),
        )
        for factor in evidence.factors
    )
    return classes, {
        **read_audit,
        "factor_cover_class_count": len(classes),
        "unique_complete_cover_count": sum(
            row.status == "unique_complete_cover" for row in classes
        ),
        "multiple_complete_cover_count": sum(
            row.status == "multiple_complete_covers" for row in classes
        ),
        "nonlinear_multi_explanation_count": sum(
            row.status == "nonlinear_multi_explanation" for row in classes
        ),
        "stored_pathlet_states": sum(
            len(cover.pathlets)
            for row in classes
            for cover in row.alternatives
        ),
        "pair_identity_used": False,
        "paths_materialized": False,
        "rank_pruning_used": False,
        "reference_candidate_count": 0,
    }


def _event_digest(
    coordinate: int, alternate: str, major: str, factor_edge_count: int
) -> str:
    return _digest("bubble", coordinate, alternate, major, factor_edge_count)


def _relation_digest(
    relation_type: str, event_ids: tuple[str, ...], evidence_ids: tuple[str, ...]
) -> str:
    return _digest(f"{relation_type}-relation", event_ids, evidence_ids)


def build_extracted_bubble_relations(
    events: tuple[ExtractedSphereBubbleEvent, ...],
    fragments: tuple[tuple[str, str, str], ...],
) -> tuple[
    tuple[ExtractedSphereBubbleRelation, ...],
    tuple[ExtractedSphereBubbleRelation, ...],
]:
    local = []
    paired_support: dict[tuple[str, str], set[str]] = defaultdict(set)
    support = {row.event_id: set(row.supporting_read_ids) for row in events}
    for left, right in combinations(events, 2):
        event_ids = tuple(sorted((left.event_id, right.event_id)))
        shared = tuple(sorted(support[left.event_id] & support[right.event_id]))
        if shared:
            local.append(
                ExtractedSphereBubbleRelation(
                    _relation_digest("local", event_ids, shared),
                    "local_same_read",
                    event_ids,
                    shared_read_ids=shared,
                )
            )
        for fragment_id, r1_id, r2_id in fragments:
            cross_support = (
                r1_id in support[left.event_id] and r2_id in support[right.event_id]
            ) or (
                r2_id in support[left.event_id] and r1_id in support[right.event_id]
            )
            if cross_support:
                paired_support[event_ids].add(fragment_id)
    paired = []
    for event_ids, fragment_ids in sorted(paired_support.items()):
        evidence_ids = tuple(sorted(fragment_ids))
        paired.append(
            ExtractedSphereBubbleRelation(
                _relation_digest("paired", event_ids, evidence_ids),
                "paired_fragment",
                event_ids,
                paired_fragment_ids=evidence_ids,
            )
        )
    return tuple(sorted(local)), tuple(sorted(paired))


def extract_sphere_bubble_evidence(
    evidence: PairIndependentSphereEvidence,
    pairs: list[PairObservation],
    major_context: str,
    sphere_config: SphereEvidenceConfig | None = None,
    extraction_config: BubbleExtractionConfig | None = None,
    resolution_equivalence: ResolutionPathEquivalence | None = None,
) -> SphereBubbleExtractionResult:
    """Extract event and relation opinions without creating a sphere path."""
    sphere_config = sphere_config or SphereEvidenceConfig()
    config = extraction_config or BubbleExtractionConfig()
    reads, fragments, read_audit = _read_rows(
        pairs,
        major_context,
        sphere_config.kmer,
        config,
        _resolution_offsets(resolution_equivalence, sphere_config.path_start),
    )
    reads_by_id = {row.read_id: row for row in reads}
    events = []
    abstained = []
    cover_classes = []
    for factor in evidence.factors:
        factor_walk = _linear_factor_walk(factor.edges)
        cover_class = _factor_cover_class(
            factor.factor_id,
            factor_walk,
            reads,
            config.minimum_factor_edge_read_support,
            len(factor.edges),
        )
        cover_classes.append(cover_class)
        if cover_class.status == "nonlinear_multi_explanation":
            abstained.append(
                AbstainedSphereFactor(
                    factor.factor_id,
                    len(factor.edges),
                    "nonlinear_multi_explanation",
                )
            )
            continue
        complete_covers = cover_class.complete_alternatives
        if not complete_covers:
            abstained.append(
                AbstainedSphereFactor(
                    factor.factor_id,
                    len(factor.edges),
                    "incomplete_local_pathlet_cover",
                )
            )
            continue
        if len(complete_covers) != 1:
            abstained.append(
                AbstainedSphereFactor(
                    factor.factor_id,
                    len(factor.edges),
                    "multiple_complete_cover_explanations",
                )
            )
            continue
        cover = complete_covers[0]
        coordinate = cover.coordinate_start
        alternate = factor_walk[0] + "".join(node[-1] for node in factor_walk[1:])
        if coordinate < 0 or coordinate + len(alternate) > len(major_context):
            abstained.append(
                AbstainedSphereFactor(
                    factor.factor_id, len(factor.edges), "event_outside_major_context"
                )
            )
            continue
        major = major_context[coordinate : coordinate + len(alternate)]
        divergent = tuple(
            index
            for index, (observed, expected) in enumerate(
                zip(alternate, major, strict=True)
            )
            if observed != expected
        )
        if not divergent:
            abstained.append(
                AbstainedSphereFactor(
                    factor.factor_id, len(factor.edges), "no_base_divergence"
                )
            )
            continue
        alternate_quality: dict[str, dict[int, int]] = defaultdict(dict)
        for pathlet in cover.pathlets:
            read = reads_by_id[pathlet.read_id]
            for offset in divergent:
                if not (
                    pathlet.factor_start_edge
                    <= offset
                    < pathlet.factor_end_edge + sphere_config.kmer
                ):
                    continue
                read_offset = (
                    pathlet.read_start_edge
                    + offset
                    - pathlet.factor_start_edge
                )
                if 0 <= read_offset < len(read.phred):
                    alternate_quality[read.read_id][offset] = read.phred[read_offset]
        supporting = tuple(sorted(alternate_quality))
        major_support = tuple(
            sorted(
                read.read_id
                for read in reads
                if read.offset is not None
                and all(
                    0 <= (read_offset := coordinate + offset - read.offset)
                    < len(read.sequence)
                    and read.sequence[read_offset] == major[offset]
                    for offset in divergent
                )
            )
        )
        observation_phred = tuple(
            min(alternate_quality[read_id].values())
            for read_id in supporting
        )
        events.append(
            ExtractedSphereBubbleEvent(
                _event_digest(coordinate, alternate, major, len(factor.edges)),
                factor.factor_id,
                coordinate,
                len(factor.edges),
                hashlib.sha256(alternate.encode("ascii")).hexdigest(),
                hashlib.sha256(major.encode("ascii")).hexdigest(),
                divergent,
                supporting,
                major_support,
                observation_phred,
                len(divergent) == 1,
            )
        )
    events = tuple(sorted(events))
    local, paired = build_extracted_bubble_relations(events, fragments)
    observation_states = sum(
        row.alternate_support + row.major_support for row in events
    ) + sum(
        len(row.shared_read_ids) + len(row.paired_fragment_ids)
        for row in (*local, *paired)
    )
    resource_reason = None
    if len(events) > config.maximum_events:
        resource_reason = "event_bound_exceeded"
    elif len(local) + len(paired) > config.maximum_relations:
        resource_reason = "relation_bound_exceeded"
    elif observation_states > config.maximum_observation_states:
        resource_reason = "observation_state_bound_exceeded"
    semantic = {
        "factor_covers": [
            {
                "factor_id": row.factor_id,
                "factor_edge_count": row.factor_edge_count,
                "status": row.status,
                "alternatives": [
                    {
                        "coordinate_start": cover.coordinate_start,
                        "edge_read_support": cover.edge_read_support,
                        "pathlets": [asdict(pathlet) for pathlet in cover.pathlets],
                        "complete": cover.complete,
                    }
                    for cover in row.alternatives
                ],
            }
            for row in cover_classes
        ],
        "events": [
            {
                "event_id": row.event_id,
                "coordinate_start": row.coordinate_start,
                "factor_edge_count": row.factor_edge_count,
                "divergent_offsets": row.divergent_offsets,
                "supporting_read_ids": row.supporting_read_ids,
                "major_supporting_read_ids": row.major_supporting_read_ids,
                "alternate_phred": row.alternate_phred,
                "joint_likelihood_eligible": row.joint_likelihood_eligible,
            }
            for row in events
        ],
        "local_relations": [
            (row.event_ids, row.shared_read_ids) for row in local
        ],
        "paired_relations": [
            (row.event_ids, row.paired_fragment_ids) for row in paired
        ],
        "abstained": [
            (row.factor_id, row.factor_edge_count, row.reason)
            for row in sorted(abstained)
        ],
    }
    semantic_sha256 = hashlib.sha256(
        json.dumps(semantic, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    return SphereBubbleExtractionResult(
        events,
        local,
        paired,
        tuple(sorted(abstained)),
        semantic_sha256,
        {
            "status": "resource_unresolved" if resource_reason else "extraction_complete",
            "reason": resource_reason,
            **read_audit,
            "factor_count": len(evidence.factors),
            "factor_cover_status_counts": dict(
                sorted(Counter(row.status for row in cover_classes).items())
            ),
            "stored_pathlet_states": sum(
                len(cover.pathlets)
                for row in cover_classes
                for cover in row.alternatives
            ),
            "event_count": len(events),
            "abstained_factor_count": len(abstained),
            "local_relation_count": len(local),
            "paired_relation_count": len(paired),
            "joint_likelihood_eligible_event_count": sum(
                row.joint_likelihood_eligible for row in events
            ),
            "stored_observation_states": observation_states,
            "pair_identity_used_for_event_proposal": False,
            "paired_relations_added_after_local": True,
            "paths_materialized": False,
            "reference_candidate_count": 0,
            "rank_pruning_used": False,
        },
    )


def joint_inputs_from_extraction(
    extraction: SphereBubbleExtractionResult,
) -> tuple[tuple[SphereBubbleEvent, ...], tuple[SphereBubblePathRelation, ...]]:
    """Adapt only single-base events; preserve compound events outside V21l."""
    events = tuple(
        row.sphere_event() for row in extraction.events if row.joint_likelihood_eligible
    )
    eligible_ids = {row.event_id for row in events}
    relations = tuple(
        row.sphere_relation()
        for row in (*extraction.local_relations, *extraction.paired_relations)
        if set(row.event_ids) <= eligible_ids
    )
    return tuple(sorted(events)), tuple(sorted(relations))
