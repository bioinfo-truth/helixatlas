"""Resolution-first path equivalence with late-bound paired-link opinions.

The carrier lifts sphere nodes to ``(relative position, k-mer)`` states.  This
keeps repeated k-mers at distinct path coordinates and turns local traversal
into a DAG.  Mate identity is hidden while the carrier and local factor classes
are built; paired links are published later as relational opinions over that
fixed carrier.
"""

from __future__ import annotations

import hashlib
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import pairwise

from .solver import PairObservation
from .sphere_automaton import (
    PairedSphereLinkConstraint,
    bounded_sphere_bridge_walks,
    sequence_to_kmer_walk,
)
from .sphere_evidence import (
    PairIndependentSphereEvidence,
    SphereEvidenceConfig,
    discover_paired_link_constraints,
)


@dataclass(frozen=True, order=True)
class ResolutionNode:
    position: int
    kmer: str


@dataclass(frozen=True, order=True)
class ResolutionEdge:
    left: ResolutionNode
    right: ResolutionNode

    def __post_init__(self) -> None:
        if self.right.position != self.left.position + 1:
            raise ValueError("observed resolution edges must advance one coordinate")
        if self.left.kmer[1:] != self.right.kmer[:-1]:
            raise ValueError("resolution edge is not a sphere shift")


@dataclass(frozen=True, order=True)
class ObservedResolutionBlock:
    block_id: str
    nodes: tuple[ResolutionNode, ...]
    read_support: int


@dataclass(frozen=True, order=True)
class UnresolvedTransitionClass:
    transition_id: str
    left: ResolutionNode
    right: ResolutionNode
    path_multiplicity: int

    @property
    def distance_edges(self) -> int:
        return self.right.position - self.left.position


@dataclass(frozen=True, order=True)
class LiftedWalkOccurrence:
    walk: tuple[str, ...]
    offset: int
    nodes: tuple[ResolutionNode, ...]
    support: int

    @property
    def edges(self) -> tuple[ResolutionEdge, ...]:
        return tuple(ResolutionEdge(left, right) for left, right in pairwise(self.nodes))


RequirementMap = tuple[ResolutionEdge, ...]


@dataclass(frozen=True)
class ResolutionFactorClass:
    factor_id: str
    factor_edges: tuple[tuple[str, str], ...]
    local_requirements: tuple[RequirementMap, ...]
    transitions: tuple[UnresolvedTransitionClass, ...]
    compatible: bool
    resource_unresolved: bool


@dataclass(frozen=True)
class ResolutionPathEquivalence:
    k: int
    path_node_count: int
    nodes: tuple[ResolutionNode, ...]
    observed_edges: tuple[ResolutionEdge, ...]
    start_nodes: tuple[ResolutionNode, ...]
    accept_nodes: tuple[ResolutionNode, ...]
    blocks: tuple[ObservedResolutionBlock, ...]
    transitions: tuple[UnresolvedTransitionClass, ...]
    lifted_walks: tuple[LiftedWalkOccurrence, ...]
    factor_classes: tuple[ResolutionFactorClass, ...]
    pair_identity_used: bool = False

    @property
    def stored_state_count(self) -> int:
        return len(self.nodes) + len(self.observed_edges) + len(self.transitions)


@dataclass(frozen=True)
class PairPartitionOpinion:
    constraint_id: str
    factor_ids: tuple[str, ...]
    alternatives: tuple[RequirementMap, ...]
    minimum_gap_nodes: int
    maximum_gap_nodes: int


@dataclass(frozen=True)
class LateBoundFactorResult:
    factor_id: str
    input_compatible: bool
    output_compatible: bool
    relevant_opinion_count: int
    required_consensus: int
    maximum_satisfied: int
    resource_unresolved: bool
    visited_filter_states: int
    peak_path_frontier_states: int
    peak_requirement_frontier_maps: int
    compatibility_cache_hits: int
    compatibility_cache_misses: int
    suffix_cache_hits: int
    suffix_cache_misses: int


@dataclass(frozen=True)
class LateBoundResolutionResult:
    input_equivalence: ResolutionPathEquivalence
    opinions: tuple[PairPartitionOpinion, ...]
    factor_results: tuple[LateBoundFactorResult, ...]
    output_factor_ids: tuple[str, ...]
    output_is_input_subset: bool
    paths_materialized: bool
    audit: dict


def coordinate_consensus(equivalence: ResolutionPathEquivalence) -> str:
    """Per-coordinate majority k-mer path -> decoded consensus sequence.

    The coordinate lift already resolved repeats into distinct
    ``(position, k-mer)`` states, so a k-mer that occurs at two loci votes at
    two coordinates and the consensus is repeat-aware.  Positions with no
    support decode as ``'N'`` (a gap).
    """
    support: dict[int, Counter] = defaultdict(Counter)
    for occurrence in equivalence.lifted_walks:
        for node in occurrence.nodes:
            support[node.position][node.kmer] += occurrence.support
    walk: list[str | None] = []
    for position in range(equivalence.path_node_count):
        votes = support.get(position)
        walk.append(votes.most_common(1)[0][0] if votes else None)
    seq: list[str] = []
    for index, kmer in enumerate(walk):
        if kmer is None:
            seq.append("N")
        elif index == 0:
            seq.append(kmer)
        else:
            seq.append(kmer[-1])
    return "".join(seq)


def _sequence_resolution_edges(
    sequence: str, equivalence: ResolutionPathEquivalence
) -> tuple[ResolutionEdge, ...]:
    walk = sequence_to_kmer_walk(sequence, equivalence.k)
    if len(walk) != equivalence.path_node_count:
        raise ValueError("sequence length does not match the resolution interval")
    nodes = tuple(ResolutionNode(position, kmer) for position, kmer in enumerate(walk))
    return tuple(ResolutionEdge(left, right) for left, right in pairwise(nodes))


def _factor_accepts_exact_edges(
    equivalence: ResolutionPathEquivalence,
    factor: ResolutionFactorClass,
    sequence_edges: tuple[ResolutionEdge, ...],
) -> bool:
    if not factor.compatible:
        return False
    sequence_edge_set = set(sequence_edges)
    observed_sphere_edges = {
        (edge.left.kmer, edge.right.kmer) for edge in sequence_edge_set
    }
    if not set(factor.factor_edges) <= observed_sphere_edges:
        return False
    observed = set(equivalence.observed_edges)
    nodes = (sequence_edges[0].left, *(edge.right for edge in sequence_edges))
    position = 0
    bridge_used = False
    transitions = defaultdict(list)
    for row in factor.transitions:
        transitions[row.left].append(row)
    while position < len(sequence_edges):
        if sequence_edges[position] in observed:
            position += 1
            continue
        if bridge_used:
            return False
        matching = [
            row
            for row in transitions.get(nodes[position], ())
            if row.right.position < len(nodes)
            and row.right == nodes[row.right.position]
        ]
        if not matching:
            return False
        # Prefer the shortest compatible transition so observed resolution is
        # discarded only where it is actually absent.
        chosen = min(matching, key=lambda row: row.distance_edges)
        position = chosen.right.position
        bridge_used = True
    return True


def resolution_accepts_sequence(
    equivalence: ResolutionPathEquivalence,
    sequence: str,
    factor_ids: tuple[str, ...] | None = None,
) -> bool:
    """Test exact membership without materializing any other complete path."""
    if not equivalence.start_nodes or not equivalence.accept_nodes:
        return False
    edges = _sequence_resolution_edges(sequence, equivalence)
    selected = set(factor_ids) if factor_ids is not None else None
    return any(
        (selected is None or factor.factor_id in selected)
        and _factor_accepts_exact_edges(equivalence, factor, edges)
        for factor in equivalence.factor_classes
    )


def late_bound_accepts_sequence(
    result: LateBoundResolutionResult, sequence: str
) -> bool:
    """Test exact membership in the late-bound common refinement."""
    equivalence = result.input_equivalence
    edges = _sequence_resolution_edges(sequence, equivalence)
    edge_set = set(edges)
    factors = {row.factor_id: row for row in equivalence.factor_classes}
    opinions_by_factor: dict[str, list[PairPartitionOpinion]] = defaultdict(list)
    for opinion in result.opinions:
        for factor_id in opinion.factor_ids:
            opinions_by_factor[factor_id].append(opinion)
    for row in result.factor_results:
        if not row.output_compatible:
            continue
        factor = factors[row.factor_id]
        if not _factor_accepts_exact_edges(equivalence, factor, edges):
            continue
        satisfied = sum(
            any(set(alternative) <= edge_set for alternative in opinion.alternatives)
            for opinion in opinions_by_factor[row.factor_id]
        )
        if satisfied >= row.required_consensus:
            return True
    return False


def _merge_requirements(
    left: RequirementMap, right: RequirementMap
) -> RequirementMap | None:
    by_position = {edge.left.position: edge for edge in left}
    for edge in right:
        previous = by_position.get(edge.left.position)
        if previous is not None and previous != edge:
            return None
        by_position[edge.left.position] = edge
    return tuple(by_position[position] for position in sorted(by_position))


def _lift_observed_walks(
    evidence: PairIndependentSphereEvidence,
    major_walk: tuple[str, ...],
    minimum_coordinate_fraction: float,
) -> tuple[tuple[LiftedWalkOccurrence, ...], dict]:
    major_positions: dict[str, list[int]] = defaultdict(list)
    for position, kmer in enumerate(major_walk):
        major_positions[kmer].append(position)

    unresolved = list(evidence.base_language.observed_walk_support)
    offsets: dict[tuple[str, ...], int] = {}
    coordinate_votes: dict[str, Counter[int]] = defaultdict(Counter)
    passes = 0
    while unresolved:
        passes += 1
        next_unresolved = []
        newly_lifted = 0
        for walk, support in unresolved:
            votes: Counter[int] = Counter()
            for read_position, kmer in enumerate(walk):
                positions = major_positions.get(kmer, ())
                if len(positions) == 1:
                    votes[positions[0] - read_position] += 1
                    continue
                propagated = coordinate_votes.get(kmer)
                if propagated:
                    coordinate, count = propagated.most_common(1)[0]
                    if count / sum(propagated.values()) >= minimum_coordinate_fraction:
                        votes[coordinate - read_position] += 1
            if not votes:
                next_unresolved.append((walk, support))
                continue
            offset, count = votes.most_common(1)[0]
            if count / sum(votes.values()) < minimum_coordinate_fraction:
                next_unresolved.append((walk, support))
                continue
            offsets[walk] = offset
            newly_lifted += 1
            for read_position, kmer in enumerate(walk):
                coordinate_votes[kmer][offset + read_position] += support
        if not newly_lifted:
            break
        unresolved = next_unresolved

    occurrences = []
    for walk, support in evidence.base_language.observed_walk_support:
        if walk not in offsets:
            continue
        offset = offsets[walk]
        nodes = tuple(
            ResolutionNode(offset + index, kmer)
            for index, kmer in enumerate(walk)
            if 0 <= offset + index < len(major_walk)
        )
        if len(nodes) < 2:
            continue
        # Cropping preserves contiguity because the accepted coordinate interval
        # itself is contiguous.
        occurrences.append(LiftedWalkOccurrence(walk, offset, nodes, support))
    return tuple(sorted(occurrences)), {
        "walk_count": len(evidence.base_language.observed_walk_support),
        "lifted_walk_count": len(occurrences),
        "unlifted_walk_count": len(evidence.base_language.observed_walk_support)
        - len(occurrences),
        "coordinate_propagation_passes": passes,
    }


def _observed_blocks(
    nodes: tuple[ResolutionNode, ...],
    edges: tuple[ResolutionEdge, ...],
    edge_support: dict[ResolutionEdge, int],
) -> tuple[ObservedResolutionBlock, ...]:
    successors: dict[ResolutionNode, list[ResolutionNode]] = defaultdict(list)
    predecessors: dict[ResolutionNode, list[ResolutionNode]] = defaultdict(list)
    for edge in edges:
        successors[edge.left].append(edge.right)
        predecessors[edge.right].append(edge.left)
    visited: set[ResolutionEdge] = set()
    blocks = []
    for edge in edges:
        if edge in visited:
            continue
        if len(predecessors[edge.left]) == 1 and len(successors[edge.left]) == 1:
            continue
        chain = [edge.left, edge.right]
        visited.add(edge)
        while (
            len(predecessors[chain[-1]]) == 1
            and len(successors[chain[-1]]) == 1
        ):
            following = ResolutionEdge(chain[-1], successors[chain[-1]][0])
            if following in visited:
                break
            visited.add(following)
            chain.append(following.right)
        digest = hashlib.sha256(repr(chain).encode("ascii")).hexdigest()[:16]
        support = min(
            edge_support[ResolutionEdge(left, right)]
            for left, right in pairwise(chain)
        )
        blocks.append(ObservedResolutionBlock(f"observed-block:{digest}", tuple(chain), support))
    # Cyclic leftovers are impossible after coordinate lifting, but short
    # branch-to-branch edges can be skipped by the start rule above.
    for edge in edges:
        if edge in visited:
            continue
        digest = hashlib.sha256(repr(edge).encode("ascii")).hexdigest()[:16]
        blocks.append(
            ObservedResolutionBlock(
                f"observed-block:{digest}",
                (edge.left, edge.right),
                edge_support[edge],
            )
        )
    return tuple(sorted(blocks))


def _transition_classes(
    nodes: tuple[ResolutionNode, ...],
    observed_edges: set[ResolutionEdge],
    config: SphereEvidenceConfig,
) -> tuple[UnresolvedTransitionClass, ...]:
    by_position: dict[int, list[ResolutionNode]] = defaultdict(list)
    for node in nodes:
        by_position[node.position].append(node)
    rows = []
    for left in nodes:
        for distance in range(config.minimum_bridge_edges, config.maximum_bridge_edges + 1):
            for right in by_position.get(left.position + distance, ()):
                walks = bounded_sphere_bridge_walks(
                    left.kmer,
                    right.kmer,
                    distance,
                    maximum_walks=config.maximum_bridge_paths_per_event,
                )
                if not walks:
                    continue
                missing = 0
                for walk in walks:
                    lifted = tuple(
                        ResolutionNode(left.position + index, kmer)
                        for index, kmer in enumerate(walk)
                    )
                    if any(
                        ResolutionEdge(a, b) not in observed_edges
                        for a, b in pairwise(lifted)
                    ):
                        missing += 1
                if not missing:
                    continue
                digest = hashlib.sha256(
                    f"{left.position}:{left.kmer}>{right.position}:{right.kmer}".encode(
                        "ascii"
                    )
                ).hexdigest()[:16]
                rows.append(
                    UnresolvedTransitionClass(
                        f"resolution-transition:{digest}", left, right, missing
                    )
                )
    return tuple(sorted(rows))


def _path_exists(
    equivalence: ResolutionPathEquivalence,
    transitions: tuple[UnresolvedTransitionClass, ...],
    requirements: RequirementMap,
    factor_edges: tuple[tuple[str, str], ...] = (),
    stats: dict[str, int] | None = None,
) -> bool:
    required = {edge.left.position: edge for edge in requirements}
    factor_bit = {edge: 1 << index for index, edge in enumerate(factor_edges)}
    complete_factor_mask = (1 << len(factor_edges)) - 1
    observed_by_left: dict[ResolutionNode, list[ResolutionEdge]] = defaultdict(list)
    bridge_by_left: dict[ResolutionNode, list[UnresolvedTransitionClass]] = defaultdict(list)
    for edge in equivalence.observed_edges:
        observed_by_left[edge.left].append(edge)
    for row in transitions:
        bridge_by_left[row.left].append(row)

    reachable: dict[int, set[tuple[ResolutionNode, int, int]]] = defaultdict(set)
    for node in equivalence.start_nodes:
        reachable[node.position].add((node, 0, 0))
    visited = 0
    peak = len(equivalence.start_nodes)
    for position in range(equivalence.path_node_count):
        current = tuple(reachable.get(position, ()))
        visited += len(current)
        peak = max(peak, len(current))
        for node, bridge_used, factor_mask in current:
            expected = required.get(position)
            for edge in observed_by_left.get(node, ()):
                if expected is not None and edge != expected:
                    continue
                sphere_edge = (edge.left.kmer, edge.right.kmer)
                following_mask = factor_mask | factor_bit.get(sphere_edge, 0)
                reachable[edge.right.position].add(
                    (edge.right, bridge_used, following_mask)
                )
            if bridge_used:
                continue
            for transition in bridge_by_left.get(node, ()):
                if any(
                    required_position in required
                    for required_position in range(
                        position, transition.right.position
                    )
                ):
                    continue
                reachable[transition.right.position].add(
                    (transition.right, 1, factor_mask)
                )
    accepts = set(equivalence.accept_nodes)
    compatible = any(
        node in accepts and factor_mask == complete_factor_mask
        for node, _bridge_used, factor_mask in reachable.get(
            equivalence.path_node_count - 1, ()
        )
    )
    if stats is not None:
        stats["visited_filter_states"] = (
            stats.get("visited_filter_states", 0) + visited
        )
        stats["peak_path_frontier_states"] = max(
            stats.get("peak_path_frontier_states", 0), peak
        )
    return compatible


class _SuffixFeasibilityOracle:
    """Share exact suffix reachability across canonical requirement maps."""

    def __init__(
        self,
        equivalence: ResolutionPathEquivalence,
        transitions: tuple[UnresolvedTransitionClass, ...],
        factor_edges: tuple[tuple[str, str], ...],
    ) -> None:
        self.equivalence = equivalence
        self.factor_bit = {
            edge: 1 << index for index, edge in enumerate(factor_edges)
        }
        self.complete_factor_mask = (1 << len(factor_edges)) - 1
        self.observed_by_left: dict[
            ResolutionNode, tuple[ResolutionEdge, ...]
        ] = {
            node: tuple(
                edge for edge in equivalence.observed_edges if edge.left == node
            )
            for node in equivalence.nodes
        }
        self.bridge_by_left: dict[
            ResolutionNode, tuple[UnresolvedTransitionClass, ...]
        ] = {
            node: tuple(row for row in transitions if row.left == node)
            for node in equivalence.nodes
        }
        self.accepts = set(equivalence.accept_nodes)
        self.memo: dict[
            tuple[ResolutionNode, bool, int, RequirementMap], bool
        ] = {}
        self.cache_hits = 0
        self.cache_misses = 0
        self.states_by_position: Counter[int] = Counter()

    def _visit(
        self,
        node: ResolutionNode,
        bridge_used: bool,
        factor_mask: int,
        remaining: RequirementMap,
    ) -> bool:
        key = (node, bridge_used, factor_mask, remaining)
        cached = self.memo.get(key)
        if cached is not None:
            self.cache_hits += 1
            return cached
        self.cache_misses += 1
        self.states_by_position[node.position] += 1
        if node.position == self.equivalence.path_node_count - 1:
            compatible = (
                node in self.accepts
                and factor_mask == self.complete_factor_mask
                and not remaining
            )
            self.memo[key] = compatible
            return compatible

        expected = (
            remaining[0]
            if remaining and remaining[0].left.position == node.position
            else None
        )
        for edge in self.observed_by_left.get(node, ()):
            if expected is not None and edge != expected:
                continue
            following_remaining = remaining[1:] if expected is not None else remaining
            sphere_edge = (edge.left.kmer, edge.right.kmer)
            following_mask = factor_mask | self.factor_bit.get(sphere_edge, 0)
            if self._visit(
                edge.right,
                bridge_used,
                following_mask,
                following_remaining,
            ):
                self.memo[key] = True
                return True

        if not bridge_used:
            for transition in self.bridge_by_left.get(node, ()):
                if (
                    remaining
                    and remaining[0].left.position < transition.right.position
                ):
                    continue
                if self._visit(
                    transition.right,
                    True,
                    factor_mask,
                    remaining,
                ):
                    self.memo[key] = True
                    return True
        self.memo[key] = False
        return False

    def compatible(self, requirements: RequirementMap) -> bool:
        return any(
            self._visit(node, False, 0, requirements)
            for node in self.equivalence.start_nodes
        )

    @property
    def visited_filter_states(self) -> int:
        return self.cache_misses

    @property
    def peak_path_frontier_states(self) -> int:
        return max(self.states_by_position.values(), default=0)


def build_resolution_equivalence(
    evidence: PairIndependentSphereEvidence,
    major_context: str,
    config: SphereEvidenceConfig | None = None,
) -> tuple[ResolutionPathEquivalence, dict]:
    """Lift pair-independent E0 into a coordinate-aware path quotient."""
    config = config or SphereEvidenceConfig()
    major_walk = sequence_to_kmer_walk(
        major_context[config.path_start : config.path_end], config.kmer
    )
    lifted_walks, lift_audit = _lift_observed_walks(
        evidence, major_walk, config.minimum_bridge_coordinate_fraction
    )
    edge_support: Counter[ResolutionEdge] = Counter()
    for occurrence in lifted_walks:
        edge_support.update({edge: occurrence.support for edge in set(occurrence.edges)})
    observed_edges = tuple(sorted(edge_support))
    nodes = tuple(
        sorted(
            {node for occurrence in lifted_walks for node in occurrence.nodes}
        )
    )
    start_nodes = tuple(
        node for node in nodes if node.position == 0 and node.kmer == major_walk[0]
    )
    accept_nodes = tuple(
        node
        for node in nodes
        if node.position == len(major_walk) - 1 and node.kmer == major_walk[-1]
    )
    transitions = _transition_classes(nodes, set(observed_edges), config)
    blocks = _observed_blocks(nodes, observed_edges, edge_support)
    shell = ResolutionPathEquivalence(
        config.kmer,
        len(major_walk),
        nodes,
        observed_edges,
        start_nodes,
        accept_nodes,
        blocks,
        transitions,
        lifted_walks,
        (),
    )

    factor_classes = []
    filter_stats: dict[str, int] = {}
    for factor in evidence.factors:
        factor_nodes = {
            node
            for occurrence in lifted_walks
            if set(pairwise(occurrence.walk)) & set(factor.edges)
            for node in occurrence.nodes
        }
        scoped_transitions = tuple(
            row
            for row in transitions
            if row.left in factor_nodes or row.right in factor_nodes
        )
        compatible = _path_exists(
            shell,
            scoped_transitions,
            (),
            factor.edges,
            filter_stats,
        )
        factor_classes.append(
            ResolutionFactorClass(
                factor.factor_id,
                factor.edges,
                ((),),
                scoped_transitions,
                compatible,
                False,
            )
        )
    result = ResolutionPathEquivalence(
        **{
            **shell.__dict__,
            "factor_classes": tuple(sorted(factor_classes, key=lambda row: row.factor_id)),
        }
    )
    return result, {
        "status": "resolution_e0_built",
        **lift_audit,
        "lifted_node_count": len(nodes),
        "observed_edge_count": len(observed_edges),
        "observed_block_count": len(blocks),
        "transition_class_count": len(transitions),
        "transition_path_multiplicity": sum(row.path_multiplicity for row in transitions),
        "factor_count": len(factor_classes),
        "compatible_factor_count": sum(row.compatible for row in factor_classes),
        "resource_unresolved_factor_count": 0,
        "stored_state_count": result.stored_state_count,
        "visited_local_filter_states": filter_stats.get(
            "visited_filter_states", 0
        ),
        "peak_local_frontier_states": filter_stats.get(
            "peak_path_frontier_states", 0
        ),
        "pair_identity_used": False,
        "paths_materialized": False,
    }


def _walk_occurrences(
    walk: tuple[str, ...],
    observed_edges: set[ResolutionEdge],
    path_node_count: int,
) -> tuple[RequirementMap, ...]:
    rows = []
    for start in range(path_node_count - len(walk) + 1):
        nodes = tuple(
            ResolutionNode(start + index, kmer) for index, kmer in enumerate(walk)
        )
        edges = tuple(ResolutionEdge(left, right) for left, right in pairwise(nodes))
        if edges and all(edge in observed_edges for edge in edges):
            rows.append(edges)
    return tuple(rows)


def publish_pair_partition_opinions(
    equivalence: ResolutionPathEquivalence,
    constraints: tuple[PairedSphereLinkConstraint, ...],
    discovery_audit: dict,
) -> tuple[PairPartitionOpinion, ...]:
    """Publish independent relational opinions without changing E0."""
    factor_ids = {
        row["constraint_id"]: tuple(row["local_factor_ids"])
        for row in discovery_audit["rows"]
    }
    observed = set(equivalence.observed_edges)
    opinions = []
    for constraint in constraints:
        left = _walk_occurrences(
            constraint.left_walk, observed, equivalence.path_node_count
        )
        right = _walk_occurrences(
            constraint.right_walk, observed, equivalence.path_node_count
        )
        alternatives = set()
        for left_pathlet in left:
            left_start = left_pathlet[0].left.position
            left_node_count = len(constraint.left_walk)
            for right_pathlet in right:
                right_start = right_pathlet[0].left.position
                gap = right_start - left_start - left_node_count
                if not constraint.minimum_gap_nodes <= gap <= constraint.maximum_gap_nodes:
                    continue
                merged = _merge_requirements(left_pathlet, right_pathlet)
                if merged is not None:
                    alternatives.add(merged)
        opinions.append(
            PairPartitionOpinion(
                constraint.constraint_id,
                factor_ids.get(constraint.constraint_id, ()),
                tuple(sorted(alternatives)),
                constraint.minimum_gap_nodes,
                constraint.maximum_gap_nodes,
            )
        )
    return tuple(sorted(opinions, key=lambda row: row.constraint_id))


def _refine_factor(
    equivalence: ResolutionPathEquivalence,
    factor: ResolutionFactorClass,
    opinions: tuple[PairPartitionOpinion, ...],
    config: SphereEvidenceConfig,
) -> LateBoundFactorResult:
    relevant = tuple(row for row in opinions if factor.factor_id in row.factor_ids)
    required = max(
        config.minimum_pair_constraints_per_alternative,
        math.ceil((1 - config.maximum_pair_null_fraction) * len(relevant)),
    )
    if required > len(relevant) or not factor.compatible:
        return LateBoundFactorResult(
            factor.factor_id,
            factor.compatible,
            False,
            len(relevant),
            required,
            0,
            factor.resource_unresolved,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
        )

    oracle = _SuffixFeasibilityOracle(
        equivalence, factor.transitions, factor.factor_edges
    )
    compatibility_cache: dict[RequirementMap, bool] = {}
    cache_hits = cache_misses = 0

    def compatible(requirement: RequirementMap) -> bool:
        nonlocal cache_hits, cache_misses
        cached = compatibility_cache.get(requirement)
        if cached is not None:
            cache_hits += 1
            return cached
        cache_misses += 1
        result = oracle.compatible(requirement)
        compatibility_cache[requirement] = result
        return result

    frontier: dict[RequirementMap, int] = {
        row: 0
        for row in factor.local_requirements
        if compatible(row)
    }
    resource_unresolved = factor.resource_unresolved
    peak_requirement_frontier = len(frontier)
    for opinion in relevant:
        following = dict(frontier)  # Treat this opinion as a possible null.
        for requirement, satisfied in frontier.items():
            for alternative in opinion.alternatives:
                merged = _merge_requirements(requirement, alternative)
                if merged is None:
                    continue
                if not compatible(merged):
                    continue
                following[merged] = max(following.get(merged, 0), satisfied + 1)
                if len(following) > config.maximum_filter_states:
                    resource_unresolved = True
                    break
            if resource_unresolved:
                break
        if resource_unresolved:
            break
        frontier = following
        peak_requirement_frontier = max(
            peak_requirement_frontier, len(frontier)
        )
    maximum = max(frontier.values(), default=0)
    return LateBoundFactorResult(
        factor.factor_id,
        factor.compatible,
        maximum >= required and not resource_unresolved,
        len(relevant),
        required,
        maximum,
        resource_unresolved,
        oracle.visited_filter_states,
        oracle.peak_path_frontier_states,
        peak_requirement_frontier,
        cache_hits,
        cache_misses,
        oracle.cache_hits,
        oracle.cache_misses,
    )


def refine_resolution_with_paired_links(
    equivalence: ResolutionPathEquivalence,
    evidence: PairIndependentSphereEvidence,
    pairs: list[PairObservation],
    expected_insert_mean: float,
    insert_sd: float,
    config: SphereEvidenceConfig | None = None,
) -> LateBoundResolutionResult:
    """Compute the common refinement of independent paired-link opinions."""
    config = config or SphereEvidenceConfig()
    constraints, discovery = discover_paired_link_constraints(
        evidence, pairs, expected_insert_mean, insert_sd, config
    )
    opinions = publish_pair_partition_opinions(equivalence, constraints, discovery)
    results = tuple(
        _refine_factor(equivalence, factor, opinions, config)
        for factor in equivalence.factor_classes
    )
    output = tuple(sorted(row.factor_id for row in results if row.output_compatible))
    input_ids = {row.factor_id for row in results if row.input_compatible}
    subset = set(output) <= input_ids
    return LateBoundResolutionResult(
        equivalence,
        opinions,
        results,
        output,
        subset,
        False,
        {
            "status": (
                "resource_unresolved"
                if any(row.resource_unresolved for row in results)
                else "late_bound_refinement"
                if output
                else "no_jointly_compatible_factor"
            ),
            "merge_rule": "common_refinement_of_independent_pair_partition_opinions",
            "paired_constraint_count": len(constraints),
            "pair_opinion_count": len(opinions),
            "opinions_with_members": sum(bool(row.alternatives) for row in opinions),
            "input_factor_count": len(input_ids),
            "output_factor_count": len(output),
            "visited_filter_states": sum(
                row.visited_filter_states for row in results
            ),
            "peak_path_frontier_states": max(
                (row.peak_path_frontier_states for row in results), default=0
            ),
            "peak_requirement_frontier_maps": max(
                (row.peak_requirement_frontier_maps for row in results), default=0
            ),
            "compatibility_cache_hits": sum(
                row.compatibility_cache_hits for row in results
            ),
            "compatibility_cache_misses": sum(
                row.compatibility_cache_misses for row in results
            ),
            "suffix_cache_hits": sum(row.suffix_cache_hits for row in results),
            "suffix_cache_misses": sum(
                row.suffix_cache_misses for row in results
            ),
            "output_is_input_subset": subset,
            "carrier_changed_by_pair_plugin": False,
            "paths_materialized": False,
            "reference_candidate_count": 0,
            "rank_pruning_used": False,
        },
    )
