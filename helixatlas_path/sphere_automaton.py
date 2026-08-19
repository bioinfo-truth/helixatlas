"""Compact sphere-path languages with lazy, streaming path materialization.

Reads are converted directly into ordered k-mer walks.  Their observed edges
form a compact subgraph of the implicit k-mer sphere; complete paths are never
stored.  Ordered-read and paired-link evidence are retained as symbolic regular
constraints and intersected only while traversing the graph.

This module is deliberately candidate-free.  It does not align reads to a
reference panel and a constraint can only remove paths from an existing local
evidence language.
"""

from __future__ import annotations

import hashlib
import json
from collections import Counter, defaultdict, deque
from collections.abc import Iterable, Iterator
from dataclasses import asdict, dataclass, replace
from functools import cache
from itertools import pairwise, product
from typing import Protocol

DNA = frozenset("ACGT")


def _hash(payload: object) -> str:
    encoded = json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


def sequence_to_kmer_walk(sequence: str, k: int) -> tuple[str, ...]:
    """Return the sphere walk spelled by ``sequence`` without alignment."""
    sequence = sequence.upper()
    if k < 1:
        raise ValueError("k must be positive")
    if len(sequence) < k:
        raise ValueError("read is shorter than k")
    if set(sequence) - DNA:
        raise ValueError("reads must contain only A/C/G/T")
    return tuple(sequence[index : index + k] for index in range(len(sequence) - k + 1))


def _validate_walk(walk: tuple[str, ...], k: int) -> None:
    if not walk:
        raise ValueError("sphere walks cannot be empty")
    if any(len(node) != k or set(node) - DNA for node in walk):
        raise ValueError("sphere-walk nodes must be A/C/G/T k-mers")
    if any(left[1:] != right[:-1] for left, right in pairwise(walk)):
        raise ValueError("consecutive sphere nodes must differ by one shift")


@dataclass(frozen=True, order=True)
class OrderedSphereWalkConstraint:
    constraint_id: str
    walk: tuple[str, ...]
    source_ids: tuple[str, ...] = ()


@dataclass(frozen=True, order=True)
class PairedSphereLinkConstraint:
    """Require two oriented walks with a bounded number of nodes between them."""

    constraint_id: str
    left_walk: tuple[str, ...]
    right_walk: tuple[str, ...]
    minimum_gap_nodes: int
    maximum_gap_nodes: int
    source_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class SpherePath:
    kmers: tuple[str, ...]
    sequence: str


@dataclass(frozen=True, order=True)
class SphereBridgeWalk:
    """One bounded theoretical sphere walk between two observed endpoints.

    Bridge walks are carrier transitions, not evidence.  Their internal nodes are
    kept inside this compact macro edge and are exposed to symbolic filters only
    while the automaton is traversed.
    """

    bridge_id: str
    walk: tuple[str, ...]
    source_ids: tuple[str, ...] = ()


def bounded_sphere_bridge_walks(
    left: str,
    right: str,
    shifts: int,
    *,
    maximum_walks: int = 64,
) -> tuple[tuple[str, ...], ...]:
    """Return every exact-length shift path, subject to a frozen output bound."""
    if not left or len(left) != len(right) or set(left + right) - DNA:
        raise ValueError("bridge endpoints must be equal-length A/C/G/T k-mers")
    if shifts < 1:
        raise ValueError("bridge shifts must be positive")
    if maximum_walks < 1:
        raise ValueError("maximum bridge walks must be positive")
    k = len(left)
    if shifts < k:
        if left[shifts:] != right[:-shifts]:
            return ()
        sequences = (left + right[-shifts:],)
    else:
        free_bases = shifts - k
        count = 4**free_bases
        if count > maximum_walks:
            return ()
        sequences = tuple(
            left + "".join(middle) + right
            for middle in product("ACGT", repeat=free_bases)
        )
    return tuple(sequence_to_kmer_walk(sequence, k) for sequence in sequences)


@dataclass(frozen=True, order=True)
class _PairProgress:
    left_prefix: int = 0
    gaps: tuple[int, ...] = ()
    right_prefixes: tuple[int, ...] = ()
    accepted: bool = False


@cache
def _prefix_table(pattern: tuple[str, ...]) -> tuple[int, ...]:
    table = [0] * len(pattern)
    matched = 0
    for index in range(1, len(pattern)):
        while matched and pattern[index] != pattern[matched]:
            matched = table[matched - 1]
        if pattern[index] == pattern[matched]:
            matched += 1
        table[index] = matched
    return tuple(table)


def _advance_pattern(
    prefix: int,
    label: str,
    pattern: tuple[str, ...],
    table: tuple[int, ...],
) -> tuple[int, bool]:
    if prefix == len(pattern):
        return prefix, True
    while prefix and label != pattern[prefix]:
        prefix = table[prefix - 1]
    if label == pattern[prefix]:
        prefix += 1
    if prefix == len(pattern):
        return prefix, True
    return prefix, False


def _advance_pair(
    progress: _PairProgress,
    label: str,
    constraint: PairedSphereLinkConstraint,
    left_table: tuple[int, ...],
) -> _PairProgress:
    left_prefix, completed_left = _advance_pattern(
        progress.left_prefix,
        label,
        constraint.left_walk,
        left_table,
    )
    # Continue scanning for overlapping occurrences after a completed left walk.
    if completed_left:
        left_prefix = left_table[-1]

    accepted = progress.accepted
    right_prefixes: set[int] = set()
    right_length = len(constraint.right_walk)
    for prefix in progress.right_prefixes:
        if label != constraint.right_walk[prefix]:
            continue
        advanced = prefix + 1
        if advanced == right_length:
            accepted = True
        else:
            right_prefixes.add(advanced)

    gaps: set[int] = set()
    for gap in progress.gaps:
        if (
            constraint.minimum_gap_nodes <= gap <= constraint.maximum_gap_nodes
            and label == constraint.right_walk[0]
        ):
            if right_length == 1:
                accepted = True
            else:
                right_prefixes.add(1)
        if gap < constraint.maximum_gap_nodes:
            gaps.add(gap + 1)

    if completed_left:
        gaps.add(0)

    return _PairProgress(
        left_prefix=left_prefix,
        gaps=tuple(sorted(gaps)),
        right_prefixes=tuple(sorted(right_prefixes)),
        accepted=accepted,
    )


def _merge_rows(existing: tuple, added: Iterable) -> tuple:
    by_id = {row.constraint_id: row for row in existing}
    for row in added:
        previous = by_id.get(row.constraint_id)
        if previous is not None and previous != row:
            raise ValueError(
                f"constraint id {row.constraint_id!r} was reused with different content"
            )
        by_id[row.constraint_id] = row
    return tuple(sorted(by_id.values()))


@dataclass(frozen=True)
class SpherePathEquivalence:
    """A finite observed sphere subgraph plus symbolic path filters.

    ``node_labels`` and ``transitions`` are the only materialized path carrier.
    The potentially exponential member paths are generated only by
    :meth:`iter_paths`.  Constraint intersection does not copy or expand the
    graph; it appends a canonical symbolic filter.
    """

    k: int
    node_labels: tuple[str, ...]
    transitions: tuple[tuple[int, int], ...]
    start_states: tuple[int, ...]
    accept_states: tuple[int, ...]
    edge_support: tuple[tuple[int, int, int], ...] = ()
    observed_walk_support: tuple[tuple[tuple[str, ...], int], ...] = ()
    read_count: int = 0
    read_multiset_sha256: str = ""
    ordered_constraints: tuple[OrderedSphereWalkConstraint, ...] = ()
    paired_constraints: tuple[PairedSphereLinkConstraint, ...] = ()
    minimum_paired_constraints_satisfied: int | None = None
    bridge_walks: tuple[SphereBridgeWalk, ...] = ()
    maximum_bridge_walks_used: int = 0

    def __post_init__(self) -> None:
        if self.k < 1:
            raise ValueError("k must be positive")
        state_count = len(self.node_labels)
        if any(len(node) != self.k or set(node) - DNA for node in self.node_labels):
            raise ValueError("automaton labels must be A/C/G/T k-mers")
        if len(set(self.node_labels)) != state_count:
            raise ValueError("each fixed sphere node may appear only once")
        if any(
            not 0 <= state < state_count
            for state in (*self.start_states, *self.accept_states)
        ):
            raise ValueError("start and accept states must exist")
        if tuple(sorted(set(self.transitions))) != self.transitions:
            raise ValueError("transitions must be unique and canonically sorted")
        for left, right in self.transitions:
            if not 0 <= left < state_count or not 0 <= right < state_count:
                raise ValueError("transition state does not exist")
            if self.node_labels[left][1:] != self.node_labels[right][:-1]:
                raise ValueError("transition is not an edge in the k-mer sphere")
        for row in self.ordered_constraints:
            _validate_walk(row.walk, self.k)
        for row in self.paired_constraints:
            _validate_walk(row.left_walk, self.k)
            _validate_walk(row.right_walk, self.k)
            if row.minimum_gap_nodes < 0:
                raise ValueError("paired minimum gap must be non-negative")
            if row.maximum_gap_nodes < row.minimum_gap_nodes:
                raise ValueError("paired maximum gap must be at least the minimum")
        if tuple(sorted(set(self.bridge_walks))) != self.bridge_walks:
            raise ValueError("bridge walks must be unique and canonically sorted")
        labels = set(self.node_labels)
        for row in self.bridge_walks:
            _validate_walk(row.walk, self.k)
            if len(row.walk) < 2:
                raise ValueError("bridge walks must contain at least one edge")
            if row.walk[0] not in labels or row.walk[-1] not in labels:
                raise ValueError("bridge endpoints must be observed carrier nodes")
        if not 0 <= self.maximum_bridge_walks_used <= len(self.bridge_walks):
            raise ValueError("bridge-use bound lies outside bridge walk count")
        if (
            self.minimum_paired_constraints_satisfied is not None
            and not 0
            <= self.minimum_paired_constraints_satisfied
            <= len(self.paired_constraints)
        ):
            raise ValueError("paired support threshold lies outside constraint count")

    @classmethod
    def empty(cls, k: int) -> SpherePathEquivalence:
        return cls(k, (), (), (), ())

    @classmethod
    def from_ungrouped_reads(
        cls,
        reads: Iterable[str],
        k: int,
        *,
        entrance_kmers: Iterable[str] | None = None,
        exit_kmers: Iterable[str] | None = None,
    ) -> SpherePathEquivalence:
        """Build pair-independent ``E0`` from a read multiset.

        Read order and mate identity are intentionally absent from this API.
        Duplicate walks become support counts rather than duplicate graph state.
        """
        sequences = [sequence.upper() for sequence in reads]
        walks = [sequence_to_kmer_walk(sequence, k) for sequence in sequences]
        walk_counts = Counter(walks)
        node_set = {node for walk in walks for node in walk}
        edge_counts: Counter[tuple[str, str]] = Counter()
        for walk in walks:
            # One read is one independent local observation.  A tandem repeat
            # traversing the same edge several times must not manufacture
            # replicated-read support for that edge.
            edge_counts.update(set(pairwise(walk)))

        if not node_set:
            return cls.empty(k)
        successors: dict[str, set[str]] = defaultdict(set)
        predecessors: dict[str, set[str]] = defaultdict(set)
        for left, right in edge_counts:
            successors[left].add(right)
            predecessors[right].add(left)

        requested_starts = (
            set(entrance_kmers)
            if entrance_kmers is not None
            else {node for node in node_set if not predecessors[node]}
        )
        requested_accepts = (
            set(exit_kmers)
            if exit_kmers is not None
            else {node for node in node_set if not successors[node]}
        )
        if requested_starts - node_set or requested_accepts - node_set:
            raise ValueError("entrance and exit k-mers must be observed")
        if not requested_starts or not requested_accepts:
            raise ValueError(
                "cyclic observed graphs require explicit entrance and exit k-mers"
            )

        reachable = set(requested_starts)
        queue = deque(requested_starts)
        while queue:
            node = queue.popleft()
            for following in successors[node]:
                if following not in reachable:
                    reachable.add(following)
                    queue.append(following)

        coreachable = set(requested_accepts)
        queue = deque(requested_accepts)
        while queue:
            node = queue.popleft()
            for previous in predecessors[node]:
                if previous not in coreachable:
                    coreachable.add(previous)
                    queue.append(previous)
        retained = reachable & coreachable
        if not retained:
            return cls.empty(k)

        labels = tuple(sorted(retained))
        state_for = {node: index for index, node in enumerate(labels)}
        transitions = tuple(
            sorted(
                (state_for[left], state_for[right])
                for left, right in edge_counts
                if left in retained and right in retained
            )
        )
        support = tuple(
            sorted(
                (state_for[left], state_for[right], count)
                for (left, right), count in edge_counts.items()
                if left in retained and right in retained
            )
        )
        digest = _hash(sorted(sequences))
        return cls(
            k=k,
            node_labels=labels,
            transitions=transitions,
            start_states=tuple(
                sorted(state_for[node] for node in requested_starts if node in retained)
            ),
            accept_states=tuple(
                sorted(
                    state_for[node] for node in requested_accepts if node in retained
                )
            ),
            edge_support=support,
            observed_walk_support=tuple(sorted(walk_counts.items())),
            read_count=len(sequences),
            read_multiset_sha256=digest,
        )

    @property
    def state_count(self) -> int:
        return len(self.node_labels)

    @property
    def edge_count(self) -> int:
        return len(self.transitions)

    @property
    def symbolic_constraint_count(self) -> int:
        return len(self.ordered_constraints) + len(self.paired_constraints)

    @property
    def bridge_walk_count(self) -> int:
        return len(self.bridge_walks)

    def _membership_payload(self) -> dict:
        return {
            "k": self.k,
            "node_labels": self.node_labels,
            "transitions": self.transitions,
            "start_states": self.start_states,
            "accept_states": self.accept_states,
            "ordered_constraints": [asdict(row) for row in self.ordered_constraints],
            "paired_constraints": [asdict(row) for row in self.paired_constraints],
            "minimum_paired_constraints_satisfied": (
                self.minimum_paired_constraints_satisfied
            ),
            "bridge_walks": [asdict(row) for row in self.bridge_walks],
            "maximum_bridge_walks_used": self.maximum_bridge_walks_used,
        }

    def _carrier_payload(self) -> dict:
        return {
            "k": self.k,
            "node_labels": self.node_labels,
            "transitions": self.transitions,
            "start_states": self.start_states,
            "accept_states": self.accept_states,
            "bridge_walks": [asdict(row) for row in self.bridge_walks],
            "maximum_bridge_walks_used": self.maximum_bridge_walks_used,
        }

    def _observed_graph_payload(self) -> dict:
        return {
            "k": self.k,
            "node_labels": self.node_labels,
            "transitions": self.transitions,
            "start_states": self.start_states,
            "accept_states": self.accept_states,
        }

    @property
    def carrier_sha256(self) -> str:
        """Hash the shared graph carrier without symbolic path filters."""
        return _hash(self._carrier_payload())

    @property
    def observed_graph_sha256(self) -> str:
        """Hash observed graph state, excluding factor-scoped bridge opinions."""
        return _hash(self._observed_graph_payload())

    @property
    def membership_sha256(self) -> str:
        return _hash(self._membership_payload())

    @property
    def state_sha256(self) -> str:
        return _hash(
            {
                "membership": self._membership_payload(),
                "edge_support": self.edge_support,
                "observed_walk_support": self.observed_walk_support,
                "read_count": self.read_count,
                "read_multiset_sha256": self.read_multiset_sha256,
            }
        )

    def with_ordered_constraints(
        self, constraints: Iterable[OrderedSphereWalkConstraint]
    ) -> SpherePathEquivalence:
        rows = tuple(constraints)
        for row in rows:
            _validate_walk(row.walk, self.k)
        return replace(
            self,
            ordered_constraints=_merge_rows(self.ordered_constraints, rows),
        )

    def with_paired_constraints(
        self, constraints: Iterable[PairedSphereLinkConstraint]
    ) -> SpherePathEquivalence:
        rows = tuple(constraints)
        for row in rows:
            _validate_walk(row.left_walk, self.k)
            _validate_walk(row.right_walk, self.k)
        return replace(
            self,
            paired_constraints=_merge_rows(self.paired_constraints, rows),
        )

    def with_paired_support_threshold(
        self, minimum_satisfied: int
    ) -> SpherePathEquivalence:
        """Require at least this many paired filters, treating others as null."""
        if not 0 <= minimum_satisfied <= len(self.paired_constraints):
            raise ValueError("paired support threshold lies outside constraint count")
        return replace(
            self,
            minimum_paired_constraints_satisfied=minimum_satisfied,
        )

    def with_bridge_walks(
        self,
        bridges: Iterable[SphereBridgeWalk],
        *,
        maximum_used: int = 1,
    ) -> SpherePathEquivalence:
        """Add bounded macro transitions without materializing internal nodes."""
        rows = tuple(bridges)
        merged = tuple(sorted(set((*self.bridge_walks, *rows))))
        return replace(
            self,
            bridge_walks=merged,
            maximum_bridge_walks_used=maximum_used,
        )

    @property
    def _successors(self) -> tuple[tuple[int, ...], ...]:
        rows: list[list[int]] = [[] for _ in self.node_labels]
        for left, right in self.transitions:
            rows[left].append(right)
        return tuple(tuple(sorted(values)) for values in rows)

    @property
    def _moves(self) -> tuple[tuple[tuple[int, tuple[str, ...], bool], ...], ...]:
        """Carrier moves as (end state, labels after start, consumes bridge)."""
        state_for = {label: state for state, label in enumerate(self.node_labels)}
        rows: list[list[tuple[int, tuple[str, ...], bool]]] = [
            [] for _ in self.node_labels
        ]
        for left, right in self.transitions:
            rows[left].append((right, (self.node_labels[right],), False))
        for bridge in self.bridge_walks:
            left = state_for[bridge.walk[0]]
            right = state_for[bridge.walk[-1]]
            rows[left].append((right, bridge.walk[1:], True))
        return tuple(tuple(sorted(values)) for values in rows)

    @property
    def is_acyclic(self) -> bool:
        indegree = [0] * self.state_count
        endpoint_edges = {
            (left, right) for left, moves in enumerate(self._moves) for right, _, _ in moves
        }
        for _left, right in endpoint_edges:
            indegree[right] += 1
        queue = deque(index for index, value in enumerate(indegree) if value == 0)
        visited = 0
        successors = tuple(
            tuple(sorted({right for right, _, _ in moves})) for moves in self._moves
        )
        while queue:
            node = queue.popleft()
            visited += 1
            for following in successors[node]:
                indegree[following] -= 1
                if indegree[following] == 0:
                    queue.append(following)
        return visited == self.state_count

    def _initial_filter_state(
        self, label: str
    ) -> tuple[tuple[int, ...], tuple[_PairProgress, ...]]:
        ordered = []
        for row in self.ordered_constraints:
            progress, _complete = _advance_pattern(
                0, label, row.walk, _prefix_table(row.walk)
            )
            ordered.append(progress)
        paired = tuple(
            _advance_pair(_PairProgress(), label, row, _prefix_table(row.left_walk))
            for row in self.paired_constraints
        )
        return tuple(ordered), paired

    def _advance_filter_state(
        self,
        state: tuple[tuple[int, ...], tuple[_PairProgress, ...]],
        label: str,
    ) -> tuple[tuple[int, ...], tuple[_PairProgress, ...]]:
        ordered_progress, paired_progress = state
        ordered = []
        for progress, row in zip(
            ordered_progress, self.ordered_constraints, strict=True
        ):
            advanced, _complete = _advance_pattern(
                progress, label, row.walk, _prefix_table(row.walk)
            )
            ordered.append(advanced)
        paired = tuple(
            _advance_pair(progress, label, row, _prefix_table(row.left_walk))
            for progress, row in zip(
                paired_progress, self.paired_constraints, strict=True
            )
        )
        return tuple(ordered), paired

    def _advance_filter_labels(
        self,
        state: tuple[tuple[int, ...], tuple[_PairProgress, ...]],
        labels: tuple[str, ...],
    ) -> tuple[tuple[int, ...], tuple[_PairProgress, ...]]:
        for label in labels:
            state = self._advance_filter_state(state, label)
        return state

    def _advance_move_filters(
        self,
        state: tuple[tuple[int, ...], tuple[_PairProgress, ...]],
        labels: tuple[str, ...],
        uses_bridge: bool,
    ) -> tuple[tuple[int, ...], tuple[_PairProgress, ...]]:
        """Advance filters while keeping theoretical bridge interiors non-evidential."""
        if not uses_bridge:
            return self._advance_filter_labels(state, labels)
        ordered, paired = state
        hidden_nodes = len(labels) - 1
        ordered = tuple(
            progress if progress == len(row.walk) else 0
            for progress, row in zip(
                ordered, self.ordered_constraints, strict=True
            )
        )
        reset_pairs = []
        for progress, row in zip(paired, self.paired_constraints, strict=True):
            gaps = tuple(
                sorted(
                    gap + hidden_nodes
                    for gap in progress.gaps
                    if gap + hidden_nodes <= row.maximum_gap_nodes
                )
            )
            reset_pairs.append(
                _PairProgress(
                    left_prefix=0,
                    gaps=gaps,
                    right_prefixes=(),
                    accepted=progress.accepted,
                )
            )
        reset = (ordered, tuple(reset_pairs))
        return self._advance_filter_state(reset, labels[-1])

    def _filters_accept(
        self, state: tuple[tuple[int, ...], tuple[_PairProgress, ...]]
    ) -> bool:
        ordered, paired = state
        ordered_accept = all(
            progress == len(row.walk)
            for progress, row in zip(ordered, self.ordered_constraints, strict=True)
        )
        required = (
            len(paired)
            if self.minimum_paired_constraints_satisfied is None
            else self.minimum_paired_constraints_satisfied
        )
        return ordered_accept and sum(row.accepted for row in paired) >= required

    def maximum_paired_support_audit(self, maximum_states: int = 100_000) -> dict:
        """Find the maximum jointly satisfiable paired-link count in one traversal."""
        if maximum_states < 1:
            raise ValueError("maximum states must be positive")
        if not self.start_states or not self.accept_states:
            return {
                "status": "incompatible",
                "maximum_satisfied": None,
                "visited_filter_states": 0,
                "peak_frontier_states": 0,
                "maximum_states": maximum_states,
            }
        accept = set(self.accept_states)
        moves = self._moves
        queue = deque()
        seen = set()
        for node in self.start_states:
            state = (node, self._initial_filter_state(self.node_labels[node]), 0)
            queue.append(state)
            seen.add(state)
        peak_frontier = len(queue)
        maximum_satisfied = None
        while queue:
            node, filters, bridges_used = queue.popleft()
            ordered, paired = filters
            ordered_accept = all(
                progress == len(row.walk)
                for progress, row in zip(ordered, self.ordered_constraints, strict=True)
            )
            if node in accept and ordered_accept:
                support = sum(row.accepted for row in paired)
                maximum_satisfied = (
                    support
                    if maximum_satisfied is None
                    else max(maximum_satisfied, support)
                )
            for following, labels, uses_bridge in moves[node]:
                next_bridge_count = bridges_used + uses_bridge
                if next_bridge_count > self.maximum_bridge_walks_used:
                    continue
                advanced = (
                    following,
                    self._advance_move_filters(filters, labels, uses_bridge),
                    next_bridge_count,
                )
                if advanced in seen:
                    continue
                seen.add(advanced)
                if len(seen) > maximum_states:
                    return {
                        "status": "resource_unresolved",
                        "maximum_satisfied": None,
                        "visited_filter_states": len(seen),
                        "peak_frontier_states": max(peak_frontier, len(queue)),
                        "maximum_states": maximum_states,
                    }
                queue.append(advanced)
                peak_frontier = max(peak_frontier, len(queue))
        return {
            "status": "compatible" if maximum_satisfied is not None else "incompatible",
            "maximum_satisfied": maximum_satisfied,
            "visited_filter_states": len(seen),
            "peak_frontier_states": peak_frontier,
            "maximum_states": maximum_states,
        }

    def compatibility_audit(self, maximum_states: int = 100_000) -> dict:
        """Audit exact filter reachability without enumerating complete paths."""
        if maximum_states < 1:
            raise ValueError("maximum states must be positive")
        if not self.start_states or not self.accept_states:
            return {
                "status": "incompatible",
                "compatible": False,
                "visited_filter_states": 0,
                "peak_frontier_states": 0,
                "maximum_states": maximum_states,
            }
        accept = set(self.accept_states)
        moves = self._moves
        queue = deque()
        seen = set()
        for node in self.start_states:
            state = (node, self._initial_filter_state(self.node_labels[node]), 0)
            queue.append(state)
            seen.add(state)
        peak_frontier = len(queue)
        while queue:
            node, filters, bridges_used = queue.popleft()
            if node in accept and self._filters_accept(filters):
                return {
                    "status": "compatible",
                    "compatible": True,
                    "visited_filter_states": len(seen),
                    "peak_frontier_states": peak_frontier,
                    "maximum_states": maximum_states,
                }
            for following, labels, uses_bridge in moves[node]:
                next_bridge_count = bridges_used + uses_bridge
                if next_bridge_count > self.maximum_bridge_walks_used:
                    continue
                advanced = (
                    following,
                    self._advance_move_filters(filters, labels, uses_bridge),
                    next_bridge_count,
                )
                if advanced in seen:
                    continue
                seen.add(advanced)
                if len(seen) > maximum_states:
                    return {
                        "status": "resource_unresolved",
                        "compatible": None,
                        "visited_filter_states": len(seen),
                        "peak_frontier_states": max(peak_frontier, len(queue)),
                        "maximum_states": maximum_states,
                    }
                queue.append(advanced)
                peak_frontier = max(peak_frontier, len(queue))
        return {
            "status": "incompatible",
            "compatible": False,
            "visited_filter_states": len(seen),
            "peak_frontier_states": peak_frontier,
            "maximum_states": maximum_states,
        }

    def compatibility(self, maximum_states: int = 100_000) -> bool | None:
        """Return compatible/incompatible/unresolved without enumerating paths."""
        return self.compatibility_audit(maximum_states)["compatible"]

    def iter_paths(
        self,
        *,
        limit: int | None = None,
        maximum_edges: int | None = None,
    ) -> Iterator[SpherePath]:
        """Yield concrete members lazily; no member list is retained."""
        if limit is not None and limit < 1:
            raise ValueError("path limit must be positive")
        if maximum_edges is not None and maximum_edges < 0:
            raise ValueError("maximum edges must be non-negative")
        if not self.is_acyclic and maximum_edges is None:
            raise ValueError("cyclic languages require a maximum edge bound for output")

        accept = set(self.accept_states)
        moves = self._moves
        emitted = 0
        for start in self.start_states:
            if limit is not None and emitted >= limit:
                return
            filters = self._initial_filter_state(self.node_labels[start])
            path = [self.node_labels[start]]
            # Mutable frames avoid Python recursion and retain only one DFS
            # branch: [node, filters, bridges, next-move, accept-checked, appended].
            frames: list[list] = [[start, filters, 0, 0, False, 1]]
            while frames:
                (
                    node,
                    current_filters,
                    bridges_used,
                    next_index,
                    accept_checked,
                    appended,
                ) = frames[-1]
                if not accept_checked:
                    frames[-1][4] = True
                    if node in accept and self._filters_accept(current_filters):
                        kmers = tuple(path)
                        emitted += 1
                        yield SpherePath(
                            kmers,
                            kmers[0] + "".join(kmer[-1] for kmer in kmers[1:]),
                        )
                        if limit is not None and emitted >= limit:
                            return
                if maximum_edges is not None and len(path) - 1 >= maximum_edges:
                    frames.pop()
                    del path[-appended:]
                    continue
                available = moves[node]
                if next_index >= len(available):
                    frames.pop()
                    del path[-appended:]
                    continue
                following, labels, uses_bridge = available[next_index]
                frames[-1][3] += 1
                next_bridge_count = bridges_used + uses_bridge
                if next_bridge_count > self.maximum_bridge_walks_used:
                    continue
                if maximum_edges is not None and len(path) - 1 + len(labels) > maximum_edges:
                    continue
                advanced = self._advance_move_filters(
                    current_filters, labels, uses_bridge
                )
                path.extend(labels)
                frames.append(
                    [following, advanced, next_bridge_count, 0, False, len(labels)]
                )

    def path_count(
        self,
        *,
        cap: int | None = None,
        maximum_edges: int | None = None,
    ) -> int:
        """Count members by dynamic programming, without materializing paths."""
        if cap is not None and cap < 1:
            raise ValueError("count cap must be positive")
        if not self.is_acyclic and maximum_edges is None:
            raise ValueError(
                "cyclic languages require a maximum edge bound for counting"
            )
        moves = self._moves
        accept = set(self.accept_states)

        def bounded(value: int) -> int:
            return min(value, cap) if cap is not None else value

        if not self.is_acyclic:
            frontiers = [defaultdict(int) for _ in range(maximum_edges + 1)]
            for start in self.start_states:
                key = (start, self._initial_filter_state(self.node_labels[start]), 0)
                frontiers[0][key] = bounded(frontiers[0][key] + 1)
            total = 0
            for edge_count, frontier in enumerate(frontiers):
                for (node, filters, bridges_used), count in frontier.items():
                    if node in accept and self._filters_accept(filters):
                        total = bounded(total + count)
                        if cap is not None and total >= cap:
                            return cap
                    for following, labels, uses_bridge in moves[node]:
                        next_bridge_count = bridges_used + uses_bridge
                        next_edge_count = edge_count + len(labels)
                        if (
                            next_bridge_count > self.maximum_bridge_walks_used
                            or next_edge_count > maximum_edges
                        ):
                            continue
                        advanced = self._advance_move_filters(
                            filters, labels, uses_bridge
                        )
                        key = (following, advanced, next_bridge_count)
                        target = frontiers[next_edge_count]
                        target[key] = bounded(target[key] + count)
            return total

        indegree = [0] * self.state_count
        endpoint_edges = {
            (left, right) for left, rows in enumerate(moves) for right, _, _ in rows
        }
        for _left, right in endpoint_edges:
            indegree[right] += 1
        queue = deque(index for index, value in enumerate(indegree) if value == 0)
        topological = []
        while queue:
            node = queue.popleft()
            topological.append(node)
            for following in sorted(
                {right for right, _, _ in moves[node]}
            ):
                indegree[following] -= 1
                if indegree[following] == 0:
                    queue.append(following)

        states: list[
            dict[tuple[tuple[tuple[int, ...], tuple[_PairProgress, ...]], int], int]
        ] = [
            defaultdict(int) for _ in self.node_labels
        ]
        for start in self.start_states:
            filters = self._initial_filter_state(self.node_labels[start])
            states[start][(filters, 0)] = bounded(states[start][(filters, 0)] + 1)
        total = 0
        for node in topological:
            for (filters, bridges_used), count in states[node].items():
                if node in accept and self._filters_accept(filters):
                    total = bounded(total + count)
                    if cap is not None and total >= cap:
                        return cap
                for following, labels, uses_bridge in moves[node]:
                    next_bridge_count = bridges_used + uses_bridge
                    if next_bridge_count > self.maximum_bridge_walks_used:
                        continue
                    advanced = self._advance_move_filters(
                        filters, labels, uses_bridge
                    )
                    key = (advanced, next_bridge_count)
                    states[following][key] = bounded(
                        states[following][key] + count
                    )
        return total

    def accepts_kmer_path(self, kmers: tuple[str, ...]) -> bool:
        if not kmers:
            return False
        state_for = {label: state for state, label in enumerate(self.node_labels)}
        start = state_for.get(kmers[0])
        if start is None or start not in self.start_states:
            return False
        frontier = {
            (0, start, self._initial_filter_state(kmers[0]), 0)
        }
        seen = set(frontier)
        accept = set(self.accept_states)
        while frontier:
            following_frontier = set()
            for index, node, filters, bridges_used in frontier:
                if index == len(kmers) - 1:
                    if node in accept and self._filters_accept(filters):
                        return True
                    continue
                for following, labels, uses_bridge in self._moves[node]:
                    next_bridge_count = bridges_used + uses_bridge
                    stop = index + len(labels) + 1
                    if (
                        next_bridge_count > self.maximum_bridge_walks_used
                        or stop > len(kmers)
                        or tuple(kmers[index + 1 : stop]) != labels
                    ):
                        continue
                    row = (
                        stop - 1,
                        following,
                        self._advance_move_filters(filters, labels, uses_bridge),
                        next_bridge_count,
                    )
                    if row not in seen:
                        seen.add(row)
                        following_frontier.add(row)
            frontier = following_frontier
        return False

    def accepts_sequence(self, sequence: str) -> bool:
        return self.accepts_kmer_path(sequence_to_kmer_walk(sequence, self.k))

    def summary(self) -> dict:
        compatibility = self.compatibility()
        return {
            "status": (
                "compatible"
                if compatibility is True
                else "incompatible"
                if compatibility is False
                else "resource_unresolved"
            ),
            "membership_sha256": self.membership_sha256,
            "state_sha256": self.state_sha256,
            "k": self.k,
            "graph_state_count": self.state_count,
            "graph_edge_count": self.edge_count,
            "bridge_walk_count": self.bridge_walk_count,
            "maximum_bridge_walks_used": self.maximum_bridge_walks_used,
            "symbolic_constraint_count": self.symbolic_constraint_count,
            "read_count": self.read_count,
            "unique_observed_walk_count": len(self.observed_walk_support),
            "paths_materialized": False,
            "reference_candidate_count": 0,
            "rank_pruning_used": False,
        }


@dataclass(frozen=True, order=True)
class SpherePathAlternative:
    """One conjunctive explanation inside an outer path-language union."""

    alternative_id: str
    language: SpherePathEquivalence
    evidence_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class SpherePathUnionEquivalence:
    """Canonical outer union of conjunctive sphere-path explanations.

    Every alternative shares one immutable observed graph.  A local alternative
    may carry its own bounded bridge opinions over that graph. Alternatives are
    explanations of the same observation pool, not independent votes, so union
    membership is Boolean and never sums support across alternatives.
    """

    carrier: SpherePathEquivalence
    alternatives: tuple[SpherePathAlternative, ...]

    def __post_init__(self) -> None:
        if tuple(sorted(self.alternatives)) != self.alternatives:
            raise ValueError("sphere union alternatives must be canonically sorted")
        identifiers = tuple(row.alternative_id for row in self.alternatives)
        if len(set(identifiers)) != len(identifiers):
            raise ValueError("sphere union alternative ids must be unique")
        if any(
            row.language.observed_graph_sha256 != self.carrier.observed_graph_sha256
            for row in self.alternatives
        ):
            raise ValueError("sphere union alternatives must share one observed graph")

    @property
    def state_count(self) -> int:
        return self.carrier.state_count

    @property
    def edge_count(self) -> int:
        return self.carrier.edge_count

    @property
    def membership_sha256(self) -> str:
        return _hash(
            {
                "carrier": self.carrier.observed_graph_sha256,
                "alternatives": [
                    {
                        "alternative_id": row.alternative_id,
                        "membership_sha256": row.language.membership_sha256,
                    }
                    for row in self.alternatives
                ],
            }
        )

    @property
    def state_sha256(self) -> str:
        return _hash(
            {
                "membership_sha256": self.membership_sha256,
                "carrier_state_sha256": self.carrier.state_sha256,
                "alternatives": [
                    {
                        "alternative_id": row.alternative_id,
                        "state_sha256": row.language.state_sha256,
                        "evidence_ids": row.evidence_ids,
                    }
                    for row in self.alternatives
                ],
            }
        )

    def compatibility_audit(self, maximum_states: int = 100_000) -> dict:
        if maximum_states < 1:
            raise ValueError("maximum states must be positive")
        rows = []
        for alternative in self.alternatives:
            audit = alternative.language.compatibility_audit(maximum_states)
            rows.append({"alternative_id": alternative.alternative_id, **audit})
        compatible = any(row["compatible"] is True for row in rows)
        unresolved = not compatible and any(row["compatible"] is None for row in rows)
        return {
            "status": (
                "compatible"
                if compatible
                else "resource_unresolved"
                if unresolved
                else "incompatible"
            ),
            "compatible": True if compatible else None if unresolved else False,
            "visited_filter_states": sum(row["visited_filter_states"] for row in rows),
            "peak_frontier_states": max(
                (row["peak_frontier_states"] for row in rows), default=0
            ),
            "maximum_states_per_alternative": maximum_states,
            "alternative_count": len(rows),
            "alternatives": rows,
        }

    def compatibility(self, maximum_states: int = 100_000) -> bool | None:
        return self.compatibility_audit(maximum_states)["compatible"]

    def accepts_sequence(self, sequence: str) -> bool:
        return any(row.language.accepts_sequence(sequence) for row in self.alternatives)

    def supporting_alternative_count(self, sequence: str) -> int:
        return sum(row.language.accepts_sequence(sequence) for row in self.alternatives)

    def summary(self) -> dict:
        audit = self.compatibility_audit()
        return {
            "status": audit["status"],
            "membership_sha256": self.membership_sha256,
            "state_sha256": self.state_sha256,
            "graph_state_count": self.state_count,
            "graph_edge_count": self.edge_count,
            "alternative_count": len(self.alternatives),
            "paths_materialized": False,
            "reference_candidate_count": 0,
            "rank_pruning_used": False,
            "evidence_weights_combined_across_alternatives": False,
        }


@dataclass(frozen=True)
class SphereConstraintOpinion:
    plugin_id: str
    plugin_kind: str
    input_membership_sha256: str
    input_state_sha256: str
    proposed_membership_sha256: str
    status: str
    ordered_constraints: tuple[OrderedSphereWalkConstraint, ...] = ()
    paired_constraints: tuple[PairedSphereLinkConstraint, ...] = ()


@dataclass(frozen=True)
class SphereConstraintMergeResult:
    input_membership_sha256: str
    output_membership_sha256: str
    plugin_ids: tuple[str, ...]
    opinion_statuses: tuple[tuple[str, str], ...]
    output_is_input_subset: bool
    graph_state_count_before: int
    graph_state_count_after: int
    paths_materialized: bool
    compatibility: str


class SphereConstraintPlugin(Protocol):
    plugin_id: str
    plugin_kind: str

    def publish(self, language: SpherePathEquivalence) -> SphereConstraintOpinion: ...


def _opinion_status(
    language: SpherePathEquivalence, maximum_states: int = 100_000
) -> str:
    compatible = language.compatibility(maximum_states)
    if compatible is True:
        return "compatible"
    if compatible is False:
        return "incompatible"
    return "unresolved"


@dataclass(frozen=True)
class OrderedSphereWalkPlugin:
    plugin_id: str
    constraints: tuple[OrderedSphereWalkConstraint, ...]
    plugin_kind: str = "ordered_read_walk"
    maximum_compatibility_states: int = 100_000

    def publish(self, language: SpherePathEquivalence) -> SphereConstraintOpinion:
        proposed = language.with_ordered_constraints(self.constraints)
        return SphereConstraintOpinion(
            self.plugin_id,
            self.plugin_kind,
            language.membership_sha256,
            language.state_sha256,
            proposed.membership_sha256,
            _opinion_status(proposed, self.maximum_compatibility_states),
            ordered_constraints=self.constraints,
        )


@dataclass(frozen=True)
class PairedSphereLinkPlugin:
    plugin_id: str
    constraints: tuple[PairedSphereLinkConstraint, ...]
    plugin_kind: str = "paired_link"
    maximum_compatibility_states: int = 100_000

    def publish(self, language: SpherePathEquivalence) -> SphereConstraintOpinion:
        proposed = language.with_paired_constraints(self.constraints)
        return SphereConstraintOpinion(
            self.plugin_id,
            self.plugin_kind,
            language.membership_sha256,
            language.state_sha256,
            proposed.membership_sha256,
            _opinion_status(proposed, self.maximum_compatibility_states),
            paired_constraints=self.constraints,
        )


def publish_sphere_constraint_opinions(
    language: SpherePathEquivalence,
    plugins: Iterable[SphereConstraintPlugin],
) -> tuple[SphereConstraintOpinion, ...]:
    """Publish every opinion against one immutable pair-independent ``E0``."""
    return tuple(plugin.publish(language) for plugin in plugins)


def merge_sphere_constraint_opinions(
    language: SpherePathEquivalence,
    opinions: Iterable[SphereConstraintOpinion],
    maximum_compatibility_states: int = 100_000,
) -> tuple[SpherePathEquivalence, SphereConstraintMergeResult]:
    """Intersect canonical opinions without constructing candidate paths."""
    rows = tuple(sorted(opinions, key=lambda row: (row.plugin_id, row.plugin_kind)))
    if len({row.plugin_id for row in rows}) != len(rows):
        raise ValueError("sphere plugin ids must be unique within a merge round")
    for row in rows:
        if (
            row.input_membership_sha256 != language.membership_sha256
            or row.input_state_sha256 != language.state_sha256
        ):
            raise ValueError("stale sphere constraint opinion")
    merged = language.with_ordered_constraints(
        constraint for row in rows for constraint in row.ordered_constraints
    ).with_paired_constraints(
        constraint for row in rows for constraint in row.paired_constraints
    )
    compatible = merged.compatibility(maximum_compatibility_states)
    audit = SphereConstraintMergeResult(
        input_membership_sha256=language.membership_sha256,
        output_membership_sha256=merged.membership_sha256,
        plugin_ids=tuple(row.plugin_id for row in rows),
        opinion_statuses=tuple((row.plugin_id, row.status) for row in rows),
        output_is_input_subset=True,
        graph_state_count_before=language.state_count,
        graph_state_count_after=merged.state_count,
        paths_materialized=False,
        compatibility=(
            "compatible"
            if compatible is True
            else "incompatible"
            if compatible is False
            else "unresolved"
        ),
    )
    return merged, audit
