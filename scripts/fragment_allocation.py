"""Exact count representation for exchangeable, directly anchored fragments."""

from __future__ import annotations

from collections import defaultdict, deque
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from time import perf_counter

from helixatlas_path.fragment_local import FragmentLocalConfig, _canonical
from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_growth_engine import GrowthConfig


@dataclass(frozen=True, order=True)
class AnchoredPair:
    starts: tuple[int, int]
    insert: int
    seed_spans: tuple[tuple[int, int], tuple[int, int]]


@dataclass(frozen=True)
class AllocationGroup:
    members: tuple[str, ...]
    layouts: tuple[AnchoredPair, ...]
    partial: tuple[tuple[int, int], ...]


@dataclass(frozen=True)
class Allocation:
    status: str
    seed: str
    groups: tuple[AllocationGroup, ...] = ()
    overlap_checks: int = 0
    operations: int = 0
    registration_seconds: float = 0.0
    verification_seconds: float = 0.0
    bridge: None = None

    def start_ranges(self):
        if self.status != "bounded_complete":
            return {}
        bounds = defaultdict(lambda: [0, 0])
        for group in self.groups:
            starts = {layout.starts[0] for layout in group.layouts}
            for start in starts:
                bounds[start][1] += len(group.members)
            if len(starts) == 1:
                bounds[next(iter(starts))][0] += len(group.members)
        return {start: tuple(interval) for start, interval in sorted(bounds.items())}


@dataclass(frozen=True)
class CountDecision:
    status: str
    augmentations: int = 0
    # (representative physical ID, R1 start, number of allocated members).
    distribution: tuple[tuple[str, int, int], ...] = ()


class _Limit(Exception):
    pass


def infer_allocations(seed, fragments, config=GrowthConfig()):
    """Certify every potentially reachable paired layout directly on the seed.

    The positional propagation is a relaxation of rooted pair recruitment.
    Acceleration is valid if the seed directly supports every base of each
    allowed pair in that superset. Uncovered bases could impose joint constraints.
    """
    if (config.overlap < 1 or config.maximum_hops < 1 or config.budget < 1
            or config.minimum_start > config.maximum_start
            or not 1 <= config.minimum_insert <= config.maximum_insert):
        raise ValueError("invalid growth configuration")
    started = perf_counter()
    by_id, groups = {seed.pair_id: seed}, defaultdict(list)
    for row in fragments:
        if not isinstance(row.pair_id, str) or not row.pair_id:
            raise ValueError("nonempty physical molecule id required")
        if row.pair_id in by_id:
            if by_id[row.pair_id] != row:
                raise ValueError("one molecule id has conflicting read content")
            continue
        by_id[row.pair_id] = row
        groups[row.r1, row.r2, row.q1, row.q2].append(row.pair_id)
    owners = sorted(tuple(sorted(ids)) for ids in groups.values())
    _canonical((seed, *(by_id[ids[0]] for ids in owners)), FragmentLocalConfig(k=1))
    oriented = {ids[0]: (by_id[ids[0]].r1, reverse_complement(by_id[ids[0]].r2)) for ids in owners}

    def words(raw):
        return tuple(raw[i:i + config.overlap] for i in range(len(raw) - config.overlap + 1))

    raw_words = {raw: words(raw) for raw in sorted({raw for arms in oriented.values() for raw in arms})}
    postings = defaultdict(list)
    for raw, pathlets in raw_words.items():
        for offset, word in enumerate(pathlets):
            postings[word].append((raw, offset))
    indexed = perf_counter()
    checks = operations = 0

    def spend():
        nonlocal operations
        if operations == config.budget:
            raise _Limit
        operations += 1

    @lru_cache(maxsize=None)
    def verify(reference, raw, offset, minimum):
        nonlocal checks
        spend()
        checks += 1
        return agrees(reference, raw, offset, minimum)

    def result(status, rows=()):
        return Allocation(status, seed.pair_id, rows, checks, operations,
                          indexed - started, perf_counter() - indexed)

    try:
        # Independent seed mate coordinates remain symbolic in this solver.
        other = reverse_complement(seed.r2)
        for position, word in enumerate(words(other)):
            for raw, offset in postings.get(word, ()):
                if verify(other, raw, position - offset, config.overlap):
                    return result("conditional_scope_unresolved")
        positions, direct = defaultdict(set), defaultdict(set)
        queue = deque(enumerate(words(seed.r1)))
        seen = set(queue)
        while queue:
            coordinate, word = queue.popleft()
            for raw, offset in postings.get(word, ()):
                spend()
                start = coordinate - offset
                if (not config.minimum_start <= start <= config.maximum_start
                        or start in positions[raw] or not verify(seed.r1, raw, start, 0)):
                    continue
                positions[raw].add(start)
                if verify(seed.r1, raw, start, config.overlap):
                    direct[raw].add(start)
                for local, token in enumerate(raw_words[raw]):
                    key = start + local, token
                    if key not in seen:
                        seen.add(key)
                        queue.append(key)

        rows = []
        for members in owners:
            left, right = oriented[members[0]]
            layouts = []
            for a, b in product(sorted(positions[left]), sorted(positions[right])):
                spend()
                insert = b + len(right) - a
                if (a > b or not config.minimum_insert <= insert <= config.maximum_insert
                        or config.allowed_inserts and insert not in config.allowed_inserts
                        or not verify(left, right, b - a, 0)):
                    continue
                if (a not in direct[left] or b not in direct[right]
                        or a < 0 or max(a + len(left), b + len(right)) > len(seed.r1)):
                    return result("conditional_scope_unresolved")
                spans = tuple((max(0, start), min(len(seed.r1), start + len(raw)))
                              for start, raw in ((a, left), (b, right)))
                layouts.append(AnchoredPair((a, b), insert, spans))
            partial = tuple((mate, start) for mate, raw in enumerate((left, right))
                            for start in sorted(direct[raw]))
            rows.append(AllocationGroup(members, tuple(layouts), partial))
    except _Limit:
        return result("resource_unresolved")
    return result("bounded_complete" if any(row.layouts for row in rows) else "no_local_evidence", tuple(rows))


def check_counts(inference, counts, budget=100_000):
    """Query exact R1-start totals via integer flow, retaining full layouts in the groups."""
    if inference.status != "bounded_complete":
        return CountDecision(inference.status)
    if budget < 1:
        raise ValueError("positive allocation query budget required")
    if any(type(start) is not int or type(amount) is not int or amount < 0 for start, amount in counts.items()):
        raise ValueError("require integer positions and nonnegative integer counts")
    groups = [group for group in inference.groups if group.layouts]
    total = sum(len(group.members) for group in groups)
    starts = inference.start_ranges()
    if sum(counts.values()) != total or any(amount and start not in starts for start, amount in counts.items()):
        return CountDecision("infeasible")

    root, sink = ("root", 0), ("sink", 0)
    residual = defaultdict(dict)
    related = []

    def add(a, b, capacity):
        residual[a][b] = capacity
        residual[b][a] = 0

    for index, group in enumerate(groups):
        origin = ("group", index)
        add(root, origin, len(group.members))
        for start in sorted({layout.starts[0] for layout in group.layouts}):
            destination = ("start", start)
            add(origin, destination, len(group.members))
            related.append((group.members[0], start, origin, destination))
    for start in starts:
        add(("start", start), sink, counts.get(start, 0))

    value = augmentations = traversed = 0
    while value < total:
        queue = deque([root])
        parent = {root: None}
        while queue and sink not in parent:
            node = queue.popleft()
            for neighbor, available in residual[node].items():
                if traversed == budget:
                    return CountDecision("resource_unresolved", augmentations)
                traversed += 1
                if available and neighbor not in parent:
                    parent[neighbor] = node
                    queue.append(neighbor)
        if sink not in parent:
            return CountDecision("infeasible", augmentations)
        path, node = [], sink
        while node != root:
            path.append((parent[node], node))
            node = parent[node]
        moved = min(residual[a][b] for a, b in path)
        for a, b in path:
            residual[a][b] -= moved
            residual[b][a] += moved
        value += moved
        augmentations += 1
    return CountDecision("feasible", augmentations, tuple(
        (name, start, residual[end][begin]) for name, start, begin, end in related if residual[end][begin]
    ))
