"""Weighted sphere graph — unified representation.

One graph carries all three information kinds:

- **short edges** (1 bp shift): k-mer adjacency from read walks;
- **long edges** (110 bp jump): paired-link (R1 <-> R2) long-range edges;
- **weights** (occurrence count): how many times each k-mer is traversed.

Collapse is add-edge + add-weight; the copy number of a loop is its node weight;
placement disambiguation uses the short+long edges jointly.
"""

from __future__ import annotations

from collections import Counter, defaultdict, deque


class WeightedSphere:
    def __init__(self, k: int = 20):
        self.k = k
        self.short: dict[str, set[str]] = defaultdict(set)
        self.long: dict[str, set[str]] = defaultdict(set)
        self.weight: Counter = Counter()

    def add_walk(self, walk: list[str]) -> None:
        """Add a read's ordered walk: short edges + weights."""
        for i in range(len(walk) - 1):
            self.short[walk[i]].add(walk[i + 1])
        for kmer in walk:
            self.weight[kmer] += 1

    def add_paired_link(self, r1_kmer: str, r2_kmer: str) -> None:
        """Add a 110 bp paired-link jump edge."""
        self.long[r1_kmer].add(r2_kmer)

    def successors(self, kmer: str) -> set[str]:
        return self.short[kmer] | self.long[kmer]

    def loop_weight(self, kmer: str) -> int:
        """Occurrence count of a k-mer (copy number only from a reference walk)."""
        return self.weight[kmer]

    def flow_ratio(self, query_kmer: str, reference_kmer: str) -> float:
        """Copy number = occurrence-flow ratio to a unique (1x) reference k-mer.

        Built from reads, each k-mer's weight is ``coverage x genome count``;
        the ratio to a unique reference k-mer cancels coverage and leaves the
        local copy number.
        """
        ref = self.weight[reference_kmer]
        if ref == 0:
            return float("nan")
        return self.weight[query_kmer] / ref

    def node_count(self) -> int:
        return len(self.weight)

    def short_edge_count(self) -> int:
        return sum(len(s) for s in self.short.values())

    def long_edge_count(self) -> int:
        return sum(len(s) for s in self.long.values())


def unique_path(graph: WeightedSphere, start: str, end: str) -> tuple[list[str] | None, int]:
    """Return (path, count) for simple mixed paths from ``start`` to ``end``.

    ``count`` is the number of distinct simple paths found (capped at 2 for the
    uniqueness test).  A count of 1 means the path is unique -> commit
    (posterior probability mass = 1.0 >= 0.95).
    """
    if start == end:
        return [start], 1
    found: list[list[str]] = []
    queue = deque([(start, [start])])
    while queue and len(found) < 2:
        node, path = queue.popleft()
        for nxt in graph.successors(node):
            if nxt in path:  # simple path: no revisit
                continue
            new_path = path + [nxt]
            if nxt == end:
                found.append(new_path)
            else:
                queue.append((nxt, new_path))
    return (found[0] if len(found) == 1 else None), len(found)
