"""A factored family of sufficient physical-placement sets for one child."""
from collections import Counter, defaultdict
from functools import lru_cache


def bounded_family(keys, row_count):
    # Limits only the auxiliary diagram. Larger families use the exact trie.
    entries = sum(map(len, keys))
    return (bool(keys) and entries <= 8192 and entries * row_count <= 32 * 1024 * 1024
            and max(map(len, keys)) <= 128)


class PlacementFamily:
    """Paths choose one placement per edge. Equal suffix families share a node."""

    def __init__(self, keys, spend):
        counts = Counter(member for key in keys for member in key)
        order = sorted(counts, key=lambda member: (-counts[member], member))
        self.labels = {member: i for i, member in enumerate(order)}
        self.nodes = [()]  # Node zero accepts the empty remaining requirement.
        tree = {}
        for key in keys:
            spend()
            current = tree
            for label in sorted(self.labels[m] for m in key):
                current = current.setdefault(label, {})
            current[None] = True

        interned = {}

        def pack(branch):
            if None in branch:
                return 0  # All longer paths here imply this sufficient subset.
            groups = defaultdict(int)
            for label, child in branch.items():
                groups[pack(child)] |= 1 << label
            signature = tuple(sorted(groups.items()))
            if signature not in interned:
                spend()
                interned[signature] = len(self.nodes)
                self.nodes.append(signature)
            return interned[signature]

        self.root = pack(tree)

    def cover_fixed(self, by_layout, rows, child, spend):
        """Evaluate once for a pool of upstream proofs with the child already fixed."""
        available = {1 << i: (rows if member == child else by_layout.get(member, 0))
                     for member, i in self.labels.items()}
        matches = [rows]
        for edges in self.nodes[1:]:
            spend()
            found = 0
            for tail, labels in edges:
                if not matches[tail]:
                    continue
                alternatives = 0
                while labels:
                    bit = labels & -labels
                    alternatives |= available[bit]
                    labels ^= bit
                found |= alternatives & matches[tail]
            matches.append(found)
        return matches[self.root]

    def matching_rows(self, by_layout, all_rows, spend):
        """Return a query computing all right rows covered given fixed left placements."""
        supports = [0]
        for node in self.nodes[1:]:
            variables = 0
            for child, labels in node:
                variables |= labels | supports[child]
            supports.append(variables)

        right = {1 << label: by_layout.get(member, 0) for member, label in self.labels.items()}
        edge_rows = {}
        for edges in self.nodes:
            for _, labels in edges:
                if labels in edge_rows:
                    continue
                rows, remaining = 0, labels
                while remaining:
                    first = remaining & -remaining
                    rows |= right[first]
                    remaining ^= first
                edge_rows[labels] = rows

        memo = {}
        # Bound retained right-row bitmaps for unusually wide witness pools.
        entry_bytes = 112 + (all_rows.bit_length() + len(self.labels) + 7) // 8
        cache_limit = max(1, (2 * 1024 * 1024) // entry_bytes)

        def evaluate(node, fixed):
            if node == 0:
                return all_rows
            state = node, fixed & supports[node]
            if state not in memo:
                spend()
                matches = 0
                for child, labels in self.nodes[node]:
                    allowed = all_rows if fixed & labels else edge_rows[labels]
                    if allowed:
                        matches |= allowed & evaluate(child, state[1])
                    if matches == all_rows:
                        break
                if len(memo) >= cache_limit:
                    memo.clear()
                memo[state] = matches
            return memo[state]

        def covered(placements):
            fixed = sum(1 << self.labels[m] for m in placements if m in self.labels)
            return evaluate(self.root, fixed)
        return covered


def indexed_parent_sources(proofs, recent, fallback, spend):
    """Index complete parent certificates once per layer for early child filtering."""
    @lru_cache(maxsize=32)
    def index(parent, latest_only):
        pool = (recent if latest_only else proofs)[parent]
        records = tuple(pool.items())
        owners, required_rows = defaultdict(int), defaultdict(int)
        for i, (key, proof) in enumerate(records):
            spend()
            bit = 1 << i
            for member in proof.layout_choices:
                owners[member.molecule] |= bit
            for member in key:
                required_rows[member] |= bit
        return records, owners, required_rows

    def for_child(child, family):
        @lru_cache(maxsize=128)
        def select(parent, name, latest_only):
            pool = recent if latest_only else proofs
            if parent is None or not 16 <= len(pool.get(parent, ())) <= 4096:
                return fallback(parent, name, latest_only)
            records, owners, required_rows = index(parent, latest_only)
            mask = (1 << len(records)) - 1
            mask &= ~owners.get(name, 0)
            if mask:
                mask &= ~family.cover_fixed(required_rows, mask, child, spend)
            selected = []
            while mask:
                first = mask & -mask
                selected.append(records[first.bit_length() - 1])
                mask ^= first
            return tuple(selected)
        return select
    return for_child
