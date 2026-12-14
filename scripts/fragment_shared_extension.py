"""Propagate sets of seed-relative starts through exact oriented overlaps."""
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache


_REVERSED_BYTES = bytes(int(f"{b:08b}"[::-1], 2) for b in range(256))


def bit_indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


@dataclass(frozen=True)
class PairedStarts:
    """All pairs (L, R) with registered endpoints and verified shift R - L."""

    origin: int
    left: int
    right: int
    deltas: int

    def rows(self, left_mask, right_mask, spend):
        """Yield left index and compatible relative right shifts in that row."""
        rights = self.right & right_mask
        if not rights or not self.deltas:
            return
        for index in bit_indices(self.left & left_mask):
            spend()
            shifts = self.deltas & (rights >> index)
            if shifts:
                yield index, shifts

    def starts(self, left_mask, right_mask, spend):
        for index, shifts in self.rows(left_mask, right_mask, spend):
            left = self.origin + index
            for delta in bit_indices(shifts):
                yield left, left + delta

    def exceeds(self, count, spend):
        for _, shifts in self.rows(self.left, self.right, spend):
            count -= shifts.bit_count()
            if count < 0:
                return True
        return False


def shared_offsets(offsets, paired_types, whole_overlaps, config, verify, spend, covered):
    """Compute the same monotone placement closure as scalar paired propagation.

    A bit is one possible start for one oriented sequence. Pair compatibility
    activates endpoints only; certificates and molecular ownership are built
    downstream from the complete set of starts.
    """
    low = config.minimum_start
    width = config.maximum_start - low + 1
    known = defaultdict(int)
    active = defaultdict(int)
    changed = {}
    for raw, starts in offsets.items():
        known[raw] = sum(1 << (pos - low) for pos in starts)
        changed[raw] = known[raw]

    @lru_cache(maxsize=1024)
    def mirror(mask):
        count = (width + 7) // 8
        return int.from_bytes(mask.to_bytes(count, "little").translate(_REVERSED_BYTES), "big") >> (8 * count - width)

    @lru_cache(maxsize=None)
    def geometry(second_length):
        lo = max(0, config.minimum_insert - second_length)
        hi = min(width - 1, config.maximum_insert - second_length)
        if lo > hi:
            return 0
        if config.allowed_inserts:
            return sum(1 << (size - second_length) for size in set(config.allowed_inserts)
                       if lo <= size - second_length <= hi)
        return (1 << (hi + 1)) - (1 << lo)

    compatible = {}

    def matches(pair, start, partners):
        # Mirroring both mates lets either new endpoint use the same positive
        # insert-delta mask. Verify a particular sequence pair and delta once.
        spend()
        unknown, valid = compatible.get(pair, (geometry(len(pair[1])), 0))
        deltas = partners >> start
        candidates = deltas & unknown
        if candidates:
            for delta in bit_indices(candidates):
                if verify(*pair, delta, 0):
                    valid |= 1 << delta
            compatible[pair] = unknown & ~candidates, valid
        return (deltas & valid) << start

    # For a bounded local field pack all destinations of an exact oriented
    # arm at relative origin zero. Translating this stencil places *all* its
    # outgoing edges at once. Rows correspond to positions, columns to arms.
    arms = tuple(paired_types)
    ids = {raw: i for i, raw in enumerate(arms)}
    stride = len(arms)
    field = (1 << (width * stride)) - 1
    settled = 0
    for raw, positions in known.items():
        for start in bit_indices(positions):
            settled |= 1 << (start * stride + ids[raw])

    # An overlap shift lies within an arm length. Size the cache by the
    # largest possible pattern, including both signs of shift.
    max_shift = min(width - 1, max(map(len, arms), default=0))
    bytes_per_pattern = 64 + ((2 * max_shift + 1) * stride + 7) // 8 * 2
    cache_entries = max(1, 32 * 1024 * 1024 // bytes_per_pattern)

    @lru_cache(maxsize=cache_entries)
    def stencil(source):
        neighbors = whole_overlaps(source)
        nearby = [(ids[target], delta) for target, delta in neighbors if abs(delta) < width]
        if not nearby:
            return 0, 0
        origin = min(delta for _, delta in nearby)
        bits = 0
        for target, delta in nearby:
            spend()
            bits |= 1 << ((delta - origin) * stride + target)
        return origin, bits

    while changed:
        wave = defaultdict(int)
        for raw, added in changed.items():
            for first, second in sorted(paired_types[raw]):
                pair = first, second
                if raw == first and known[second]:
                    for start in bit_indices(added):
                        rights = matches(pair, start, known[second])
                        if rights:
                            wave[first] |= 1 << start
                            wave[second] |= rights
                if raw == second and known[first]:
                    # Pairs where both endpoints are new were checked above.
                    old_lefts = known[first] & ~changed.get(first, 0)
                    if old_lefts:
                        partners = mirror(old_lefts)
                        lefts = 0
                        for right in bit_indices(added):
                            compatible_lefts = matches(pair, width - 1 - right, partners)
                            if compatible_lefts:
                                wave[second] |= 1 << right
                                lefts |= compatible_lefts
                        wave[first] |= mirror(lefts)

        changed = defaultdict(int)
        for source, mask in wave.items():
            fresh = mask & ~active[source]
            if not fresh:
                continue
            active[source] |= fresh
            fresh &= ~covered(source)
            if not fresh:
                continue
            origin, pattern = stencil(source)
            for start in bit_indices(fresh):
                spend()
                shift = (start + origin) * stride
                translated = (pattern << shift) & field if shift >= 0 else (pattern >> -shift) & field
                added = translated & ~settled
                settled |= added
                for index in bit_indices(added):
                    pos, arm = divmod(index, stride)
                    target = arms[arm]
                    bit = 1 << pos
                    known[target] |= bit
                    changed[target] |= bit
    for raw, mask in known.items():
        if mask:
            offsets[raw] = {low + i for i in bit_indices(mask)}
    return {pair: PairedStarts(low, known[pair[0]], known[pair[1]], compatible.get(pair, (0, 0))[1])
            for pair in {ends for partners in paired_types.values() for ends in partners}}
