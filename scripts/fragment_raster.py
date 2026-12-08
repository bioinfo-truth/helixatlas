"""Propose seed-local shape on fixed grids while retaining the raw pairing evidence."""

from array import array
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass
from itertools import product
from time import perf_counter

from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_seed_geometry import admissible_insert


BASE = {base: index for index, base in enumerate("ACGT")}


@dataclass(frozen=True, order=True)
class Projection:
    starts: tuple[int, int]
    reversed: bool = False


@dataclass(frozen=True)
class Shape:
    conflicts: tuple[int, ...]
    split_sites: tuple[int, ...]
    merge_sites: tuple[int, ...]
    occupied_base_cells: int
    occupied_transition_cells: int
    occupied_geometry_cells: int
    scanned_cells: int


def strands(pair):
    return pair[0], reverse_complement(pair[1])


def covers(start, width, sites):
    first = bisect_left(sites, start)
    return first < len(sites) and sites[first] < start + width


class FragmentRaster:
    """A base-transition view and a paired-start view of the same seed frame."""

    def __init__(self, seed, seed_offset, config, *, k=25, stride=4, bin_size=8):
        self.length = len(seed.r1)
        if (not 1 <= k <= self.length or stride < 1 or bin_size < 1 or seed_offset is None
                or not admissible_insert(config, self.length + seed_offset) or seed_offset < 0 or len(seed.r2) != self.length
                or not config.minimum_start <= 0 <= seed_offset <= config.maximum_start
                or set(seed.r1 + seed.r2) - BASE.keys()):
            raise ValueError("seed does not fit the raster frame")
        self.config = config
        self.k, self.stride, self.bin_size = k, stride, bin_size
        self.origin = config.minimum_start
        self.width = config.maximum_start - self.origin + self.length
        self.bins = (config.maximum_start - self.origin) // bin_size + 1
        self.base = array("Q", [0]) * (4 * self.width)
        self.transitions = array("Q", [0]) * (16 * (self.width - 1))
        self.geometry = array("Q", [0]) * (self.bins * self.bins)
        self.anchors = defaultdict(set)
        seed_pair = (seed.r1, seed.r2)
        seed_starts = (0, seed_offset)
        self._add_anchors(strands(seed_pair), seed_starts)
        self.seed = seed, seed_starts
        self.rows = {seed.pair_id: seed}
        self.members = defaultdict(list)
        self.placements = {}
        self._paint(strands(seed_pair), seed_starts, 1)

    def _add_anchors(self, oriented, starts):
        for raw, start in zip(oriented, starts, strict=True):
            for offset in range(self.length - self.k + 1):
                self.anchors[raw[offset:offset + self.k]].add(start + offset)

    def _starts(self, raw):
        return {position - offset for offset in range(0, self.length - self.k + 1, self.stride)
                for position in self.anchors.get(raw[offset:offset + self.k], ())
                if self.origin <= position - offset <= self.config.maximum_start}

    def _project(self, pair):
        proposals = []
        for swapped, ordered in enumerate((pair, pair[::-1])):
            first, second = strands(ordered)
            for left, right in product(self._starts(first), self._starts(second)):
                displacement = right - left
                if (displacement >= 0 and admissible_insert(self.config, self.length + displacement)
                        and agrees(first, second, displacement, 0)):
                    proposals.append(Projection((left, right), bool(swapped)))
        return tuple(sorted(proposals))

    def _paint(self, oriented, starts, count):
        previous_end = None
        for start, raw in zip(starts, oriented, strict=True):
            offset = start - self.origin
            for i, base in enumerate(raw):
                if previous_end is None or start + i >= previous_end:
                    self.base[4 * (offset + i) + BASE[base]] += count
            for i, (left, right) in enumerate(zip(raw, raw[1:])):
                if previous_end is None or start + i + 1 >= previous_end:
                    self.transitions[16 * (offset + i) + 4 * BASE[left] + BASE[right]] += count
            previous_end = start + len(raw)
        left, right = ((start - self.origin) // self.bin_size for start in starts)
        self.geometry[left * self.bins + right] += count

    def add(self, observations):
        """Persist physical identity, project each distinct paired sequence, and add its weight."""
        incoming = {}
        members = defaultdict(list)
        for row in observations:
            previous = self.rows.get(row.pair_id) or incoming.get(row.pair_id)
            if previous is not None:
                if row != previous:
                    raise ValueError(f"conflicting evidence for {row.pair_id!r}")
                continue
            pair = row.r1, row.r2
            if pair not in self.members and pair not in members and any(
                    len(raw) != self.length or set(raw) - BASE.keys() for raw in pair):
                raise ValueError(f"expected fixed-length ACGT reads for {row.pair_id!r}")
            incoming[row.pair_id] = row
            members[pair].append(row.pair_id)
        painted = 0
        start = perf_counter()
        for pair, owners in members.items():
            if pair not in self.placements:
                self.placements[pair] = self._project(pair)
            options = self.placements[pair]
            if len(options) == 1:
                option = options[0]
                self._paint(strands(pair[::-1] if option.reversed else pair), option.starts, len(owners))
                painted += 1
            self.members[pair].extend(owners)
        self.rows.update(incoming)
        return {"painted_sequence_groups": painted, "projection_seconds": perf_counter() - start}

    def recognize(self):
        conflicts = tuple(self.origin + i for i in range(self.width)
                          if sum(bool(x) for x in self.base[4 * i:4 * (i + 1)]) > 1)
        splits, merges = [], []
        for step in range(self.width - 1):
            edges = self.transitions[16 * step:16 * (step + 1)]
            if any(sum(bool(x) for x in edges[4 * base:4 * (base + 1)]) > 1 for base in range(4)):
                splits.append(self.origin + step)
            if any(sum(bool(x) for x in edges[base::4]) > 1 for base in range(4)):
                merges.append(self.origin + step + 1)
        return Shape(conflicts, tuple(splits), tuple(merges), sum(map(bool, self.base)),
                     sum(map(bool, self.transitions)), sum(map(bool, self.geometry)),
                     len(self.base) + len(self.transitions) + len(self.geometry))

    def expand_once(self):
        """Propose another layer from the currently unique, seed-linked placements."""
        for pair, options in self.placements.items():
            if len(options) == 1:
                option = options[0]
                self._add_anchors(strands(pair[::-1] if option.reversed else pair), option.starts)

        for cells in (self.base, self.transitions, self.geometry):
            cells[:] = array("Q", [0]) * len(cells)
        seed, starts = self.seed
        self._paint(strands((seed.r1, seed.r2)), starts, 1)
        for pair, members in self.members.items():
            options = self._project(pair)
            self.placements[pair] = options
            if len(options) == 1:
                option = options[0]
                self._paint(strands(pair[::-1] if option.reversed else pair), option.starts, len(members))
        return sum(map(len, self.anchors.values()))

    def audit(self, shape):
        """Enumerate provenance to check at conflict sites, plus unplaced observations."""
        groups = {"background": [], "conflict": [], "ambiguous": [], "unprojected": []}
        for pair, members in self.members.items():
            options = self.placements[pair]
            if not options:
                groups["unprojected"].append(members)
            elif len(options) > 1:
                groups["ambiguous"].append(members)
            elif any(covers(start, self.length, shape.conflicts) for start in options[0].starts):
                groups["conflict"].append(members)
            else:
                groups["background"].append(members)
        return groups
