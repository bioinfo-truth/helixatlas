"""Route oriented, positioned observations through the discordant sites of a seed-local track."""
from dataclasses import dataclass
from functools import lru_cache

from scripts.fragment_shared_extension import bit_indices


@lru_cache(maxsize=1024)
def base_planes(raw):
    """The four bitmaps share the coordinate system of this arm's start."""
    planes = dict.fromkeys("ACGT", 0)
    for offset, base in enumerate(raw):
        planes[base] |= 1 << offset
    return tuple(planes.values())


@dataclass(frozen=True)
class TrackFork:
    position: int
    observed: dict[str, int]
    compatible: dict[str, int]
    uncovered: int


class TrackBranches:
    """Each row is one joint footprint. A missing site imposes no base constraint."""

    def __init__(self, origin, spend):
        self.origin = origin
        self.spend = spend
        self.rows = []
        self.members = []
        self.row_ids = {}
        self.union = [0] * 4
        self.columns = {}
        self._field = lru_cache(maxsize=512)(self._candidate_field)
        self._route = lru_cache(maxsize=1024)(self._extend_footprint)

    def footprint(self, arms):
        planes = [0] * 4
        for start, raw in arms:
            shift = start - self.origin
            for i, bits in enumerate(base_planes(raw)):
                planes[i] |= bits << shift
        return tuple(planes)

    def register(self, member, arms):
        # Contact membership also depends on which mate covers the anchor.
        arms = tuple(arms)
        index = self.row_ids.get(arms)
        if index is None:
            self.spend()
            index = len(self.rows)
            self.row_ids[arms] = index
            planes = self.footprint(arms)
            self.rows.append(planes)
            self.members.append([])
            for i, bits in enumerate(planes):
                self.union[i] |= bits
        self.members[index].append(member)
        return 1 << index

    def _candidate_field(self, candidates):
        if candidates == (1 << len(self.rows)) - 1:
            return tuple(self.union)
        combined = [0] * 4
        for i in bit_indices(candidates):
            self.spend()
            for base, bits in enumerate(self.rows[i]):
                combined[base] |= bits
        return tuple(combined)

    def column(self, offset, candidates):
        """Fill just the rows reached at this branch; later queries can extend it."""
        indexed, masks = self.columns.get(offset, (0, [0] * 4))
        site = 1 << offset
        for i in bit_indices(candidates & ~indexed):
            self.spend()
            for base, bits in enumerate(self.rows[i]):
                if bits & site:
                    masks[base] |= 1 << i
        self.columns[offset] = indexed | candidates, masks
        return masks

    def next_fork(self, candidates, start):
        """Find the next coordinate at which the surviving sources observe two bases."""
        self.spend()
        seen = conflicts = 0
        for plane in self._field(candidates):
            conflicts |= seen & plane
            seen |= plane
        lower = max(0, start - self.origin)
        conflicts = (conflicts >> lower) << lower
        if not conflicts:
            return None
        offset = (conflicts & -conflicts).bit_length() - 1
        masks = self.column(offset, candidates)
        observed = {base: rows & candidates for base, rows in zip("ACGT", masks, strict=True)
                    if rows & candidates}
        uncovered = candidates & ~(masks[0] | masks[1] | masks[2] | masks[3])
        compatible = {}
        for base in observed:
            allowed = candidates
            for other, rows in observed.items():
                if other != base:
                    allowed &= ~rows
            compatible[base] = allowed
        return TrackFork(self.origin + offset, observed, compatible, uncovered)

    def extend(self, candidates, arms):
        if not candidates:
            return 0
        self.spend()
        return self._route(candidates, self.footprint(arms))

    def _extend_footprint(self, candidates, query):
        # For a parent observing base i, any other observed query base conflicts.
        forbidden = tuple(query[(i+1)%4] | query[(i+2)%4] | query[(i+3)%4] for i in range(4))
        while candidates:
            self.spend()
            conflicts = 0
            for observed, different in zip(self._field(candidates), forbidden, strict=True):
                conflicts |= observed & different
            if not conflicts:
                break
            # Skip the identical stretch. After resolving the first discordant
            # coordinate, only the surviving joint footprints can branch again.
            site = conflicts & -conflicts
            masks = self.column(site.bit_length()-1, candidates)
            for rows, different in zip(masks, forbidden, strict=True):
                if site & different:
                    candidates &= ~rows
        return candidates

    def anchors(self, buckets, arms):
        contacts = [0, 0]
        for masks in buckets:
            self.spend()
            contacts[0] |= masks[0]
            contacts[1] |= masks[1]
        compatible = self.extend(contacts[0] | contacts[1], arms)
        for mate, contact in enumerate(contacts):
            for i in bit_indices(compatible & contact):
                for parent in self.members[i]:
                    self.spend()
                    yield parent, mate
