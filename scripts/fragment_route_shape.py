"""Screen a crossing by its observed entry and exit before verifying shared sequence."""
from bisect import bisect_left, bisect_right
from collections import OrderedDict
from functools import lru_cache, partial

from scripts.dynamic_local_deconvolution import agrees


class CrossingShape:
    def __init__(self, junctions):
        self.junctions = junctions
        self.routes = OrderedDict()
        self.boundaries = []
        for side in (0, 1):
            ordered = sorted((j.start + (len(j.core) if side else 0), i)
                             for i, j in enumerate(junctions))
            self.boundaries.append(([pos for pos, _ in ordered], [i for _, i in ordered]))
        calculate = partial(self._boundary_masks, junctions, self.boundaries)
        self.boundary_masks = lru_cache(maxsize=2048)(calculate)
        self.max_ends = []
        for jid in self.boundaries[0][1]:
            end = junctions[jid].start + len(junctions[jid].core)
            self.max_ends.append(max(self.max_ends[-1], end) if self.max_ends else end)

    def exposes(self, first, second):
        lo = min(first[0], second[0])
        hi = max(first[1], second[1])
        index = bisect_right(self.boundaries[0][0], lo) - 1
        return index < 0 or self.max_ends[index] < hi

    @staticmethod
    def _boundary_masks(junctions, boundaries, start, raw):
        """Observing a flank at p requires both bases p-1 and p."""
        masks = []
        discordant = 0
        for side, (positions, ids) in enumerate(boundaries):
            mask = 0
            lo = bisect_left(positions, start + 1)
            hi = bisect_left(positions, start + len(raw))
            for i in range(lo, hi):
                jid = ids[i]
                bit = 1 << jid
                mask |= bit
                j = junctions[jid]
                if side:
                    allele, expected = raw[positions[i] - start], j.exit
                else:
                    allele, expected = raw[positions[i] - start - 1], j.entry
                if allele != expected:
                    discordant |= bit
            masks.append(mask)
        return masks[0], masks[1], discordant

    def different(self, positioned, minimum, atlas):
        left = right = different = 0
        for start, raw in positioned:
            lmask, rmask, mismatch = self.boundary_masks(start, raw)
            left |= lmask
            right |= rmask
            different |= mismatch
        possible = left & right & different
        atlas.record_work('shape.route_junction_options', len(self.junctions))
        atlas.record_work('shape.route_junctions_excluded_by_flanks', len(self.junctions) - possible.bit_count())
        while possible:
            bit = possible & -possible
            possible ^= bit
            j = self.junctions[bit.bit_length() - 1]
            end = j.start + len(j.core)
            touched = entry = exit_seen = conflict = False
            atlas.record_work('shape.route_junctions_raw_verified', 1)
            for start, raw in positioned:
                shift = start - j.start
                overlap = min(end, start + len(raw)) - max(j.start, start)
                if overlap <= 0:
                    continue
                atlas.record_work('shape.route_raw_arm_checks', 1)
                if not agrees(j.core, raw, shift, 0):
                    continue
                touched |= overlap >= minimum
                if start < j.start < start + len(raw):
                    entry = True
                    conflict |= raw[j.start - start - 1] != j.entry
                if start < end < start + len(raw):
                    exit_seen = True
                    conflict |= raw[end - start] != j.exit
            if touched and entry and exit_seen and conflict:
                return True
        return False


def crossing_shape(atlas, junctions):
    # Snapshot mutable caller inputs. Retain only one registration at a time.
    junctions = tuple(junctions)
    shape = atlas.route_shape
    if shape is None or shape.junctions != junctions:
        shape = atlas.route_shape = CrossingShape(junctions)
    return shape


def different_route(atlas, positioned, junctions, minimum):
    shape = crossing_shape(atlas, junctions)
    key = positioned, minimum
    if key in shape.routes:
        atlas.record_work('shape.reused_positioned_routes', 1)
        shape.routes.move_to_end(key)
        return shape.routes[key]
    different = shape.different(positioned, minimum, atlas)
    if len(shape.routes) == 2048:
        shape.routes.popitem(last=False)
    shape.routes[key] = different
    return different


def proof_pair_allowed(family, layout, spans, atlas):
    from scripts.fragment_raster import strands
    from scripts.fragment_trunk_links import route_status

    atlas.record_work('shape.proof_span_pairs', 1)
    exposed = crossing_shape(atlas, family.junctions).exposes(*spans)
    if exposed and layout not in family.positioned_routes:
        row = family.observations[layout.molecule]
        ends = (row.r2, row.r1) if family.reverse[layout.molecule] else (row.r1, row.r2)
        route = route_status(zip(layout.starts, strands(ends), strict=True), family.junctions, True)
        family.positioned_routes[layout] = route
        atlas.record_work('shape.proof_layouts_routed', 1)
    else:
        # Legacy structural budget charged strands, reverse_complement and
        # route_status once per distinct witness-span pair.
        if atlas.shape_logical_charge is not None:
            atlas.shape_logical_charge(3)
        if not exposed:
            atlas.record_work('shape.proof_pairs_confined_to_corridor', 1)
            return False
        atlas.record_work('shape.proof_pairs_reusing_positioned_route', 1)
    if family.positioned_routes[layout] != 'different_route':
        return True
    first, second = spans
    return max(first[0], second[0]) >= min(first[1], second[1])
