"""Retain physical mate edges while extending seed-relative overlap proposals."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import product
from time import perf_counter

from scripts.fragment_shared_atlas import agrees, paired_agrees, reuse
from scripts.fragment_occurrence import literal_anchor
from scripts.fragment_raster import BASE, Projection, strands
from scripts.fragment_seed_geometry import admissible_insert
from scripts.fragment_coordinate_filter import paired_cloud,credited_steps


VIEWS = {"contiguous": (25, 4), "spaced": (21, 2)}


def tokens(raw, view, stride):
    width, _ = VIEWS[view]
    if view == "contiguous":
        return iter(reuse('source_projection',(raw,view,stride),
                    lambda:tuple((i,raw[i:i+width]) for i in range(0,len(raw)-width+1,stride))))
    return iter(reuse('source_projection',(raw,view,stride),
                lambda:tuple((i,raw[i:i+9]+raw[i+12:i+width]) for i in range(0,len(raw)-width+1,stride))))


@dataclass(frozen=True, order=True)
class Walk:
    group: int
    reversed: bool
    mate: int
    start: int


@dataclass(frozen=True, order=True)
class OpenMate:
    anchored: Walk
    partner: tuple[int, int]


@dataclass(frozen=True, order=True)
class RelativeOverlap:
    source: OpenMate
    group: int
    reversed: bool
    mate: int
    shift: int
    positions: tuple[int, int]
    views: tuple[str, ...]


@dataclass(frozen=True)
class Witness:
    source: Walk
    view: str
    full_overlap: bool


class WalkIndex:
    def __init__(self, sources, views, *, keep_sources=False):
        self.keep_sources = keep_sources
        self.tables = {view: defaultdict(list) for view in views}
        equivalent = defaultdict(dict)
        for walk, raw in sources:
            key = (walk.start, raw, walk if keep_sources else None)
            aliases = equivalent[key]
            if len(aliases) < 2:
                aliases.setdefault(walk.group, walk)
        for (_, raw, _), aliases in equivalent.items():
            owners = tuple(aliases.values())
            for view, table in self.tables.items():
                for offset, signature in tokens(raw, view, 1):
                    table[signature].append((owners, raw, offset))

    def find(self, raw, group, minimum_start, maximum_start):
        """Return starts and their original positioned overlaps, indexed by view."""
        hits = defaultdict(dict)
        for view, table in self.tables.items():
            stride = VIEWS[view][1]
            checked = set()
            for offset, key in tokens(raw, view, stride):
                for owners, original, at in table.get(key, ()):
                    source = owners[0]
                    if source.group == group:
                        if len(owners) == 1:
                            continue
                        source = owners[1]
                    displacement = at - offset
                    start = source.start + displacement
                    if not minimum_start <= start <= maximum_start:
                        continue
                    result_key = (view, source if self.keep_sources else None)
                    prior = hits.get(start, {}).get(result_key)
                    if prior is not None and (self.keep_sources or prior.full_overlap):
                        continue
                    witness = start, source
                    if witness in checked:
                        continue
                    checked.add(witness)
                    if view == "contiguous" or literal_anchor(original, raw, displacement, 20) is not None:
                        exact = agrees(original, raw, displacement, 0)
                        if prior is None or exact:
                            hits[start][result_key] = Witness(source, view, exact)
        return hits


class PairedFrontier:
    """A lossless observation layer with explicit partial and complete proposals."""

    def __init__(self, seed, seed_start, rows, config):
        self.length = len(seed.r1)
        self.config = config
        if (self.length < VIEWS["contiguous"][0]
                or seed_start is None or not self.config.minimum_start <= 0 <= seed_start <= self.config.maximum_start
                or not admissible_insert(config, self.length + seed_start)):
            raise ValueError("the seed cannot define the paired coordinate frame")
        self.seed, self.seed_start = seed, seed_start
        self.rows = {seed.pair_id: seed}
        self.members = defaultdict(list)
        for row in rows:
            previous = self.rows.get(row.pair_id)
            if previous is not None:
                if previous != row:
                    raise ValueError(f"conflicting evidence for {row.pair_id!r}")
                continue
            self.rows[row.pair_id] = row
            self.members[row.r1, row.r2].append(row.pair_id)
        self.pairs = tuple(self.members)
        for pair in (*self.pairs, (seed.r1, seed.r2)):
            if any(len(raw) != self.length or set(raw) - BASE.keys() for raw in pair):
                raise ValueError("expected fixed-length ACGT mate paths")

    def oriented(self, group, swapped):
        pair = (self.seed.r1, self.seed.r2) if group == -1 else self.pairs[group]
        return strands(pair[::-1] if swapped else pair)

    def _candidate_band(self, mate, here):
        config = self.config
        inserts = tuple(n for n in config.allowed_inserts if n >= self.length and admissible_insert(config, n))
        if config.allowed_inserts and not inserts:
            return None
        if inserts:
            low, high = min(inserts) - self.length, max(inserts) - self.length
        else:
            low, high = max(0, config.minimum_insert - self.length), config.maximum_insert - self.length
        begin, end = (here - high, here - low) if mate == 1 else (here + low, here + high)
        clipped = max(begin, config.minimum_start), min(end, config.maximum_start)
        if inserts and not any(clipped[0] <= here + (n - self.length) * (1 if mate == 0 else -1) <= clipped[1]
                               for n in inserts):
            return None
        return clipped if clipped[0] <= clipped[1] else None

    def resolve(self, observations):
        placements, pending = {}, []
        for group, ends in observations.items():
            options = []
            for swapped in (False, True):
                choices = tuple(ends.get((swapped, mate), {}) for mate in (0, 1))
                if not any(choices):
                    continue
                oriented = self.oriented(group, swapped)
                partnered = (set(), set())
                cloud=paired_cloud(*choices,self.length,self.config)
                points=product(*choices) if cloud is None else credited_steps(cloud.steps())
                for left, right in points:
                    span = right - left
                    if span >= 0 and admissible_insert(self.config, self.length + span) and paired_agrees(*oriented, span, 0):
                        options.append(Projection((left, right), swapped))
                        partnered[0].add(left)
                        partnered[1].add(right)
                for mate, starts in enumerate(choices):
                    for start in starts.keys() - partnered[mate]:
                        band = self._candidate_band(mate, start)
                        if band is not None:
                            pending.append(OpenMate(Walk(group, swapped, mate, start), band))
            if options:
                placements[self.pairs[group]] = tuple(sorted(options))
        return placements, tuple(sorted(pending))

    def _target_walks(self, targets):
        for target in targets:
            group, role = divmod(target, 4)
            swapped, mate = bool(role // 2), role % 2
            yield group, swapped, mate, self.oriented(group, swapped)[mate]

    def _all_walks(self):
        for group in range(len(self.pairs)):
            for swapped in (False, True):
                for mate, raw in enumerate(self.oriented(group, swapped)):
                    yield group, swapped, mate, raw

    def _validate_postings(self, target_postings, views):
        if target_postings is not None and (target_postings.graph is not self or target_postings.views != tuple(views)):
            raise ValueError("target postings must cover this observation graph and its selected views")

    def extend(self, views, *, rounds=4, target_postings=None):
        if not views or len(set(views)) != len(views) or any(view not in VIEWS for view in views) or rounds < 1:
            raise ValueError("specify known distinct projection views and positive rounds")
        self._validate_postings(target_postings, views)
        result = FrontierRun(self, tuple(views))
        seeds = (
            (Walk(-1, False, 0, 0), self.seed.r1),
            (Walk(-1, False, 1, self.seed_start), self.oriented(-1, False)[1]),
        )
        sources = seeds
        used = {walk for walk, _ in sources}
        for _ in range(rounds):
            if not sources:
                break
            started = perf_counter()
            walk_index = WalkIndex(sources, views)
            config = self.config
            if target_postings is None:
                posting_hits = 0
                groups, walked = len(self.pairs), 4 * len(self.pairs)
                paths = self._all_walks()
            else:
                targets, posting_hits = target_postings.targets(sources)
                groups, walked = len({target // 4 for target in targets}), len(targets)
                paths = self._target_walks(targets)
            for group, swapped, mate, raw in paths:
                hits = walk_index.find(raw, group, config.minimum_start, config.maximum_start)
                if hits:
                    previous = result.observations[group][swapped, mate]
                    for start, witnesses in hits.items():
                        for witness in witnesses.values():
                            selected = previous[start].get(witness.view)
                            if selected is None or witness.full_overlap and not selected.full_overlap:
                                previous[start][witness.view] = witness
            result.placements, result.pending = self.resolve(result.observations)
            next_sources = result.unambiguous_walks() - used
            result.rounds.append({"anchor_walks": len(sources), "searched_sequence_groups": groups,
                                  "target_mate_checks": walked, "posting_hits": posting_hits,
                                  "groups_with_pair_candidates": len(result.placements),
                                  "open_mate_options": len(result.pending), "next_anchor_walks": len(next_sources),
                                  "seconds": perf_counter() - started})
            sources = tuple((walk, self.oriented(walk.group, walk.reversed)[walk.mate]) for walk in sorted(next_sources))
            used.update(next_sources)
        result.frontier_exhausted = not sources
        return result


class FrontierRun:
    def __init__(self, graph, views):
        self.graph, self.views = graph, views
        self.rows, self.members = graph.rows, graph.members
        self.observations = defaultdict(lambda: defaultdict(lambda: defaultdict(dict)))
        self.placements, self.pending = {}, ()
        self.rounds = []
        self.frontier_exhausted = False

    def unambiguous_walks(self):
        by_group = defaultdict(set)
        for item in self.pending:
            by_group[item.anchored.group].add(item.anchored)
        for group in self.observations:
            for option in self.placements.get(self.graph.pairs[group], ()):
                by_group[group].update(Walk(group, option.reversed, mate, start)
                                       for mate, start in enumerate(option.starts))
        output = set()
        for choices in by_group.values():
            if len({walk.reversed for walk in choices}) == 1:
                for mate in (0, 1):
                    ends = {walk for walk in choices if walk.mate == mate}
                    if len(ends) == 1:
                        walk, = ends
                        evidence = self.observations[walk.group][walk.reversed, mate][walk.start]
                        if any(witness.full_overlap for witness in evidence.values()):
                            output.add(walk)
        return output

    def relative_overlaps(self, *, target_postings=None):
        """Search with an open mate as sequence evidence, propagating only conditional bands."""
        graph = self.graph
        graph._validate_postings(target_postings, self.views)
        anchored_walks = self.unambiguous_walks()
        eligible = tuple(item for item in self.pending if item.anchored in anchored_walks)
        if not eligible:
            return
        pending_by_walk = defaultdict(list)
        for open_mate in eligible:
            anchored = open_mate.anchored
            pending_by_walk[Walk(anchored.group, anchored.reversed, 1 - anchored.mate, 0)].append(open_mate)
        sources = tuple((walk, graph.oriented(walk.group, walk.reversed)[walk.mate]) for walk in pending_by_walk)
        index = WalkIndex(sources, self.views, keep_sources=True)
        low, high = graph.config.minimum_start, graph.config.maximum_start
        paths = graph._all_walks() if target_postings is None else graph._target_walks(target_postings.targets(sources)[0])
        for group, swapped, mate, raw in paths:
            for shift, witnessed in index.find(raw, group, low - high, high - low).items():
                views_by_source = defaultdict(set)
                for witness in witnessed.values():
                    views_by_source[witness.source].add(witness.view)
                for source, used_views in views_by_source.items():
                    for open_mate in pending_by_walk[source]:
                        first, last = open_mate.partner
                        positions = max(first + shift, low), min(last + shift, high)
                        if positions[0] <= positions[1]:
                            yield RelativeOverlap(open_mate, group, swapped, mate, shift, positions,
                                                  tuple(sorted(used_views)))
