"""Recognize directed confluences and divergences before assigning a seed frame."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations, product

from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_raster import strands
from scripts.fragment_seed_geometry import admissible_insert


def words(raw, k):
    return (raw[i:i + k] for i in range(len(raw) - k + 1))


def local_words(pair, k):
    return {word for raw in strands(pair) for word in words(raw, k)}


def window_groups(seeds, rows, k):
    """Reads select patches by sequence identity, before any relative placement."""
    scopes = {name: local_words(pair, k) for name, pair in seeds.items()}
    return groups_for_scopes(scopes, rows, k)


def groups_for_scopes(scopes, rows, k):
    owners = defaultdict(set)
    for name, scope in scopes.items():
        for word in scope:
            owners[word].add(name)
            owners[reverse_complement(word)].add(name)
    groups = defaultdict(list)
    identities = {}
    for row in rows:
        pair = row.r1, row.r2
        if row.pair_id in identities:
            if identities[row.pair_id] != pair:
                raise ValueError(f"conflicting sequences for {row.pair_id}")
            continue
        identities[row.pair_id] = pair
        groups[pair].append(row.pair_id)
    patches = {seed: {} for seed in scopes}
    for pair, ids in groups.items():
        hits = set()
        for raw in pair:
            for word in words(raw, k):
                if word in owners:
                    hits.update(owners[word])
        for seed in hits:
            patches[seed][pair] = tuple(sorted(ids))
    return patches, len(groups)


@dataclass(frozen=True)
class Corridor:
    # The transient sequence encodes the observed consecutive state labels.
    sequence: str
    incoming: tuple[str, ...]
    outgoing: tuple[str, ...]


def recognize(patch, scope, k):
    before, after = defaultdict(set), defaultdict(set)
    for pair in patch:
        for raw in (*pair, *(reverse_complement(raw) for raw in pair)):
            for i, word in enumerate(words(raw, k)):
                if word in scope:
                    if i:
                        before[word].add(raw[i - 1])
                    if i + k < len(raw):
                        after[word].add(raw[i + k])
    corridors = []
    for first in sorted(node for node in scope if len(before[node]) > 1):
        node, path, seen = first, [first], {first}
        while len(after[node]) == 1:
            base, = after[node]
            nxt = node[1:] + base
            if nxt not in scope or len(before[nxt]) != 1 or nxt in seen:
                break
            seen.add(nxt)
            path.append(base)
            node = nxt
        if len(after[node]) > 1:
            corridors.append(Corridor("".join(path), tuple(sorted(before[first])), tuple(sorted(after[node]))))
    return corridors, {"states": len(scope), "incoming_junctions": sum(len(x) > 1 for x in before.values()),
                       "outgoing_junctions": sum(len(x) > 1 for x in after.values()),
                       "corridors": len(corridors), "group_base_visits": len(patch) * 4 * (150 - k + 1)}


@dataclass(frozen=True)
class Trace:
    starts: tuple
    swapped: bool
    left: str | None
    right: str | None
    evidence: str


def flank(raw, start, core):
    if not agrees(core, raw, start, 1):
        return None
    end = start + len(raw)
    return (raw[-1 - start] if start < 0 < end else None,
            raw[len(core) - start] if start <= len(core) < end else None)


def traces(arms, starts, core, config, swapped):
    sides = [{pos: ports for pos in offsets if (ports := flank(raw, pos, core)) is not None}
             for raw, offsets in zip(arms, starts, strict=True)]
    used = [set(), set()]
    found = set()
    for a, b in product(*sides):
        if (a > b or not admissible_insert(config, b - a + len(arms[1]))
                or not agrees(arms[0], arms[1], b - a, 0)):
            continue
        left, right = (x or y for x, y in zip(sides[0][a], sides[1][b], strict=True))
        ports = (sides[0][a], sides[1][b])
        if left and right:
            mode = "read_span" if any(all(p) for p in ports) else "mate_link"
        else:
            mode = "one_side" if left or right else "shared_only"
        found.add(Trace((a, b), swapped, left, right, mode))
        used[0].add(a)
        used[1].add(b)
    for mate in (0, 1):
        for pos in sides[mate].keys() - used[mate]:
            frame = (pos, None) if mate == 0 else (None, pos)
            ports = sides[mate][pos]
            mode = "read_span" if all(ports) else "one_side" if any(ports) else "shared_only"
            found.add(Trace(frame, swapped, *ports, mode))
    return found


def minimum_covers(corridor, evidence, budget=40_000):
    """All minimum route sets conditional on one occurrence per tracing fragment."""
    routes = list(product(corridor.incoming, corridor.outgoing))
    requirements = {frozenset(i for i, route in enumerate(routes) if route[side] == base)
                    for side, ports in enumerate((corridor.incoming, corridor.outgoing)) for base in ports}
    for alternatives in evidence:
        if alternatives:
            allowed = frozenset(i for i, route in enumerate(routes)
                                if any(all(x is None or x == y for x, y in zip(ports, route, strict=True))
                                       for ports in alternatives))
            requirements.add(allowed)
    checks = 0
    for size in range(max(len(corridor.incoming), len(corridor.outgoing)), len(routes) + 1):
        solutions = []
        for option in combinations(range(len(routes)), size):
            if checks >= budget:
                return {"status": "resource_unresolved", "checks": checks}
            checks += 1
            if all(not requirement.isdisjoint(option) for requirement in requirements):
                solutions.append([routes[i] for i in option])
        if solutions:
            return {"status": "bounded_complete", "checks": checks, "covers": solutions}
    return {"status": "conflict", "checks": checks}


def corridor_observations(corridors, patch, config, k):
    locations = defaultdict(list)
    for number, corridor in enumerate(corridors):
        for at, word in enumerate(words(corridor.sequence, k)):
            locations[word].append((number, at))
    table = [defaultdict(set) for _ in corridors]
    for pair in patch:
        for swapped in (False, True):
            arms = strands(pair[::-1] if swapped else pair)
            offsets = defaultdict(lambda: (set(), set()))
            for mate, raw in enumerate(arms):
                for i, word in enumerate(words(raw, k)):
                    for number, at in locations.get(word, ()):
                        offsets[number][mate].add(at - i)
            for number, starts in offsets.items():
                table[number][pair].update(traces(arms, starts, corridors[number].sequence, config, swapped))
    return table


def discover(seed, patch, config, seed_offset, *, k=38):
    if not 1 <= k < 150 or any(len(raw) != 150 for pair in patch for raw in pair):
        raise ValueError("expected PE150 observations and a valid word length")
    seed_pair = (seed.r1, seed.r2)
    scope = local_words(seed_pair, k)
    corridors, work = recognize(patch, scope, k)
    table = corridor_observations(corridors, patch, config, k)
    reports, options = [], defaultdict(set)
    for corridor, groups in zip(corridors, table, strict=True):
        patterns = {pair: {(t.left, t.right) for t in values} for pair, values in groups.items()}
        cover = minimum_covers(corridor, set(frozenset(p) for p in patterns.values()))
        root = groups.get(seed_pair, set())
        origins = defaultdict(set)
        for t in root:
            if t.swapped or t.left is None or t.right is None:
                continue
            first, second = t.starts
            if first is not None and second is not None and second - first != seed_offset:
                continue
            origins[t.left, t.right].add(first if first is not None else second - seed_offset)
        records = []
        for pair, values in sorted(groups.items()):
            records.append({"ids": patch[pair], "traces": [
                [t.left, t.right, *t.starts, t.swapped, t.evidence] for t in sorted(values, key=repr)]})
            for t in values:
                if None in t.starts:
                    continue
                for origin in origins.get((t.left, t.right), ()):
                    starts = tuple(pos - origin for pos in t.starts)
                    if all(config.minimum_start <= pos <= config.maximum_start for pos in starts):
                        for name in patch[pair]:
                            if name != seed.pair_id:
                                options[name].add((starts, t.swapped))
        reports.append({"core": corridor.sequence, "incoming": corridor.incoming, "outgoing": corridor.outgoing,
                        "route_family": cover, "observations": records})
    work.update(physical_in_patch=sum(map(len, patch.values())), sequence_groups=len(patch),
                grouped_trace_checks=sum(len(g) for g in table),
                route_checks=sum(r["route_family"]["checks"] for r in reports))
    return {"seed": seed.pair_id, "seed_insert": seed_offset + 150, "work": work, "junctions": reports,
            "patch_ids": sorted(name for names in patch.values() for name in names),
            "placements": {name: sorted(choices) for name, choices in sorted(options.items())}}
