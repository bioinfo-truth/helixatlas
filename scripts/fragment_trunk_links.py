"""Carry oriented read ends and physical mate constraints across a local trunk."""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import product

from pilot import reverse_complement
from scripts.fragment_shared_atlas import agrees, paired_agrees, reuse
from scripts.fragment_coordinate_filter import paired_cloud,credited_steps
from scripts.fragment_multi_seed import _swap
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_raster import strands
from scripts.fragment_real_fastq import seed_offset
from scripts.fragment_seed_geometry import admissible_insert, matching_offsets
from scripts.fragment_strand_directions import K, REACH, compare
from scripts.fragment_strand_shape import corridor_observations, groups_for_scopes, local_words, recognize, window_groups


def words(raw, k):
    return iter(reuse('trunk_projection',(raw,k),lambda:tuple(raw[i:i+k] for i in range(len(raw)-k+1))))


def trunk_patches(seeds, rows):
    first, count = window_groups(seeds, rows, K)
    scopes = {name: {word for pair in patch for word in local_words(pair, K)} for name, patch in first.items()}
    second, _ = groups_for_scopes(scopes, rows, K)
    return first, second, count


def flank_context(raw, i):
    end = i + K
    return (raw[i - REACH:i] if i >= REACH else None,
            raw[end:end + REACH] if end + REACH <= len(raw) else None)


@dataclass(frozen=True)
class Junction:
    start: int
    core: str
    entry: str
    exit: str


def seed_junctions(pair, patch, offset):
    left, right = strands(pair)
    reference = left + right[len(left) - offset:]
    corridors, work = recognize(patch, local_words(pair, K), K)
    junctions = []
    for corridor in corridors:
        core = corridor.sequence
        pos = reference.find(core)
        while pos >= 0:
            if pos and pos + len(core) < len(reference):
                junctions.append(Junction(pos, core, reference[pos - 1], reference[pos + len(core)]))
            pos = reference.find(core, pos + 1)
    return junctions, corridors, work


def route_status(positioned, junctions, exposed):
    """Compare only sequenced flanks at a registered occurrence of the shared walk."""
    positioned = tuple(positioned)
    from scripts.fragment_shared_atlas import current_shape_atlas
    atlas = current_shape_atlas()
    if atlas is not None and junctions:
        from scripts.fragment_route_shape import different_route
        if different_route(atlas, positioned, junctions, K):
            return "different_route"
        return "trunk" if exposed else "shared_only"
    for j in junctions:
        end = j.start + len(j.core)
        left, right = set(), set()
        touched = False
        for start, raw in positioned:
            shift = start - j.start
            if agrees(j.core, raw, shift, K):
                touched = True
            if not agrees(j.core, raw, shift, 0):
                continue
            if start <= j.start - 1 and j.start < start + len(raw):
                left.add(raw[j.start - 1 - start])
            if start <= end - 1 and end < start + len(raw):
                right.add(raw[end - start])
        if touched and left and right and (left != {j.entry} or right != {j.exit}):
            return "different_route"
    return "trunk" if exposed else "shared_only"


@dataclass(frozen=True, order=True)
class Source:
    group: str
    start: int
    raw: str
    mate: int = 0
    swapped: bool = False


@dataclass(frozen=True, order=True)
class Hit:
    source: Source
    exposed: bool
    exact: bool


class DirectionIndex:
    def __init__(self, sources, junctions, config):
        self.postings = defaultdict(list)
        self.junctions = junctions
        self.config = config
        self.checks = 0
        for source in sorted(set(sources)):
            for at, word in enumerate(words(source.raw, K)):
                self.postings[word].append((source, at))
        self.lookup = lru_cache(maxsize=None)(self._lookup)

    def _lookup(self, raw):
        result = defaultdict(set)
        accepted = set()
        for i, word in enumerate(words(raw, K)):
            ctx = flank_context(raw, i)
            for source, at in self.postings.get(word, ()):
                pos = source.start + at - i
                if not self.config.minimum_start <= pos <= self.config.maximum_start:
                    continue
                # For repeated evidence within a shared corridor an exterior witness can still improve the hit.
                site = source.start + at
                exposed = all(site < j.start or site + K > j.start + len(j.core) for j in self.junctions)
                key = pos, source, exposed
                if key in accepted:
                    continue
                other = flank_context(source.raw, at)
                sides = [(a, b, side == 0) for side, (a, b) in enumerate(zip(ctx, other, strict=True)) if a and b]
                exact = agrees(source.raw, raw, pos - source.start, K)
                if not sides or (len(sides) == 1 and not exact):
                    continue
                self.checks += 1
                if self.checks > self.config.budget:
                    raise WorkLimit
                if all(compare(word, a, b, left) == "aligned" for a, b, left in sides):
                    accepted.add(key)
                    result[pos].add(Hit(source, exposed, exact))
        return result


class WorkLimit(Exception):
    pass


def register(pair, owner, indices):
    ends = {}
    for swapped in (False, True):
        for mate, raw in enumerate(strands(pair[::-1] if swapped else pair)):
            hits = defaultdict(set)
            for index in indices:
                for pos, matches in index.lookup(raw).items():
                    hits[pos].update(hit for hit in matches if hit.source.group != owner)
            ends[swapped, mate] = {pos: matches for pos, matches in hits.items() if matches}
    return ends


def trunk_sources(pair, owner, ends, junctions, root, config):
    orientations = {s for (s, _), positions in ends.items() if positions}
    if len(orientations) != 1:
        return
    swapped, = orientations
    arms = strands(pair[::-1] if swapped else pair)
    fixed = [(next(iter(ends[swapped, m])), arms[m]) for m in (0, 1) if len(ends[swapped, m]) == 1]
    if len(fixed) == 2:
        shift = fixed[1][0] - fixed[0][0]
        if shift < 0 or not admissible_insert(config, len(arms[0]) + shift) or not paired_agrees(*arms, shift, 0):
            return
        if route_status(fixed, junctions, True) == "different_route":
            return
    for mate, raw in enumerate(arms):
        choices = ends[swapped, mate]
        if len(choices) != 1:
            continue
        pos, = choices
        if not all(agrees(source.raw, raw, pos - source.start, 0) for source in root):
            continue
        exposed = any(hit.exact and hit.exposed for hit in choices[pos])
        if route_status([(pos, raw)], junctions, exposed) == "trunk":
            yield Source(owner, pos, raw, mate, swapped)


def compatible_support(left, right):
    """At least one common realization of the registered parent footprints."""
    return any(agrees(a.source.raw, b.source.raw, b.source.start - a.source.start, 0)
               for a, b in product(left, right))


def placement_options(pair, ends, config, junctions):
    complete, alternatives, open_ends = defaultdict(set), defaultdict(set), []
    for swapped in (False, True):
        arms = strands(pair[::-1] if swapped else pair)
        length = len(arms[0])
        left, right = (ends[swapped, mate] for mate in (0, 1))
        if not left and not right:
            continue
        shifts = [delta for delta in matching_offsets(*arms, K)
                  if delta >= 0 and admissible_insert(config, length + delta)]
        cloud=paired_cloud(sorted(left),sorted(right),length,config,
                           bounds=(config.minimum_start,config.maximum_start),namespace='trunk_pair_filter')
        inferred={(a,a+delta) for a in left for delta in shifts}
        inferred.update((b-delta,b) for b in right for delta in shifts)
        if cloud is None:
            inferred.update(product(left,right))
            points=sorted(inferred)
        else:
            points=credited_steps(cloud.steps_with_extra(inferred),namespace='trunk_pair_filter')
        for a, b in points:
            if not (config.minimum_start <= a <= b <= config.maximum_start
                    and admissible_insert(config, length + b - a) and agrees(*arms, b - a, 0)):
                continue
            first, second = left.get(a, set()), right.get(b, set())
            both = bool(first and second)
            if both and not compatible_support(first, second):
                alternatives["incompatible_parents"].add(((a, b), swapped))
                continue
            exposed = any(hit.exposed for hit in first | second)
            route = route_status(zip((a, b), arms, strict=True), junctions, exposed)
            if route != "trunk":
                alternatives[route].add(((a, b), swapped))
                continue
            complete["two_registered" if both else "observed_mate_overlap"].add(((a, b), swapped))
        for mate, positions in enumerate((left, right)):
            for pos, matches in sorted(positions.items()):
                low, high = max(0, config.minimum_insert-length), config.maximum_insert-length
                first, last = (pos - high, pos - low) if mate else (pos + low, pos + high)
                band = [max(config.minimum_start, first), min(config.maximum_start, last)]
                if band[0] > band[1]:
                    continue
                if config.allowed_inserts and not any(
                        band[0] <= pos + (n-length) * (-1 if mate else 1) <= band[1]
                        for n in config.allowed_inserts if n >= length and admissible_insert(config, n)):
                    continue
                open_ends.append({"reversed": swapped, "mate": mate, "start": pos, "partner_band": band,
                                  "sources": sorted({(h.source.group, h.source.mate, h.source.start, h.source.swapped) for h in matches})})
    return complete, alternatives, open_ends


def _discover(seed, first, patch, config, offset):
    pair = (seed.r1, seed.r2)
    junctions, corridors, work = seed_junctions(pair, patch, offset)
    root = [Source(seed.pair_id, pos, raw, mate) for mate, (pos, raw) in enumerate(zip((0, offset), strands(pair), strict=True))]
    initial = DirectionIndex(root, junctions, config)
    propagated = []
    for group, ids in sorted(first.items()):
        if group != pair:
            ends = register(group, ids[0], [initial])
            propagated.extend(trunk_sources(group, ids[0], ends, junctions, root, config))
    extension = DirectionIndex(propagated, junctions, config)
    contacts = []
    for corridor, observations in zip(corridors, corridor_observations(corridors, first, config, K), strict=True):
        contacts.append({"core": corridor.sequence, "observations": [
            {"ids": first[group], "readings": sorted({(t.left, t.right) for t in traces}, key=repr)}
            for group, traces in sorted(observations.items())]})
    windows, placements = [], {}
    contact_words = set(initial.postings) | set(extension.postings)
    contact_words.update(reverse_complement(word) for word in tuple(contact_words))
    for group, ids in sorted(patch.items()):
        # Neither orientation can register a read end without an indexed word.
        # These groups already contributed to corridor discovery above.
        if not any(word in contact_words for raw in group for word in words(raw, K)):
            continue
        owner = ids[0] if group != pair else None  # Sequence-identical seed replicates retain their physical IDs.
        ends = register(group, owner, [initial, extension])
        calls, alternate, pending = placement_options(group, ends, config, junctions)
        names = [name for name in ids if name != seed.pair_id]
        if names and (calls or pending or alternate):
            windows.append({"ids": names, "open_ends": pending,
                            "route_candidates": {key: sorted(v) for key, v in calls.items()},
                            "other_hypotheses": {key: sorted(v) for key, v in alternate.items()}})
            if calls:
                for name in names:
                    placements[name] = sorted(set().union(*calls.values()))
    work.update(first_groups=len(first), patch_groups=len(patch), propagated_ends=len(propagated),
                direct_direction_checks=initial.checks, extension_direction_checks=extension.checks)
    return {"seed": seed.pair_id, "seed_insert": offset + 150, "status": "bounded_complete",
            "work": work, "evidence": windows, "placements": placements, "contacts": contacts}


def local_seed_offset(seed, config):
    offset = seed_offset(seed, K)
    if offset is None and config.allowed_inserts:
        left, right = strands((seed.r1, seed.r2))
        compatible = {n - len(right) for n in config.allowed_inserts if admissible_insert(config, n)
                      and n >= len(right) and agrees(left, right, n-len(right), K)}
        if len(compatible) == 1:
            return compatible.pop()
    return offset


def discover(seed, first, patch, config):
    offset = local_seed_offset(seed, config)
    if offset is None or not admissible_insert(config, 150 + offset):
        raise ValueError("seed requires an admissible overlapping PE150 frame")
    try:
        return _discover(seed, first, patch, config, offset)
    except WorkLimit:
        return {"seed": seed.pair_id, "seed_insert": 150 + offset, "status": "resource_unresolved",
                "work": {"direction_check_limit_per_pass": config.budget}, "placements": {}, "evidence": []}


def direct_certificates(seed, config, records, observations, junctions):
    pair = seed.r1, seed.r2
    roots = strands(pair)
    offset = local_seed_offset(seed, config)
    positions = defaultdict(list)
    for mate, (raw, q, start) in enumerate(zip(roots, (seed.q1, seed.q2[::-1]), (0, offset), strict=True)):
        for i, word in enumerate(words(raw, K)):
            if not q or min(q[i:i + K]) >= "5":
                positions[word].append((start + i, mate))

    @lru_cache(maxsize=None)
    def locate(raw):
        spans = defaultdict(set)
        for i, word in enumerate(words(raw, K)):
            for site, mate in positions.get(word, ()):
                pos = site - i
                if config.minimum_start <= pos <= config.maximum_start:
                    spans[pos].add((mate, site))
        return spans

    receipts, visits = [], 0
    # Reuse all geometry work for identical ordered reads and observed end hypotheses.
    groups = defaultdict(list)
    for name, record in records.items():
        observed = frozenset((e["reversed"], e["mate"], e["start"]) for e in record["open_ends"])
        row = observations[name]
        groups[row.r1, row.r2, observed].append(name)
    for (first, second, observed), names in groups.items():
        for swapped in sorted({s for s, _, _ in observed}):
            arms = strands((second, first) if swapped else (first, second))
            hits = [locate(raw) for raw in arms]
            for a, b in product(*hits):
                if not ((swapped, 0, a) in observed or (swapped, 1, b) in observed):
                    continue
                if a > b or not admissible_insert(config, b-a+150) or not agrees(*arms, b-a, 0):
                    continue
                visits += 1
                if visits > config.budget:
                    return receipts, {"direct_layout_checks": visits-1, "direct_exhausted": True}
                route = route_status(zip((a, b), arms, strict=True), junctions, True)
                # A short repeated contact alone cannot determine passage across the junction.
                # For differing flanks, require disjoint registered sequence witnesses.
                anchors = select_direct_anchors(hits[0][a], hits[1][b], junctions, route)
                if anchors is None:
                    continue
                proof = {"depth": 1, "route": route, "anchors": [
                    {"parent": seed.pair_id, "parent_starts": (0, offset), "mate": m, "span": (s, s+K)}
                    for m, s in anchors], "required": []}
                receipts.append({"ids": sorted(names), "starts": (a, b), "reversed": swapped, "proofs": [proof]})
    return receipts, {"direct_layout_checks": visits, "direct_exhausted": False}


def select_direct_anchors(left, right, junctions, route):
    # Testing ordered extremes suffices: the widest separation escapes any single
    # shared interval if any pair can, and also maximizes distance between the reads.
    key = lambda hit: (hit[1], hit[0])
    choices = [(min(left, key=key), max(right, key=key)), (max(left, key=key), min(right, key=key))]
    for a, b in choices:
        lo, hi = sorted((a[1], b[1]))
        if any(j.start <= lo and hi + K <= j.start + len(j.core) for j in junctions):
            continue
        if route != "different_route" or hi - lo >= K:
            return a, b
    return None


def verify_registered(seed, config, proposal, observations):
    """Complete open mate bands using paired, seed-rooted observation witnesses."""
    proposal["conditional_placements"] = proposal.pop("placements")
    proposal["placements"] = {}
    if proposal["status"] != "bounded_complete":
        return proposal
    records = {name: row for row in proposal["evidence"] for name in row["ids"]}
    registered, reverse, rows = {}, {}, []
    deferred = []
    for name, record in records.items():
        ports = {(e["reversed"], e["mate"], e["start"]) for e in record["open_ends"]}
        orientations = {s for s, _, _ in ports}
        if len(orientations) != 1:
            deferred.append(name)
            continue
        swapped, = orientations
        registered[name] = {(mate, pos) for _, mate, pos in ports}
        reverse[name] = swapped
        rows.append(_swap(observations[name]) if swapped else observations[name])
    proposal["ambiguous_orientation_ids"] = sorted(deferred)
    core_sites = []
    root = strands((seed.r1, seed.r2))
    offset = proposal["seed_insert"] - 150
    sequence = root[0] + root[1][150-offset:]
    for contact in proposal["contacts"]:
        core = contact["core"]
        at = sequence.find(core)
        while at >= 0:
            if at and at + len(core) < len(sequence):
                core_sites.append(Junction(at, core, sequence[at-1], sequence[at+len(core)]))
            at = sequence.find(core, at+1)

    direct, direct_counts = direct_certificates(seed, config, records, observations, core_sites)
    proposal["paired_proofs"] = direct
    result = defaultdict(set)
    for receipt in direct:
        for name in receipt["ids"]:
            result[name].add((receipt["starts"], receipt["reversed"]))
    proposal["placements"] = {name: sorted(options) for name, options in sorted(result.items())}
    proposal["work"].update(direct_counts)

    family = None
    if config.factor_registered_proofs:
        from scripts.fragment_registered_family import RegisteredFamily
        family = RegisteredFamily(seed, config, proposal, observations, registered, reverse, core_sites)
    fit = infer_occurrences(seed, rows, config, seed_mate_offset=proposal["seed_insert"]-150,
                            seed_is_observation=True, compress_allocations=True, recognition_only=True, collapse_exact_runs=True,
                            registered_context=family)
    growth = fit.inference.growth
    if family is not None:
        proposal["registered_proof_language"] = family.audit
    proposal["work"]["paired_proof_operations"] = growth.operations
    proposal["status"] = "resource_unresolved" if direct_counts["direct_exhausted"] else growth.status
    proposal["resource_stage"] = fit.resource_stage or ("direct_layouts" if direct_counts["direct_exhausted"] else None)
    if growth.status != "bounded_complete":
        return proposal
    # Proofs form a rooted DAG. Dependencies must agree on the same placement
    # of every physical group, including when several proofs share a parent.
    certified = defaultdict(set)
    receipts = defaultdict(list)
    worklist = sorted(((proof.depth, layout, proof) for layout, choices in growth.proofs.items() for proof in choices),
                      key=lambda item: (item[0], item[1]))
    for _, layout, proof in worklist:
        head, starts = layout.molecule, layout.starts
        if head == seed.pair_id or not any((mate, pos) in registered[head] for mate, pos in enumerate(starts)):
            continue
        chosen = frozenset(proof.layout_choices)
        if any(not any(previous <= frozenset(needed) for previous in certified[parent])
               for parent, needed in proof.parents):
            continue
        spans = [anchor.overlap for anchor in proof.anchors]
        raw = observations[head]
        arms = strands((raw.r2, raw.r1) if reverse[head] else (raw.r1, raw.r2))
        exposed = not any(all(j.start <= a and b <= j.start + len(j.core) for a, b in spans) for j in core_sites)
        route = route_status(zip(starts, arms, strict=True), core_sites, exposed)
        if route == "shared_only":
            continue
        if route == "different_route" and (not exposed or max(a for a, b in spans) < min(b for a, b in spans)):
            continue
        certified[layout].add(chosen)
        receipts[layout].append({"depth": proof.depth, "route": route, "anchors": [
            {"parent": a.parent.molecule if a.parent else seed.pair_id,
             "parent_starts": a.parent.starts if a.parent else (0, offset), "mate": a.mate, "span": a.overlap}
            for a in proof.anchors], "required": [(p.molecule, p.starts) for p in proof.layout_choices]})

    for layout, proofs in sorted(receipts.items()):
        # Direct receipts above list alternative observed seed anchors, including
        # those compressed away by the recursive solver.
        proofs = [p for p in proofs if p["depth"] > 1 or any(
            (layout.starts, reverse[name]) not in result[name] for name in fit.owners[layout.molecule])]
        if not proofs:
            continue
        owners = fit.owners[layout.molecule]
        proposal["paired_proofs"].append({"ids": owners, "starts": layout.starts,
                                         "reversed": reverse[layout.molecule], "proofs": proofs})
        for name in owners:
            result[name].add((layout.starts, reverse[name]))
    proposal["placements"] = {name: sorted(options) for name, options in sorted(result.items())}
    return proposal
