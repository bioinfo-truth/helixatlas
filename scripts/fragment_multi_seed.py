"""Bounded multi-seed coordinate hypotheses from a common directed read pool."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import combinations, product
from time import perf_counter

from helixatlas_path.fragment_local import FragmentLocalConfig, _canonical
from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import Molecule, Placement, Shape, agrees
from scripts.factorized_local_deconvolution import Constraint, compact_terms
from scripts.fragment_allocation import Allocation, AllocationGroup, AnchoredPair
from scripts.fragment_boundary_solver import BoundaryFit, solve_boundary
from scripts.fragment_growth_engine import GrowthConfig, Layout
from scripts.fragment_occurrence import OccurrenceFit, infer_occurrences
from scripts.fragment_read_pool import PoolRead, _reachable, _words
from scripts.fragment_window_join import _Budget, _Work, _closed


DEFAULT_READ_LENGTH = 150


@dataclass(frozen=True, order=True)
class Pose:
    seed: str
    swapped: bool
    start: int


@dataclass(frozen=True)
class View:
    seed: str
    swapped: bool
    r1: str
    growth: OccurrenceFit
    status: str


@dataclass(frozen=True, order=True)
class Offset:
    left: tuple[str, bool]
    right: tuple[str, bool]
    offset: int
    witnesses: tuple[str, ...]
    supported: bool


@dataclass(frozen=True)
class MultiFrame:
    poses: tuple[Pose, ...]
    allocation: Allocation
    # Each entry names a physical group, a layout, and all windows proving it.
    sources: tuple[tuple[str, tuple[int, int], tuple[str, ...]], ...]
    status: str
    fit: BoundaryFit | None = None
    bridge: None = None


@dataclass(frozen=True)
class MultiSeedFit:
    status: str
    read_length: int
    owners: dict[str, tuple[str, ...]]
    reads: dict[str, PoolRead]
    views: tuple[View, ...]
    offsets: tuple[Offset, ...]
    frames: tuple[MultiFrame, ...]
    search_operations: int
    overlap_checks: int
    coordinate_operations: int
    index_seconds: float
    recognition_seconds: float
    solve_seconds: float
    joint_occurrences: bool = False
    seed_replays: tuple[tuple[str, str], ...] = ()


def _swap(seed):
    return replace(seed, r1=seed.r2, r2=seed.r1, q1=seed.q2, q2=seed.q1)


def _entries(view):
    growth = view.growth.inference.growth
    return {name: (head, growth.molecules[head].local)
            for head, names in view.growth.owners.items() for name in names}


def _offsets(left, right, work, minimum):
    a, b = map(_entries, (left, right))
    proposed = defaultdict(dict)
    stable = defaultdict(dict)
    for name in sorted(a.keys() & b.keys()):
        _, seen = a[name]
        _, other = b[name]
        for p, q in product(seen, other):
            work.spend()
            x = p.starts[0] - q.starts[0]
            if p.starts[1] - q.starts[1] == x:
                proposed[x][name] = p.observations
                if len(seen) == len(other) == 1:
                    stable[x][name] = frozenset(p.observations)
    rows = []
    for x, hints in sorted(proposed.items()):
        witnesses = set()
        if left.r1 != right.r1 and agrees(left.r1, right.r1, x, 0):
            for (name, a), (other, b) in combinations(stable[x].items(), 2):
                work.spend()
                overlap = {site for site, _ in a & b}
                common_sites = {site for site, _ in a} & {site for site, _ in b}
                if (overlap == common_sites and len(a | b) >= len(left.r1) + len(right.r1)
                        and any(all(start + i in overlap for i in range(minimum)) for start in overlap)):
                    witnesses.update((name, other))
        rows.append(Offset((left.seed, left.swapped), (right.seed, right.swapped), x,
                           tuple(sorted(witnesses or hints.keys())), bool(witnesses)))
    return tuple(rows)


def _positions(views, offsets, work):
    """Enumerate the exact relative-coordinate solutions of the certified edges."""
    ids = tuple((view.seed, view.swapped) for view in views)
    edges = defaultdict(set)
    for row in offsets:
        if row.supported and row.left in ids and row.right in ids:
            edges[row.left, row.right].add(row.offset)
            edges[row.right, row.left].add(-row.offset)
    stack = [{ids[0]: 0}]
    results = []
    while stack:
        known = stack.pop()
        work.spend()
        if len(known) == len(ids):
            results.append(tuple(Pose(*key, known[key]) for key in ids))
            continue
        for index in ids:
            if index in known:
                continue
            constraints = [{coordinate + shift for shift in edges[other, index]}
                           for other, coordinate in known.items() if (other, index) in edges]
            if constraints:
                for value in sorted(set.intersection(*constraints)):
                    work.spend()
                    stack.append(known | {index: value})
                break
    return tuple(sorted(results))


def _combine(views, poses, owners, work, boundary_budget):
    locations = defaultdict(lambda: defaultdict(list))
    evidence = tuple(zip(views, poses, strict=True))
    length = len(views[0].r1)
    for view, pose in evidence:
        for name, (head, possible) in _entries(view).items():
            for row in possible:
                work.spend()
                starts = tuple(a + pose.start for a in row.starts)
                atoms = tuple((site + pose.start, base) for site, base in row.observations)
                if all(not (other.start <= site < other.start + len(root.r1)) or root.r1[site - other.start] == base
                       for root, other in evidence for site, base in atoms):
                    locations[name][starts].append((view, pose, head, row.starts, Placement(starts, row.insert, atoms)))
            if possible:
                locations[name]

    if any(not options for options in locations.values()):
        return MultiFrame(poses, Allocation("local_universe_conflict", poses[0].seed), (), "local_universe_conflict")
    groups, sources, molecules = [], [], {}
    unresolved = False
    for name, members in owners.items():
        options = locations.get(name, {})
        layouts = []
        for starts, proofs in sorted(options.items()):
            first = proofs[0][-1]
            accepted = set()
            for view, pose, head, local_starts, _ in proofs:
                growth = view.growth.inference.growth
                for proof in growth.proofs[Layout(head, local_starts)]:
                    work.spend()
                    if all(parent.molecule == head or any(
                        tuple(locations.get(rep, {})) == (tuple(pos + pose.start for pos in parent.starts),)
                        for rep in view.growth.owners[parent.molecule]) for parent in proof.layout_choices):
                        accepted.add(view.seed)
                        break
            if not accepted:
                unresolved = True
            spans = tuple((min(length, max(0, x)), min(length, max(0, x + length))) for x in starts)
            layouts.append(AnchoredPair(starts, first.insert, spans))
            sources.append((name, starts, tuple(sorted(accepted))))
        groups.append(AllocationGroup(members, tuple(layouts), ()))
        molecules[name] = Molecule(tuple(source[0][-1] for _, source in sorted(options.items())), ())
    status = "conditional_scope_unresolved" if unresolved else "bounded_complete"
    allocation = Allocation(status, poses[0].seed, tuple(groups))
    if unresolved:
        return MultiFrame(poses, allocation, tuple(sources), status)

    possible = defaultdict(set)
    for molecule in molecules.values():
        for row in molecule.local:
            for site, base in row.observations:
                possible[site].add(base)
    shape = Shape(tuple((site, tuple(sorted(bases))) for site, bases in sorted(possible.items()) if len(bases) > 1), ())
    domains = dict(shape.sites)
    factors = {compact_terms(m, domains) for m in molecules.values()}
    fit, status = solve_boundary(shape, tuple(Constraint(term, ()) for term in sorted(factors)), budget=boundary_budget)
    return MultiFrame(poses, replace(allocation, status=status), tuple(sources), status, fit)


def infer_multi_seed(seeds, reads, config=GrowthConfig(), *, read_length=DEFAULT_READ_LENGTH, discovery_budget=3_000_000,
                     coordinate_budget=100_000, boundary_budget=200_000, joint_occurrences=False):
    """Search native and swapped seed orientations against a directed read pool."""
    if len(seeds) < (1 if joint_occurrences else 2) or len(seeds) != len({seed.pair_id for seed in seeds}):
        if joint_occurrences:
            raise ValueError("at least one seed with a distinct ID required")
        raise ValueError("at least two distinct seed IDs required")
    if type(read_length) is not int or read_length < 1:
        raise ValueError("positive integer read length required")
    if (any(type(limit) is not int or limit < 1 for limit in (discovery_budget, coordinate_budget, boundary_budget))
            or not 1 <= config.overlap <= read_length):
        raise ValueError("invalid search budget or overlap")
    started = perf_counter()
    seeds = tuple(sorted(seeds, key=lambda row: row.pair_id))
    seed_map = {row.pair_id: row for row in seeds}
    records, groups = {}, defaultdict(list)
    seed_replays = {}
    for read in reads:
        row = read.pair
        if not row.pair_id or not isinstance(row.pair_id, str) or not isinstance(read.library, str):
            raise ValueError("physical ID and library must be strings")
        if row.pair_id in seed_map:
            if seed_map[row.pair_id] != row:
                raise ValueError("conflicting seed replay")
            if joint_occurrences and seed_replays.setdefault(row.pair_id, read.library) != read.library:
                raise ValueError("conflicting seed replay library")
        elif row.pair_id not in records:
            records[row.pair_id] = read
            groups[row.r1, row.r2, row.q1, row.q2].append(row.pair_id)
        elif records[row.pair_id] != read:
            raise ValueError("conflicting physical read or library")
    members = tuple(sorted(tuple(sorted(group)) for group in groups.values()))
    owners = {group[0]: group for group in members}
    canonical = _canonical((*seeds, *(records[name].pair for name in owners)), FragmentLocalConfig(k=1))
    for row in canonical:
        if len(row.r1) != read_length or len(row.r2) != read_length:
            raise ValueError(f"{row.pair_id!r} must have two {read_length} bp reads")
    arms = {row.pair_id: (row.r1, reverse_complement(row.r2)) for row in canonical if row.pair_id in owners}
    words = {raw: _words(raw, config.overlap) for raw in sorted({arm for pair in arms.values() for arm in pair})}
    postings = defaultdict(list)
    for raw, tokens in words.items():
        for i, word in enumerate(tokens):
            postings[word].append((raw, i))
    indexed = perf_counter()
    search, coordinate = _Work(discovery_budget), _Work(coordinate_budget)
    views, offsets, frames = [], [], []
    recognized = None

    def result(status):
        now = perf_counter()
        timing = recognized or now
        return MultiSeedFit(status, read_length, owners, records, tuple(views), tuple(offsets), tuple(frames),
                            search.operations + sum(view.growth.inference.growth.operations for view in views),
                            search.checks + sum(view.growth.overlap_checks for view in views), coordinate.operations,
                            indexed - started, timing - indexed, now - timing, joint_occurrences,
                            tuple(sorted(seed_replays.items())))

    try:
        for seed in seeds:
            orientations = (seed,) if len(seeds) == 1 else (seed, _swap(seed))
            for swapped, anchor in enumerate(orientations):
                reachable = _reachable(anchor, config, postings, words, search)
                selected = [records[name].pair for name, pair in arms.items() if any(arm in reachable for arm in pair)]
                fit = infer_occurrences(anchor, selected, config, scenario_budget=1, boundary_budget=1,
                                        compress_allocations=joint_occurrences, recognition_only=joint_occurrences)
                growth = fit.inference.growth
                status = growth.status
                if status == "bounded_complete":
                    if not growth.proofs:
                        status = "no_local_evidence"
                    elif any(molecule.symbolic for molecule in growth.molecules.values()) or not _closed(anchor, growth, config, search):
                        status = "conditional_scope_unresolved"
                views.append(View(seed.pair_id, bool(swapped), anchor.r1, fit, status))
        recognized = perf_counter()
        if any(view.status == "resource_unresolved" for view in views):
            return result("resource_unresolved")
        if any(view.status == "conditional_scope_unresolved" for view in views):
            return result("conditional_scope_unresolved")
        active = tuple(view for view in views if view.status == "bounded_complete")
        for left, right in combinations(active, 2):
            if left.seed != right.seed:
                offsets.extend(_offsets(left, right, coordinate, config.overlap))
        domains = tuple(tuple(view for view in active if view.seed == seed.pair_id) for seed in seeds)
        incomplete = False
        for choice in product(*domains):
            coordinate.spend()
            positions = _positions(choice, offsets, coordinate)
            incomplete |= not bool(positions)
            for poses in positions:
                if all(agrees(a.r1, b.r1, y.start - x.start, 0)
                       for (a, x), (b, y) in combinations(zip(choice, poses, strict=True), 2)):
                    frames.append(_combine(choice, poses, owners, coordinate, boundary_budget))
        if any(frame.status == "resource_unresolved" for frame in frames):
            return result("resource_unresolved")
        if any(frame.status == "conditional_scope_unresolved" for frame in frames):
            return result("conditional_scope_unresolved")
        if not frames or incomplete:
            return result("frame_evidence_unresolved")
        return result("bounded_complete" if any(frame.fit is not None for frame in frames) else "local_universe_conflict")
    except _Budget:
        return result("resource_unresolved")
