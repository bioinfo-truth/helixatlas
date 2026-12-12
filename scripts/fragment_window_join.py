"""Join two directed, seed-rooted windows with exact allocation in a certified scope."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from itertools import product
from time import perf_counter

from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import Molecule, Placement, agrees, discover
from scripts.factorized_local_deconvolution import Constraint, compact_terms
from scripts.fragment_allocation import Allocation, AllocationGroup, AnchoredPair
from scripts.fragment_boundary_solver import BoundaryFit, solve_boundary
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_occurrence import OccurrenceFit, infer_occurrences


@dataclass(frozen=True)
class JoinedFrame:
    translation: int
    allocation: Allocation
    fit: BoundaryFit


@dataclass(frozen=True)
class WindowJoin:
    status: str
    seeds: tuple[str, str]
    owners: dict[str, tuple[str, ...]]
    visibility: dict[str, tuple[str, ...]]
    local: tuple[OccurrenceFit, ...] = ()
    frames: tuple[JoinedFrame, ...] = ()
    closure_checks: int = 0
    closure_operations: int = 0
    join_operations: int = 0
    registration_seconds: float = 0.0
    recognition_seconds: float = 0.0
    join_seconds: float = 0.0
    bridge: None = None


class _Budget(Exception):
    pass


@dataclass
class _Work:
    budget: int
    operations: int = 0
    checks: int = 0

    def spend(self):
        if self.operations == self.budget:
            raise _Budget
        self.operations += 1

    def verifies(self, source, raw, delta, overlap):
        self.spend()
        self.checks += 1
        return agrees(source, raw, delta, overlap)


def _arms(row):
    return row.r1, reverse_complement(row.r2)


def _closed(seed, growth, config, work):
    """No missing layout could be the first new layout in a rooted proof.

    Allow all already proved placements as parents, including placements of
    different physical members of the same sequence group. Compatibility
    between their ancestry is relaxed, so a missed candidate fails closed.
    """
    pairs = {row.pair_id: _arms(row) for row in growth.observations if row.pair_id != seed.pair_id}
    postings = defaultdict(list)
    k = config.overlap
    for name, arms in pairs.items():
        for mate, raw in enumerate(arms):
            for i in range(len(raw) - k + 1):
                work.spend()
                postings[raw[i:i + k]].append((name, mate, i, raw))
    frames = [((0, seed.r1),)] + [tuple(zip(layout.starts, pairs[layout.molecule], strict=True))
                                    for layout in growth.proofs]
    support = defaultdict(set)
    compared = {}
    for parent in frames:
        for origin, source in parent:
            for i in range(len(source) - k + 1):
                work.spend()
                for name, mate, relative, raw in postings.get(source[i:i + k], ()):
                    work.spend()
                    start = origin + i - relative
                    if not config.minimum_start <= start <= config.maximum_start:
                        continue
                    key = parent, origin, source, raw, start
                    if key not in compared:
                        compared[key] = (work.verifies(source, raw, start - origin, k)
                                         and work.verifies(seed.r1, raw, start, 0))
                    if compared[key]:
                        support[name, mate, start].add(parent)

    starts = defaultdict(set)
    for name, mate, start in support:
        starts[name, mate].add(start)
    proved = {(layout.molecule, layout.starts) for layout in growth.proofs}
    for name, arms in pairs.items():
        for a, b in product(sorted(starts[name, 0]), sorted(starts[name, 1])):
            work.spend()
            insert = b + len(arms[1]) - a
            if ((name, (a, b)) in proved or a > b or not config.minimum_insert <= insert <= config.maximum_insert
                    or config.allowed_inserts and insert not in config.allowed_inserts
                    or not work.verifies(*arms, b - a, 0)):
                continue
            if all(any(all(work.verifies(raw, other, start - origin, 0) for origin, raw in parent)
                       for parent in sorted(support[name, mate, position]))
                   for mate, position, other, start in ((0, a, arms[1], b), (1, b, arms[0], a))):
                return False
    return True


def _compressible(growth, work):
    """Every placement is unconditional and repeated options add no new footprint."""
    fixed = {name for name, row in growth.molecules.items() if len(row.local) == 1}
    for layout, proofs in growth.proofs.items():
        work.spend()
        if not any(all(choice.molecule == layout.molecule or choice.molecule in fixed
                       for choice in proof.layout_choices) for proof in proofs):
            return False
    parent_atoms = tuple(frozenset(growth.molecules[name].local[0].observations) for name in sorted(fixed))
    for row in growth.molecules.values():
        if len(row.local) < 2:
            continue
        for placement in row.local:
            atoms = frozenset(placement.observations)
            for parent in parent_atoms:
                work.spend()
                if atoms <= parent:
                    break
            else:
                return False
    return True


def join_windows(windows, *, closure_budget=2_000_000, join_budget=100_000, boundary_budget=200_000):
    """Interpret concurrent window placements with one owner per physical ID."""
    if len(windows) != 2 or windows[0][0].pair_id == windows[1][0].pair_id:
        raise ValueError("two distinct seed IDs required")
    if min(closure_budget, join_budget, boundary_budget) < 1:
        raise ValueError("positive work limits required")
    started = perf_counter()
    windows = sorted(windows, key=lambda window: window[0].pair_id)
    seeds = tuple(window[0] for window in windows)
    seed_ids = tuple(row.pair_id for row in seeds)
    by_id = {row.pair_id: row for row in seeds}
    visible = defaultdict(set)
    if any(len(row.r1) != 40 or len(row.r2) != 40 for row in seeds):
        raise ValueError("both seed ends must have length 40")
    for index, (_, rows, _) in enumerate(windows):
        for row in rows:
            if not isinstance(row.pair_id, str) or not row.pair_id or len(row.r1) != 40 or len(row.r2) != 40:
                raise ValueError("physical ID and two 40 bp reads required")
            if by_id.setdefault(row.pair_id, row) != row:
                raise ValueError("one molecule ID has conflicting read content")
            if row.pair_id not in seed_ids:
                visible[row.pair_id].add(index)
    grouped = defaultdict(list)
    for name, mask in visible.items():
        row = by_id[name]
        grouped[(row.r1, row.r2, row.q1, row.q2, tuple(sorted(mask)))].append(name)
    groups = sorted(tuple(sorted(names)) for names in grouped.values())
    owners = {members[0]: members for members in groups}
    visibility = {name: tuple(seed_ids[i] for i in sorted(visible[name])) for name in owners}
    indexed = perf_counter()
    local = []
    closed, joined = _Work(closure_budget), _Work(join_budget)
    recognized = None

    def result(status, frames=()):
        now = perf_counter()
        front = recognized if recognized is not None else now
        return WindowJoin(status, seed_ids, owners, visibility, tuple(local), tuple(frames), closed.checks,
                          closed.operations, joined.operations, indexed - started, front - indexed, now - front)

    try:
        for index, (seed, _, config) in enumerate(windows):
            representatives = [by_id[name] for name in owners if index in visible[name]]
            local.append(infer_occurrences(seed, representatives, config, scenario_budget=1, boundary_budget=1))
        windows_domains = []
        for (seed, _, config), fit in zip(windows, local, strict=True):
            growth = fit.inference.growth
            if growth.status != "bounded_complete":
                return result(growth.status)
            if (any(row.symbolic for row in growth.molecules.values())
                    or not _closed(seed, growth, config, closed) or not _compressible(growth, closed)):
                return result("conditional_scope_unresolved")
            windows_domains.append({name: {p.starts for p in growth.molecules[head].local}
                                    for head, names in fit.owners.items() for name in names})
        recognized = perf_counter()
        left, right = windows_domains
        translations = None
        for name in sorted(left.keys() & right.keys()):
            if not left[name] or not right[name]:
                continue
            offsets = set()
            for a, b in product(sorted(left[name]), sorted(right[name])):
                joined.spend()
                if a[0] - b[0] == a[1] - b[1]:
                    offsets.add(a[0] - b[0])
            translations = offsets if translations is None else translations & offsets
        if translations is None:
            return result("frame_unresolved")

        frames = []
        for delta in sorted(translations):
            joined.spend()
            if not joined.verifies(seeds[0].r1, seeds[1].r1, delta, 0):
                continue
            placements = []
            fixed = {}
            for name, members in owners.items():
                a, b = left.get(name, set()), {(x + delta, y + delta) for x, y in right.get(name, ())}
                raw = _arms(by_id[name])
                allowed = a & b if a and b else a | b
                layouts = []
                for starts in sorted(allowed):
                    joined.spend()
                    if not all(joined.verifies(seed.r1, read, start - origin, 0)
                               for seed, origin in zip(seeds, (0, delta), strict=True)
                               for start, read in zip(starts, raw, strict=True)):
                        continue
                    spans = tuple((min(40, max(0, start)), min(40, max(0, start + 40))) for start in starts)
                    layouts.append(AnchoredPair(starts, starts[1] + 40 - starts[0], spans))
                if (a or b) and not layouts:
                    break
                placements.append(AllocationGroup(members, tuple(layouts), ()))
                if len(layouts) == 1:
                    starts = layouts[0].starts
                    atoms = dict(enumerate(raw[0], starts[0])) | dict(enumerate(raw[1], starts[1]))
                    fixed[name] = Molecule((Placement(starts, layouts[0].insert, tuple(sorted(atoms.items()))),), ())
            else:
                shape = discover(fixed)
                domains = dict(shape.sites)
                terms = {compact_terms(molecule, domains) for molecule in fixed.values()}
                phase, status = solve_boundary(shape, tuple(Constraint(term, ()) for term in sorted(terms)),
                                               budget=boundary_budget)
                if status == "resource_unresolved":
                    return result(status)
                if phase is not None:
                    frames.append(JoinedFrame(delta, Allocation("bounded_complete", seed_ids[0], tuple(placements)), phase))
        return result("bounded_complete", frames) if frames else result("frame_conflict")
    except _Budget:
        return result("resource_unresolved")
