"""Discover fragment windows and measured flow from one unpartitioned read pool."""

from __future__ import annotations

from collections import defaultdict, deque
from dataclasses import dataclass
from time import perf_counter

from helixatlas_path.fragment_local import FragmentLocalConfig, _canonical
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_calibrated_flow import Calibration, CalibratedFlow, Region, fit_calibrated_flow
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_window_join import WindowJoin, join_windows


@dataclass(frozen=True)
class PoolRead:
    pair: PairObservation
    library: str = ""


@dataclass(frozen=True)
class SamplingRule:
    marker_starts: tuple[tuple[int, int], ...]
    regions: tuple[Region, ...]
    marker_yield: int = 1
    measured_library: str | None = None


@dataclass(frozen=True)
class FrameSupport:
    translation: int
    # Source-window representatives that cover the opposite root R1 in full.
    witnesses: tuple[tuple[str, ...], tuple[str, ...]]
    reciprocal: bool


@dataclass(frozen=True)
class RoleDomain:
    members: tuple[str, ...]
    roles: tuple[str, ...]


@dataclass(frozen=True)
class PoolFit:
    status: str
    pool_molecules: int
    sequence_groups: int
    unrecruited: tuple[str, ...]
    joined: WindowJoin | None
    frame_support: tuple[FrameSupport, ...]
    calibration_status: str
    inferred_roles: tuple[RoleDomain, ...]
    genome_copy: CalibratedFlow
    discovery_operations: int
    evidence_operations: int
    index_seconds: float
    discovery_seconds: float
    join_seconds: float
    calibration_seconds: float
    genome_seconds: float


class _Limit(Exception):
    pass


@dataclass
class _Search:
    budget: int
    operations: int = 0

    def spend(self):
        if self.operations == self.budget:
            raise _Limit
        self.operations += 1


def _words(raw, width):
    return tuple(raw[i:i + width] for i in range(len(raw) - width + 1))


def _reachable(seed, config, postings, words, work):
    """A conservative positional relaxation. Full pairs are still verified later."""
    queue = deque(enumerate(_words(seed.r1, config.overlap)))
    seen = set(queue)
    offsets = set()
    available = set()
    while queue:
        position, word = queue.popleft()
        work.spend()
        for raw, relative in postings.get(word, ()):
            work.spend()
            start = position - relative
            if not config.minimum_start <= start <= config.maximum_start or (raw, start) in offsets:
                continue
            if not agrees(seed.r1, raw, start, 0):
                continue
            offsets.add((raw, start))
            available.add(raw)
            for i, token in enumerate(words[raw]):
                node = start + i, token
                if node not in seen:
                    seen.add(node)
                    queue.append(node)

    mate = reverse_complement(seed.r2)
    # Other-frame hits remain symbolic in the joined solver.
    for position, word in enumerate(_words(mate, config.overlap)):
        work.spend()
        for raw, relative in postings.get(word, ()):
            work.spend()
            if agrees(mate, raw, position - relative, config.overlap):
                available.add(raw)
    return available


def _root_context(view, opposite, work):
    hits, fixed = set(), defaultdict(set)
    for name, molecule in view.inference.growth.molecules.items():
        for placement in molecule.local:
            atoms = dict(placement.observations)
            for start, base in placement.observations:
                work.spend()
                if base == opposite[0] and all(atoms.get(start + i) == b for i, b in enumerate(opposite)):
                    hits.add(start)
                    if len(molecule.local) == 1:
                        fixed[start].add(name)
    return hits, fixed


def _reciprocal(seeds, joined, work):
    contexts = tuple(_root_context(source, other.r1, work)
                     for source, other in zip(joined.local, reversed(seeds), strict=True))
    rows = []
    for frame in joined.frames:
        delta = frame.translation
        expected = (delta, -delta)
        witnesses = tuple(tuple(sorted(fixed[pos])) for (_, fixed), pos in zip(contexts, expected, strict=True))
        reciprocal = seeds[0].r1 != seeds[1].r1 and all(
            hits == {pos} and names for (hits, _), pos, names in zip(contexts, expected, witnesses, strict=True))
        rows.append(FrameSupport(delta, witnesses, reciprocal))
    return tuple(rows)


def _derive(joined, records, rule):
    measured = {name for name, record in records.items()
                if rule.measured_library is None or record.library == rule.measured_library}
    marker, flow = set(rule.marker_starts), {region.starts for region in rule.regions}
    if marker & flow:
        raise ValueError("marker and flow capture layouts must be disjoint")
    # All supported layouts and all surviving translations constrain role.
    roles = defaultdict(set)
    for frame in joined.frames:
        for group in frame.allocation.groups:
            name = group.members[0]
            if not group.layouts:
                roles[name].add("placement_unresolved")
            for layout in group.layouts:
                role = "marker" if layout.starts in marker else "flow" if layout.starts in flow else "context"
                roles[name].add(role)
    groups = []
    assigned = defaultdict(list)
    for name, members in joined.owners.items():
        relevant = tuple(member for member in members if member in measured)
        if relevant:
            kinds = tuple(sorted(roles[name]))
            groups.append(RoleDomain(relevant, kinds))
            measured.difference_update(relevant)
            if len(kinds) == 1:
                assigned[kinds[0]].extend(relevant)
    if measured:
        groups.append(RoleDomain(tuple(sorted(measured)), ("placement_unresolved",)))
    if any(len(group.roles) != 1 or group.roles[0] == "placement_unresolved" for group in groups):
        return None, tuple(groups), "sampling_role_unresolved"
    if not assigned["marker"] or not assigned["flow"]:
        return None, tuple(groups), "calibration_not_evidenced"
    return (Calibration(rule.marker_starts, tuple(sorted(assigned["marker"])), tuple(sorted(assigned["flow"])),
                        rule.regions, rule.marker_yield), tuple(groups), "inferred_from_layouts")


def infer_read_pool(seeds, reads, config=GrowthConfig(), *, sampling_rule=None, discovery_budget=2_000_000,
                    join_limits=None, genome_budget=500_000):
    """Infer local candidates without a window list or capture-ID list."""
    if len(seeds) != 2 or seeds[0].pair_id == seeds[1].pair_id:
        raise ValueError("two distinct seeds required")
    if type(discovery_budget) is not int or discovery_budget < 1:
        raise ValueError("positive integer discovery budget required")
    if not 1 <= config.overlap <= 40 or config.minimum_start > config.maximum_start:
        raise ValueError("invalid discovery window or overlap")
    started = perf_counter()
    seeds = tuple(sorted(seeds, key=lambda row: row.pair_id))
    seed_rows = {seed.pair_id: seed for seed in seeds}
    records, grouped = {}, defaultdict(list)
    for record in reads:
        row = record.pair
        if not isinstance(row.pair_id, str) or not row.pair_id or not isinstance(record.library, str):
            raise ValueError("valid physical ID and library required")
        if row.pair_id in seed_rows:
            if row != seed_rows[row.pair_id]:
                raise ValueError("seed ID has conflicting read content")
            continue
        if row.pair_id in records:
            if record != records[row.pair_id]:
                raise ValueError("one molecule ID has conflicting content or library")
            continue
        records[row.pair_id] = record
        grouped[row.r1, row.r2, row.q1, row.q2].append(row.pair_id)

    members = tuple(sorted(tuple(sorted(names)) for names in grouped.values()))
    shapes = {names[0]: names for names in members}
    canonical = _canonical((*seeds, *(records[name].pair for name in shapes)), FragmentLocalConfig(k=1))
    if any(len(row.r1) != 40 or len(row.r2) != 40 for row in canonical):
        raise ValueError("two 40 bp ends required for every seed and observation")
    raw = {row.pair_id: (row.r1, reverse_complement(row.r2)) for row in canonical if row.pair_id in shapes}
    words = {arm: _words(arm, config.overlap) for arm in sorted({arm for pair in raw.values() for arm in pair})}
    postings = defaultdict(list)
    for arm, pathlets in words.items():
        for i, word in enumerate(pathlets):
            postings[word].append((arm, i))
    indexed = perf_counter()

    search = _Search(discovery_budget)
    discovered, evidence_operations = indexed, 0
    unrecruited, support, roles = (), (), ()
    joined = None
    evidence_seconds = calibration_seconds = genome_seconds = identity_seconds = 0.0
    calibration_status = "not_requested" if sampling_rule is None else "local_evidence_unresolved"
    fitted = CalibratedFlow("genome_copy_unresolved")

    def result(status):
        join_seconds = 0.0 if joined is None else joined.join_seconds
        index_seconds = indexed - started + identity_seconds + (0.0 if joined is None else joined.registration_seconds)
        recognition_seconds = discovered - indexed + evidence_seconds
        if joined is not None:
            recognition_seconds += joined.recognition_seconds
        return PoolFit(status, len(records), len(shapes), unrecruited, joined, support, calibration_status, roles,
                       fitted, search.operations - evidence_operations, evidence_operations, index_seconds,
                       recognition_seconds, join_seconds, calibration_seconds, genome_seconds)

    try:
        candidate = []
        for seed in seeds:
            arms = _reachable(seed, config, postings, words, search)
            candidate.append({name for name, pair in raw.items() if any(arm in arms for arm in pair)})
        discovered = perf_counter()
        unrecruited = tuple(sorted(name for head in shapes.keys() - set().union(*candidate) for name in shapes[head]))
        identity_seconds = perf_counter() - discovered
        windows = [(seed, (records[name].pair for head in sorted(visible) for name in shapes[head]), config)
                   for seed, visible in zip(seeds, candidate, strict=True)]
        joined = join_windows(windows, **(join_limits or {}))
        if joined.status != "bounded_complete":
            if joined.status == "resource_unresolved":
                fitted = CalibratedFlow("resource_unresolved")
            return result(joined.status)

        prior, start = search.operations, perf_counter()
        try:
            support = _reciprocal(seeds, joined, search)
        finally:
            evidence_operations = search.operations - prior
            evidence_seconds = perf_counter() - start
        if not all(row.reciprocal for row in support):
            return result("frame_evidence_unresolved")
    except _Limit:
        fitted = CalibratedFlow("resource_unresolved")
        if joined is None:
            discovered = perf_counter()
        return result("resource_unresolved")

    if sampling_rule is not None:
        start = perf_counter()
        calibration, roles, calibration_status = _derive(joined, records, sampling_rule)
        end = perf_counter()
        calibration_seconds = end - start
        fitted = fit_calibrated_flow(joined, calibration, budget=genome_budget)
        genome_seconds = perf_counter() - end
    return result("bounded_complete")
