"""Fit bounded, calibrated genome/copy hypotheses to joined paired-read evidence."""

from __future__ import annotations

from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from itertools import combinations, product

from pilot import reverse_complement
from scripts.fragment_joint_flow import Genome


Cell = tuple[str, str]
Starts = tuple[int, int]
NEUTRAL: Cell = ("", "")
MARKER: Cell = ("", "marker")


@dataclass(frozen=True)
class Region:
    name: str
    starts: Starts
    sites: tuple[int, ...]
    maximum_copies: int
    yield_per_copy: int = 1
    minimum_copies: int = 1


@dataclass(frozen=True)
class Calibration:
    marker_starts: tuple[Starts, ...]
    marker_ids: tuple[str, ...]
    flow_ids: tuple[str, ...]
    regions: tuple[Region, ...]
    marker_yield: int = 1


@dataclass(frozen=True)
class Option:
    starts: Starts
    cell: Cell
    # A paired molecule requires one compatible copy at each covered region
    # on the same genome. Each pair here is a region index and a partial state.
    requirements: tuple[tuple[int, tuple[tuple[int, str], ...]], ...]


@dataclass(frozen=True)
class CohortGroup:
    source: str
    members: tuple[str, ...]
    role: str
    options: tuple[Option, ...]


@dataclass(frozen=True)
class SupportedOption:
    option: int
    genomes: tuple[int, ...]


@dataclass(frozen=True)
class Explanation:
    genomes: tuple[Genome, ...]
    flows: tuple[tuple[Cell, int], ...]
    capacities: tuple[tuple[Cell, int, int], ...]
    placements: tuple[tuple[SupportedOption, ...], ...]


@dataclass(frozen=True)
class SingleExclusion:
    cell: Cell
    observed: int
    required_multiple: int
    owners: tuple[str, ...]


@dataclass(frozen=True)
class FrameFlow:
    status: str
    translation: int
    marker_molecules: int = 0
    marker_units: int = 0
    states: tuple[tuple[str, tuple[str, ...]], ...] = ()
    groups: tuple[CohortGroup, ...] = ()
    alternatives: tuple[Explanation, ...] = ()
    unresolved_owners: tuple[str, ...] = ()
    single_exclusions: tuple[SingleExclusion, ...] = ()
    single_rejections: tuple[tuple[str, int], ...] = ()
    single_link_owners: tuple[str, ...] = ()


@dataclass(frozen=True)
class CalibratedFlow:
    status: str
    minimum_genomes: int | None = None
    frames: tuple[FrameFlow, ...] = ()
    operations: int = 0


class _Exhausted(Exception):
    pass


@dataclass
class _Work:
    budget: int
    operations: int = 0

    def spend(self):
        if self.operations >= self.budget:
            raise _Exhausted
        self.operations += 1


def _validate(calibration, read_length=40):
    def valid_starts(starts):
        return len(starts) == 2 and all(type(s) is int for s in starts) and starts[0] <= starts[1]

    if type(calibration.marker_yield) is not int or calibration.marker_yield < 1:
        raise ValueError("positive integer marker yield required")
    if any(not isinstance(name, str) or not name for name in (*calibration.marker_ids, *calibration.flow_ids)):
        raise ValueError("nonempty physical IDs required for calibrated cohorts")
    if set(calibration.marker_ids) & set(calibration.flow_ids):
        raise ValueError("marker and flow cohorts must have disjoint physical IDs")
    if any(not valid_starts(starts) for starts in calibration.marker_starts):
        raise ValueError("invalid calibrated marker starts")
    names = set()
    layouts = set(calibration.marker_starts)
    sites = set()
    for region in calibration.regions:
        if (not isinstance(region.name, str) or not region.name or region.name in names
                or not valid_starts(region.starts) or region.starts in layouts or not region.sites
                or any(type(s) is not int for s in region.sites)
                or len(set(region.sites)) != len(region.sites) or sites.intersection(region.sites)):
            raise ValueError("regions need distinct names, layouts and observed sites")
        if (type(region.yield_per_copy) is not int or region.yield_per_copy < 1
                or type(region.minimum_copies) is not int or type(region.maximum_copies) is not int
                or not 0 <= region.minimum_copies <= region.maximum_copies or region.maximum_copies < 1):
            raise ValueError("invalid calibrated yield or copy capacity")
        if any(not any(start <= site < start + read_length for start in region.starts) for site in region.sites):
            raise ValueError("calibrated sites must lie in the observed arms")
        names.add(region.name)
        layouts.add(region.starts)
        sites.update(region.sites)


def _groups(frame, observations, calibration, work):
    marker_ids, flow_ids = set(calibration.marker_ids), set(calibration.flow_ids)
    marker_starts = set(calibration.marker_starts)
    capture = {region.starts: region for region in calibration.regions}
    groups, unresolved = [], set()
    registered = set()
    for owner in frame.allocation.groups:
        source = owner.members[0]
        cohorts = defaultdict(list)
        for name in owner.members:
            role = "marker" if name in marker_ids else "flow" if name in flow_ids else "linkage"
            cohorts[role].append(name)
            if role != "linkage":
                registered.add(name)
        row = observations[source]
        for role, members in sorted(cohorts.items()):
            options = []
            for layout in owner.layouts:
                work.spend()
                a, b = layout.starts
                if (role == "marker" and layout.starts not in marker_starts
                        or role == "flow" and layout.starts not in capture):
                    continue
                atoms = dict(enumerate(row.r1, a)) | dict(enumerate(reverse_complement(row.r2), b))
                requirements = []
                for index, region in enumerate(calibration.regions):
                    term = tuple((p, atoms[site]) for p, site in enumerate(region.sites) if site in atoms)
                    if term:
                        requirements.append((index, term))
                cell = MARKER if role == "marker" else NEUTRAL
                if role == "flow":
                    region = capture[layout.starts]
                    cell = (region.name, "".join(atoms[site] for site in region.sites))
                options.append(Option(layout.starts, cell, tuple(requirements)))
            if not options:
                unresolved.update(members)
            groups.append(CohortGroup(source, tuple(members), role, tuple(options)))
    unresolved.update((marker_ids | flow_ids) - registered)
    return tuple(groups), tuple(sorted(unresolved))


def _assign(groups, domains, demands, work, required=None):
    """Allocate group members against count cells specific to genome and state."""
    required_by_owner = defaultdict(dict)
    by_name = {group.members[0]: group for group in groups}
    for (name, starts), amount in (required or {}).items():
        if name not in by_name or type(amount) is not int or amount < 0:
            raise ValueError("count queries require a valid group and nonnegative integer counts")
        required_by_owner[name][starts] = amount
    root, sink = ("root",), ("sink",)
    residual = defaultdict(dict)

    def edge(a, b, capacity):
        residual[a][b] = capacity
        residual[b][a] = 0

    def add_group(node, amount, cells):
        edge(root, node, amount)
        for cell, genome in sorted(cells):
            edge(node, ("cell", cell, genome), amount)

    pending = 0
    for group, choices in zip(groups, domains, strict=True):
        work.spend()
        name = group.members[0]
        left = len(group.members) if group.options else 0
        pending += left
        exact = required_by_owner[name]
        allowed = {}
        for item in choices:
            option = group.options[item.option]
            allowed[option.starts] = {(option.cell, i) for i in (item.genomes if option.cell != NEUTRAL else (-1,))}
        if any(amount and starts not in allowed for starts, amount in exact.items()):
            return False
        cells = set()
        for starts, bins in allowed.items():
            if starts in exact:
                used = exact[starts]
                left -= used
                if used:
                    add_group(("fixed", name, starts), used, bins)
            else:
                cells.update(bins)
        if left < 0 or (left and not cells):
            return False
        if left:
            add_group(("group", name), left, cells)
    if sum(count for _, _, count in demands) != pending:
        return False
    for cell, genome, count in demands:
        edge(("cell", cell, genome), sink, count)

    while pending:
        parent = {root: None}
        queue = deque([root])
        while queue and sink not in parent:
            a = queue.popleft()
            for b, capacity in residual[a].items():
                work.spend()
                if capacity and b not in parent:
                    parent[b] = a
                    queue.append(b)
        if sink not in parent:
            return False
        b, path = sink, []
        while b != root:
            a = parent[b]
            path.append((a, b))
            b = a
        used = min(residual[a][b] for a, b in path)
        for a, b in path:
            residual[a][b] -= used
            residual[b][a] += used
        pending -= used
    return True


def _supports(genome, option, states):
    return all(any(copies and all(state[site] == base for site, base in term)
                   for state, copies in zip(states[index], genome.copies[index], strict=True))
               for index, term in option.requirements)


def _fit_frame(frame, observations, calibration, work):
    groups, unresolved = _groups(frame, observations, calibration, work)
    marker_count = len(set(calibration.marker_ids) - set(unresolved))
    calibrated_sites = {site for region in calibration.regions for site in region.sites}
    if (set(unresolved) & (set(calibration.marker_ids) | set(calibration.flow_ids))
            or set(frame.fit.sites) - calibrated_sites):
        return FrameFlow("calibration_incomplete", frame.translation, marker_count, groups=groups,
                         unresolved_owners=unresolved)
    units, leftover = divmod(marker_count, calibration.marker_yield)
    if leftover or not units:
        return FrameFlow("calibration_inconsistent", frame.translation, marker_count, groups=groups,
                         unresolved_owners=unresolved)

    possible, forced = Counter(), defaultdict(list)
    for group in groups:
        if group.role == "flow":
            cells = {option.cell for option in group.options}
            possible.update({cell: len(group.members) for cell in cells})
            if len(cells) == 1:
                forced[next(iter(cells))].append(group)
    regions = calibration.regions
    states = tuple(tuple(sorted(state for region_name, state in possible if region_name == region.name))
                   for region in regions)
    named_states = tuple((region.name, allowed) for region, allowed in zip(regions, states, strict=True))
    if any(not allowed for allowed in states):
        return FrameFlow("calibration_incomplete", frame.translation, marker_count, units, named_states, groups,
                         unresolved_owners=unresolved)
    yields = {region.name: region.yield_per_copy for region in regions}
    mandatory = {cell: sum(len(group.members) for group in owners) for cell, owners in forced.items()}
    exclusions = []
    for cell, owners in sorted(forced.items()):
        count = mandatory[cell]
        divisor = units * yields[cell[0]]
        if count == possible[cell] and count % divisor:
            exclusions.append(SingleExclusion(cell, count, divisor, tuple(group.members[0] for group in owners)))

    per_region = []
    for region, allowed in zip(regions, states, strict=True):
        profiles = []
        for copies in product(range(region.maximum_copies + 1), repeat=len(allowed)):
            work.spend()
            if (region.minimum_copies <= sum(copies) <= region.maximum_copies
                    and all(c * region.yield_per_copy <= possible[region.name, state]
                            for c, state in zip(copies, allowed, strict=True))):
                profiles.append(copies)
        per_region.append(profiles)
    profiles = []
    for profile in product(*per_region):
        work.spend()
        profiles.append(profile)

    cells = tuple((region.name, state) for region, allowed in zip(regions, states, strict=True) for state in allowed)
    neutral_total = sum(len(group.members) for group in groups if group.role == "linkage" and group.options)
    flow_total = len(set(calibration.flow_ids))
    alternatives, rejected = [], Counter()
    link_owners = set()
    for size in range(1, min(len(profiles), units) + 1):
        for chosen in combinations(profiles, size):
            for boundaries in combinations(range(1, units), size - 1):
                work.spend()
                edges = (0, *boundaries, units)
                genomes = tuple(Genome(profile, b - a) for profile, a, b in zip(chosen, edges[:-1], edges[1:], strict=True))
                capacities = tuple((cell, i, c * genome.weight * yields[cell[0]])
                                   for i, genome in enumerate(genomes) for cell, c in zip(
                                       cells, (copies for region in genome.copies for copies in region), strict=True))
                flows = Counter()
                for cell, _, amount in capacities:
                    flows[cell] += amount
                if sum(flows.values()) != flow_total or any(not mandatory.get(cell, 0) <= n <= possible[cell]
                                                           for cell, n in flows.items()):
                    if size == 1:
                        rejected["calibrated_counts"] += 1
                    continue
                capacities += tuple((MARKER, i, genome.weight * calibration.marker_yield)
                                    for i, genome in enumerate(genomes)) + ((NEUTRAL, -1, neutral_total),)
                allowed = []
                for group in groups:
                    supported = []
                    for index, option in enumerate(group.options):
                        work.spend()
                        witnesses = tuple(i for i, genome in enumerate(genomes) if _supports(genome, option, states))
                        if witnesses:
                            supported.append(SupportedOption(index, witnesses))
                    if not supported and group.options:
                        if size == 1:
                            rejected["paired_placement"] += 1
                            link_owners.add(group.members[0])
                        break
                    allowed.append(tuple(supported))
                else:
                    if _assign(groups, allowed, capacities, work):
                        alternatives.append(Explanation(genomes, tuple(sorted(flows.items())), capacities, tuple(allowed)))
                    elif size == 1:
                        rejected["joint_allocation"] += 1
    status = "bounded_complete" if alternatives else "calibrated_conflict"
    return FrameFlow(status, frame.translation, marker_count, units, named_states, groups, tuple(alternatives),
                     unresolved, tuple(exclusions), tuple(sorted(rejected.items())), tuple(sorted(link_owners)))


def fit_calibrated_flow(joined, calibration=None, *, budget=500_000):
    """Retain all bounded feasible profiles, plus the minimum genome count."""
    if type(budget) is not int or budget < 1:
        raise ValueError("positive integer genome work budget required")
    if calibration is None or joined.status != "bounded_complete":
        return CalibratedFlow("genome_copy_unresolved" if joined.status != "resource_unresolved" else joined.status)
    _validate(calibration)
    if not (calibration.marker_ids and calibration.flow_ids and calibration.regions and calibration.marker_starts):
        return CalibratedFlow("genome_copy_unresolved")

    observations = {}
    for view in joined.local:
        underlying = {row.pair_id: row for row in view.inference.growth.observations}
        observations.update((name, underlying[head]) for head, representatives in view.owners.items()
                            for name in representatives)
    work = _Work(budget)
    try:
        frames = tuple(_fit_frame(frame, observations, calibration, work) for frame in joined.frames)
    except _Exhausted:
        return CalibratedFlow("resource_unresolved", operations=work.operations)
    if any(frame.status.startswith("calibration_") for frame in frames):
        return CalibratedFlow("genome_copy_unresolved", frames=frames, operations=work.operations)
    sizes = [len(row.genomes) for frame in frames for row in frame.alternatives]
    if not sizes:
        return CalibratedFlow("calibrated_conflict", frames=frames, operations=work.operations)
    return CalibratedFlow("bounded_complete", min(sizes), frames, work.operations)


def check_flow_allocation(frame, explanation, required, *, budget=100_000):
    """Check exact counts of selected group layouts under a genome explanation."""
    if type(budget) is not int or budget < 1:
        raise ValueError("positive integer query budget required")
    try:
        fits = _assign(frame.groups, explanation.placements, explanation.capacities, _Work(budget), required)
    except _Exhausted:
        return "resource_unresolved"
    return "feasible" if fits else "infeasible"
