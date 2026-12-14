"""Retain PE150 genome/copy explanations under calibrated count uncertainty."""

from __future__ import annotations

from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import isfinite

from scipy.stats import poisson

from scripts.fragment_calibrated_flow import (
    MARKER, NEUTRAL, Calibration, Cell, CohortGroup, Genome, SupportedOption,
    _Exhausted, _Work, _supports, _validate,
)
from scripts.fragment_joint_roles import _options
from scripts.fragment_multi_seed import Pose


@dataclass(frozen=True)
class SamplingDesign:
    exposure: float
    unit_bounds: tuple[int, int]
    marker_rate: tuple[float, float]
    region_rates: dict[str, tuple[float, float]]
    alpha: float = 0.05
    maximum_genomes: int = 2


@dataclass(frozen=True)
class SampledExplanation:
    genomes: tuple[Genome, ...]
    capacities: tuple[tuple[Cell, int, int, int], ...]
    margins: tuple[tuple[Cell, tuple[int, int]], ...]
    placements: tuple[tuple[SupportedOption, ...], ...]


@dataclass(frozen=True)
class SingleGenomeCheck:
    units: int
    copies: tuple[tuple[int, ...], ...] | None
    status: str
    cell: Cell | None = None
    observed: tuple[int, int] | None = None
    required: tuple[int, int] | None = None
    group: str | None = None
    network_witness: tuple = ()


@dataclass(frozen=True)
class SampledFrame:
    poses: tuple[Pose, ...]
    status: str
    states: tuple[tuple[str, tuple[str, ...]], ...] = ()
    groups: tuple[CohortGroup, ...] = ()
    alternatives: tuple[SampledExplanation, ...] = ()
    unresolved_owners: tuple[str, ...] = ()
    single_genome_checks: tuple[SingleGenomeCheck, ...] = ()


@dataclass(frozen=True)
class SampledFit:
    status: str
    minimum_genomes: int | None = None
    frames: tuple[SampledFrame, ...] = ()
    operations: int = 0


def _validate_design(design, rule):
    if (not isfinite(design.exposure) or design.exposure <= 0 or not 0 < design.alpha < 1
            or type(design.maximum_genomes) is not int or design.maximum_genomes < 1):
        raise ValueError("positive exposure, 0 < alpha < 1 and a positive genome bound required")
    if (len(design.unit_bounds) != 2 or any(type(n) is not int or n < 1 for n in design.unit_bounds)
            or design.unit_bounds[0] > design.unit_bounds[1]):
        raise ValueError("ordered positive integer abundance bounds required")
    if set(design.region_rates) - {r.name for r in rule.regions}:
        raise ValueError("sampling rate refers to an unknown region")
    for bounds in (design.marker_rate, *design.region_rates.values()):
        if len(bounds) != 2 or not all(isfinite(rate) and rate > 0 for rate in bounds) or bounds[0] > bounds[1]:
            raise ValueError("ordered, finite positive rate bounds required")


@lru_cache(maxsize=8192)
def prediction_interval(mean_low, mean_high, tail):
    """Enclose both Poisson tails over the supplied monotone mean range."""
    if mean_high == 0:
        return 0, 0
    if not isfinite(mean_high):
        raise ValueError("sampling mean exceeds the finite numerical range")
    return int(poisson.ppf(tail, mean_low)), int(poisson.isf(tail, mean_high))


def _allocate(groups, choices, capacities, margins, work, required=None, *, witness=None):
    """Test a circulation with both per-source and pooled count bounds."""
    queries = defaultdict(dict)
    names = {group.members[0] for group in groups}
    for (name, starts), amount in (required or {}).items():
        if name not in names or type(amount) is not int or amount < 0:
            raise ValueError("count queries require a known group and nonnegative integer amounts")
        queries[name][starts] = amount
    begin, end = ("assay_begin",), ("assay_end",)
    root, sink = ("balance_begin",), ("balance_end",)
    residual = defaultdict(dict)
    balance = Counter()

    def edge(left, right, amount):
        residual[left][right] = amount
        residual[right][left] = 0

    def bounded(left, right, low, high):
        edge(left, right, high - low)
        balance[left] -= low
        balance[right] += low

    def group_node(node, lanes, amount):
        bounded(begin, node, amount, amount)
        for cell, i in sorted(lanes):
            edge(node, ("cell", cell, i), amount)

    def augment(amount):
        while amount > 0:
            parents = {root: None}
            queue = deque([root])
            while queue and sink not in parents:
                left = queue.popleft()
                for right, cap in residual[left].items():
                    work.spend()
                    if cap and right not in parents:
                        parents[right] = left
                        queue.append(right)
            if sink not in parents:
                if witness is not None:
                    witness.extend(sorted(parents))
                return False
            path, node = [], sink
            while node != root:
                parent = parents[node]
                path.append((parent, node))
                node = parent
            pushed = min(amount, *(residual[left][right] for left, right in path))
            for left, right in path:
                residual[left][right] -= pushed
                residual[right][left] += pushed
            amount -= pushed
        return True

    lanes = {(cell, source): (lower, upper) for cell, source, lower, upper in capacities}
    total = 0
    for group, domain in zip(groups, choices, strict=True):
        work.spend()
        name = group.members[0]
        remaining = len(group.members) if group.options else 0
        total += remaining
        available = {}
        for item in domain:
            option = group.options[item.option]
            sources = item.genomes if option.cell != NEUTRAL else (-1,)
            eligible = {(option.cell, i) for i in sources if lanes.get((option.cell, i), (0, 0))[1]}
            if eligible:
                available.setdefault(option.starts, set()).update(eligible)
        fixed = queries[name]
        if any(amount and starts not in available for starts, amount in fixed.items()):
            return False
        floating = set()
        for starts, ports in available.items():
            if starts not in fixed:
                floating.update(ports)
            elif fixed[starts]:
                used = fixed[starts]
                remaining -= used
                group_node(("fixed", name, starts), ports, used)
        if remaining < 0 or (remaining and not floating):
            if witness is not None:
                witness.append(("group", name))
            return False
        if remaining:
            group_node(("group", name), floating, remaining)

    if not sum(low for _, (low, _) in margins) <= total <= sum(high for _, (_, high) in margins):
        if witness is not None:
            witness.append(("total", total))
        return False
    for (cell, source), (lower, upper) in lanes.items():
        bounded(("cell", cell, source), ("margin", cell), lower, upper)
    for cell, (lower, upper) in margins:
        bounded(("margin", cell), end, lower, upper)
    bounded(end, begin, total, total)
    demand = 0
    for node, count in balance.items():
        if count > 0:
            edge(root, node, count)
            demand += count
        elif count < 0:
            edge(node, sink, -count)
    return augment(demand)


def _states(groups, regions, work):
    observed = [[set() for _ in region.sites] for region in regions]
    for group in groups:
        for option in group.options:
            for index, term in option.requirements:
                for pos, base in term:
                    observed[index][pos].add(base)
    states = []
    for region in observed:
        alleles = []
        for parts in product(*(sorted(bases) for bases in region)):
            work.spend()
            alleles.append("".join(parts))
        states.append(tuple(alleles))
    return tuple(states)


def _frame(frame, reads, rule, design, work, prepare, audit_single):
    groups, unread = prepare(frame, reads, rule, work)
    states = _states(groups, rule.regions, work)
    labels = tuple((region.name, alleles) for region, alleles in zip(rule.regions, states, strict=True))
    mandatory, possible = Counter(), Counter()
    for group in groups:
        cells = {option.cell for option in group.options}
        possible.update({cell: len(group.members) for cell in cells})
        if len(cells) == 1:
            mandatory[next(iter(cells))] += len(group.members)
    sites = {site for region in rule.regions for site in region.sites}
    if (not possible[MARKER] or any(not options for options in states) or set(frame.fit.sites) - sites
            or any(rule.measured_library is None or reads[name].library == rule.measured_library for name in unread)):
        return SampledFrame(frame.poses, "calibration_incomplete", labels, groups, unresolved_owners=unread)

    catalog = []
    for region, options in zip(rule.regions, states, strict=True):
        rows = []
        for n in range(region.minimum_copies, region.maximum_copies + 1):
            for picks in combinations_with_replacement(range(len(options)), n):
                work.spend()
                copies = Counter(picks)
                rows.append(tuple(copies[i] for i in range(len(options))))
        catalog.append(rows)
    signatures = []
    for row in product(*catalog):
        work.spend()
        signatures.append(row)
    cells = [(region.name, allele) for region, alleles in zip(rule.regions, states, strict=True) for allele in alleles]
    rates = {region.name: tuple(design.exposure * region.yield_per_copy * value
                               for value in design.region_rates[region.name]) for region in rule.regions}
    rates[MARKER[0]] = tuple(design.exposure * rule.marker_yield * value for value in design.marker_rate)
    tail = design.alpha / (2 * (design.maximum_genomes + 1) * (len(cells) + 1))

    @lru_cache(maxsize=None)
    def capacity(cell, amount):
        a, b = rates[cell[0]]
        return prediction_interval(amount * a, amount * b, tail)

    total = sum(len(group.members) for group in groups if group.options)
    if set(possible) - {MARKER, NEUTRAL, *cells}:
        raise ValueError("measured placements use states outside the observed allele catalog")
    models, checks = [], []
    for units in range(design.unit_bounds[0], design.unit_bounds[1] + 1):
        work.spend()
        # Independent thinning of sources yields a Poisson marginal marker total.
        lo, hi = capacity(MARKER, units)
        if not lo <= possible[MARKER] or mandatory[MARKER] > hi:
            if audit_single:
                checks.append(SingleGenomeCheck(units, None, "count_interval", MARKER,
                                                (mandatory[MARKER], possible[MARKER]), (lo, hi)))
            continue
        for size in range(1, min(units, design.maximum_genomes, len(signatures)) + 1):
            for selected in combinations(signatures, size):
                for splits in combinations(range(1, units), size - 1):
                    work.spend()
                    edges = (0, *splits, units)
                    genomes = tuple(Genome(profile, b - a) for profile, a, b in zip(selected, edges[:-1], edges[1:], strict=True))
                    capacities = []
                    lower, upper = Counter(), Counter()
                    doses = Counter({MARKER: units})
                    for i, genome in enumerate(genomes):
                        flat = (x for region in genome.copies for x in region)
                        for cell, copies in ((MARKER, 1), *zip(cells, flat, strict=True)):
                            dosage = copies * genome.weight
                            if cell != MARKER:
                                doses[cell] += dosage
                            lo, hi = capacity(cell, dosage)
                            lower[cell] += lo
                            upper[cell] += hi
                            if hi:
                                capacities.append((cell, i, lo, hi))
                    margins = [(cell, capacity(cell, doses[cell])) for cell in (MARKER, *cells)]
                    mismatch = next(((cell, max(a, lower[cell]), min(b, upper[cell])) for cell, (a, b) in margins
                                     if max(a, lower[cell]) > possible[cell] or min(b, upper[cell]) < mandatory[cell]),
                                    None)
                    single = audit_single and size == 1
                    if mismatch is not None:
                        if single:
                            cell, low, high = mismatch
                            checks.append(SingleGenomeCheck(units, selected[0], "count_interval", cell,
                                                            (mandatory[cell], possible[cell]), (low, high)))
                        continue
                    capacities.append((NEUTRAL, -1, mandatory[NEUTRAL], possible[NEUTRAL]))
                    margins.append((NEUTRAL, (mandatory[NEUTRAL], possible[NEUTRAL])))
                    admitted = []
                    for group in groups:
                        options = []
                        for number, option in enumerate(group.options):
                            work.spend()
                            owners = tuple(i for i, genome in enumerate(genomes) if _supports(genome, option, states))
                            if owners:
                                options.append(SupportedOption(number, owners))
                        if group.options and not options:
                            if single:
                                checks.append(SingleGenomeCheck(units, selected[0], "fragment_incompatible",
                                                                group=group.members[0]))
                            break
                        admitted.append(tuple(options))
                    else:
                        witness = [] if single else None
                        allocated = _allocate(groups, admitted, capacities, margins, work, witness=witness)
                        if single:
                            checks.append(SingleGenomeCheck(units, selected[0],
                                                            "feasible" if allocated else "joint_capacity",
                                                            network_witness=tuple(witness)))
                        if allocated:
                            models.append(SampledExplanation(genomes, tuple(capacities), tuple(margins), tuple(admitted)))
    return SampledFrame(frame.poses, "bounded_complete" if models else "sampling_model_conflict", labels,
                        groups, tuple(models), unread, tuple(checks))


def fit_sampled_flow(local, rule=None, design=None, *, budget=1_000_000, prepare=_options, audit_single=False):
    """Preserve local results even where sampling calibration is insufficient."""
    if type(budget) is not int or budget < 1:
        raise ValueError("positive integer sampling budget required")
    if local.status == "resource_unresolved":
        return SampledFit("resource_unresolved")
    if rule is None or design is None or local.status != "bounded_complete" or not rule.marker_starts or not rule.regions:
        return SampledFit("genome_copy_unresolved")
    # Calibrated coordinates must refer to a single orientation of the first seed.
    if getattr(local, "joint_occurrences", False) and len({frame.poses[0].swapped for frame in local.frames
                                                           if frame.status == "bounded_complete"}) != 1:
        return SampledFit("calibration_frame_unresolved")
    if any(rule.measured_library is None or library == rule.measured_library
           for _, library in getattr(local, "seed_replays", ())):
        return SampledFit("calibration_seed_unresolved")
    _validate(Calibration(rule.marker_starts, (), (), rule.regions, rule.marker_yield), local.read_length)
    _validate_design(design, rule)
    if set(design.region_rates) != {r.name for r in rule.regions}:
        return SampledFit("genome_copy_unresolved")
    work = _Work(budget)
    frames = []
    try:
        for frame in local.frames:
            if frame.status == "bounded_complete":
                frames.append(_frame(frame, local.reads, rule, design, work, prepare, audit_single))
    except _Exhausted:
        return SampledFit("resource_unresolved", frames=tuple(frames), operations=work.operations)
    if any(frame.status == "calibration_incomplete" for frame in frames):
        return SampledFit("genome_copy_unresolved", frames=tuple(frames), operations=work.operations)
    sizes = [len(model.genomes) for frame in frames for model in frame.alternatives]
    if not sizes:
        return SampledFit("sampling_model_conflict", frames=tuple(frames), operations=work.operations)
    return SampledFit("bounded_complete", min(sizes), tuple(frames), work.operations)


def check_sampled_allocation(frame, model, required, *, budget=100_000):
    if type(budget) is not int or budget < 1:
        raise ValueError("positive integer sampling query budget required")
    try:
        possible = _allocate(frame.groups, model.placements, model.capacities, model.margins, _Work(budget), required)
    except _Exhausted:
        return "resource_unresolved"
    return "feasible" if possible else "infeasible"
