"""Jointly fit physical placements, calibrated roles, and copy-source capacities."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations, product

from pilot import reverse_complement
from scripts.fragment_calibrated_flow import (
    MARKER, NEUTRAL, Calibration, CohortGroup, Explanation, Genome, Option, SupportedOption,
    _Exhausted, _Work, _assign, _supports, _validate,
)


@dataclass(frozen=True)
class RoleFrame:
    poses: tuple
    status: str
    states: tuple = ()
    groups: tuple[CohortGroup, ...] = ()
    alternatives: tuple[Explanation, ...] = ()
    unresolved_owners: tuple[str, ...] = ()
    marker_bounds: tuple[int, int] | None = None


@dataclass(frozen=True)
class RoleFit:
    status: str
    minimum_genomes: int | None = None
    frames: tuple[RoleFrame, ...] = ()
    operations: int = 0


def _options(frame, reads, rule, work):
    marker = set(rule.marker_starts)
    capture = {region.starts: region for region in rule.regions}
    groups, unread = [], set()
    for group in frame.allocation.groups:
        source = group.members[0]
        raw = reads[source].pair
        left, right = raw.r1, reverse_complement(raw.r2)
        roles = defaultdict(list)
        for name in group.members:
            measured = rule.measured_library is None or reads[name].library == rule.measured_library
            roles[measured].append(name)
        if not group.layouts:
            unread.update(group.members)
        for measured, members in sorted(roles.items()):
            options = []
            for layout in group.layouts:
                work.spend()
                a, b = layout.starts
                atoms = dict(enumerate(left, a)) | dict(enumerate(right, b))
                requirements = []
                for index, region in enumerate(rule.regions):
                    term = tuple((i, atoms[site]) for i, site in enumerate(region.sites) if site in atoms)
                    if term:
                        requirements.append((index, term))
                region = capture.get(layout.starts) if measured else None
                cell = MARKER if measured and layout.starts in marker else NEUTRAL
                if region is not None:
                    cell = region.name, "".join(atoms[site] for site in region.sites)
                options.append(Option(layout.starts, cell, tuple(requirements)))
            groups.append(CohortGroup(source, tuple(members), "measured" if measured else "context", tuple(options)))
    # Physical IDs outside every window still matter for an enrolled assay.
    retained = {name for group in groups for name in group.members}
    unread.update(reads.keys() - retained)
    return tuple(groups), tuple(sorted(unread))


def _fit(frame, reads, rule, work):
    groups, unread = _options(frame, reads, rule, work)
    mandatory, possible = Counter(), Counter()
    for group in groups:
        cells = {option.cell for option in group.options}
        if cells:
            possible.update({cell: len(group.members) for cell in cells})
        if len(cells) == 1:
            mandatory[next(iter(cells))] += len(group.members)
    marker_bounds = mandatory[MARKER], possible[MARKER]
    states = tuple(tuple(sorted(state for name, state in possible if name == region.name)) for region in rule.regions)
    labels = tuple((region.name, values) for region, values in zip(rule.regions, states, strict=True))
    calibrated_sites = {site for region in rule.regions for site in region.sites}
    if (any(rule.measured_library is None or reads[name].library == rule.measured_library for name in unread)
            or not marker_bounds[1] or any(not values for values in states) or set(frame.fit.sites) - calibrated_sites):
        return RoleFrame(frame.poses, "calibration_incomplete", labels, groups, unresolved_owners=unread,
                         marker_bounds=marker_bounds)

    catalogs = []
    for region, allowed in zip(rule.regions, states, strict=True):
        patterns = []
        for counts in product(range(region.maximum_copies + 1), repeat=len(allowed)):
            work.spend()
            if region.minimum_copies <= sum(counts) <= region.maximum_copies and all(
                    n * region.yield_per_copy <= possible[region.name, state] for state, n in zip(allowed, counts, strict=True)):
                patterns.append(counts)
        catalogs.append(patterns)
    profiles = []
    for profile in product(*catalogs):
        work.spend()
        profiles.append(profile)
    cells = tuple((region.name, state, region.yield_per_copy)
                  for region, values in zip(rule.regions, states, strict=True) for state in values)
    total = sum(len(group.members) for group in groups if group.options)
    alternatives = []
    lo = max(1, (marker_bounds[0] + rule.marker_yield - 1) // rule.marker_yield)
    hi = marker_bounds[1] // rule.marker_yield
    for units in range(lo, hi + 1):
        work.spend()
        target = units * rule.marker_yield
        if any(sum(possible[region.name, s] for s in values) < units * region.minimum_copies * region.yield_per_copy
               for region, values in zip(rule.regions, states, strict=True)):
            continue
        for size in range(1, min(units, len(profiles)) + 1):
            for signatures in combinations(profiles, size):
                for splits in combinations(range(1, units), size - 1):
                    work.spend()
                    edges = (0, *splits, units)
                    genomes = tuple(Genome(profile, b - a) for profile, a, b in zip(signatures, edges[:-1], edges[1:], strict=True))
                    capacities = [(MARKER, i, genome.weight * rule.marker_yield) for i, genome in enumerate(genomes)]
                    predicted = Counter({MARKER: target})
                    for i, genome in enumerate(genomes):
                        flat = (n for counts in genome.copies for n in counts)
                        for (name, state, rate), copies in zip(cells, flat, strict=True):
                            count = copies * genome.weight * rate
                            predicted[name, state] += count
                            capacities.append(((name, state), i, count))
                    predicted[NEUTRAL] = total - sum(predicted.values())
                    if any(not mandatory[cell] <= count <= possible[cell] for cell, count in predicted.items()):
                        continue
                    capacities.append((NEUTRAL, -1, predicted[NEUTRAL]))
                    observed = []
                    for group in groups:
                        allowed = []
                        for i, option in enumerate(group.options):
                            work.spend()
                            sources = tuple(j for j, genome in enumerate(genomes) if _supports(genome, option, states))
                            if sources:
                                allowed.append(SupportedOption(i, sources))
                        if group.options and not allowed:
                            break
                        observed.append(tuple(allowed))
                    else:
                        if _assign(groups, observed, capacities, work):
                            alternatives.append(Explanation(genomes, tuple(sorted(predicted.items())),
                                                            tuple(capacities), tuple(observed)))
    return RoleFrame(frame.poses, "bounded_complete" if alternatives else "calibrated_conflict", labels, groups,
                     tuple(alternatives), unread, marker_bounds)


def fit_joint_roles(inference, rule=None, *, budget=1_000_000):
    """Keep placement-linked roles through integer count and provenance checks."""
    if type(budget) is not int or budget < 1:
        raise ValueError("positive integer genome budget required")
    if inference.status == "resource_unresolved":
        return RoleFit("resource_unresolved")
    if inference.status != "bounded_complete" or rule is None or not rule.marker_starts or not rule.regions:
        return RoleFit("genome_copy_unresolved")
    _validate(Calibration(rule.marker_starts, (), (), rule.regions, rule.marker_yield), inference.read_length)
    work = _Work(budget)
    frames = []
    try:
        for frame in inference.frames:
            if frame.status == "bounded_complete":
                frames.append(_fit(frame, inference.reads, rule, work))
    except _Exhausted:
        return RoleFit("resource_unresolved", frames=tuple(frames), operations=work.operations)
    if any(frame.status == "calibration_incomplete" for frame in frames):
        return RoleFit("genome_copy_unresolved", frames=tuple(frames), operations=work.operations)
    sizes = [len(row.genomes) for frame in frames for row in frame.alternatives]
    if not sizes:
        return RoleFit("calibrated_conflict", frames=tuple(frames), operations=work.operations)
    return RoleFit("bounded_complete", min(sizes), tuple(frames), work.operations)
