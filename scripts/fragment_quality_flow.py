"""Mask low-confidence bases while retaining physical paired-placement alternatives."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, replace

from pilot import reverse_complement
from scripts.fragment_calibrated_flow import MARKER, NEUTRAL, CohortGroup, Option, _Exhausted, _Work
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_joint_roles import _options
from scripts.fragment_multi_seed import DEFAULT_READ_LENGTH, MultiSeedFit, Pose, infer_multi_seed
from scripts.fragment_read_pool import PoolRead
from scripts.fragment_sampled_flow import SampledFit, fit_sampled_flow


@dataclass(frozen=True)
class QualityGroup:
    members: tuple[str, ...]
    masked: tuple[tuple[int, ...], tuple[int, ...]]
    witnesses: tuple[tuple[tuple[int, int], tuple[str, ...]], ...]
    status: str


@dataclass(frozen=True)
class QualityFrame:
    poses: tuple[Pose, ...]
    groups: tuple[QualityGroup, ...]


@dataclass(frozen=True, order=True)
class Neighborhood:
    poses: tuple[Pose, ...]
    site: int
    allele: str
    # Base, number of independent molecules, distinct certified paired starts.
    support: tuple[tuple[str, int, int], ...]


@dataclass(frozen=True)
class SubstitutionCheck:
    pair_id: str
    mate: int
    offset: int
    neighborhoods: tuple[Neighborhood, ...]
    alternative: SampledFit


@dataclass(frozen=True)
class QualityFit:
    status: str
    local: MultiSeedFit | None
    records: dict[str, PoolRead]
    deferred: tuple[str, ...]
    uncertain_seeds: tuple[str, ...]
    frames: tuple[QualityFrame, ...]
    genome_copy: SampledFit
    verification_operations: int = 0
    literal_minimum: int | None = None
    substitution_checks: tuple[SubstitutionCheck, ...] = ()


def _mask(raw, minimum):
    if len(raw.r1) != DEFAULT_READ_LENGTH or len(raw.r2) != DEFAULT_READ_LENGTH:
        raise ValueError(f"{raw.pair_id!r} must have two {DEFAULT_READ_LENGTH} bp reads")
    ends = []
    for read, quality in ((raw.r1, raw.q1), (raw.r2, raw.q2)):
        if set(read) - set("ACGT"):
            raise ValueError("only ACGT substitution inputs supported")
        if not quality:
            ends.append("?" * len(read))
            continue
        if len(quality) != len(read) or any(not 33 <= ord(char) <= 126 for char in quality):
            raise ValueError("base qualities must be empty or valid Phred+33 strings matching the read length")
        ends.append("".join(base if ord(q) - 33 >= minimum else "?" for base, q in zip(read, quality, strict=True)))
    return tuple(ends)


def _compatible(ends, template):
    return all(all(base == "?" or base == expected for base, expected in zip(raw, truth, strict=True))
               for raw, truth in zip(ends, template, strict=True))


def _catalog(frame, trusted, records, deferred_groups, anchor, work):
    """Full paired layouts only, each already witnessed by an unmasked observation."""
    tracks = {group.members[0]: tuple(layout.starts for layout in group.layouts)
              for group in frame.allocation.groups if group.layouts and group.members[0] in trusted}
    templates = {head: (records[head].pair.r1, records[head].pair.r2) for head in tracks}
    # Build only the positioned keys that deferred groups request.
    requests = {}
    for ends, _ in deferred_groups:
        keys = []
        for read in ends:
            for start in range(len(read) - anchor + 1):
                work.spend()
                word = read[start:start + anchor]
                if "?" not in word:
                    keys.append((start, word))
                    break
        requests[ends] = tuple(keys)
    positions = (set(), set())
    for keys in requests.values():
        if len(keys) == 2:
            for mate, (start, _) in enumerate(keys):
                positions[mate].add(start)
    index = defaultdict(set)
    width = anchor
    for head, ends in templates.items():
        for mate, raw in enumerate(ends):
            for start in sorted(positions[mate]):
                work.spend()
                index[mate, start, raw[start:start + width]].add(head)
    compatible = {}
    for ends, keys in requests.items():
        if len(keys) != 2:
            compatible[ends] = ()
            continue
        first, second = (index[mate, *key] for mate, key in enumerate(keys))
        rows = []
        for head in sorted(first & second):
            work.spend()
            if _compatible(ends, templates[head]):
                rows.extend((starts, head) for starts in tracks[head])
        compatible[ends] = tuple(sorted(rows))
    return compatible


def _option(pair, starts, library, rule):
    a, b = starts
    atoms = dict(enumerate(pair.r1, a)) | dict(enumerate(reverse_complement(pair.r2), b))
    requirements = tuple((index, term) for index, region in enumerate(rule.regions)
                         if (term := tuple((i, atoms[site]) for i, site in enumerate(region.sites) if site in atoms)))
    cell = NEUTRAL
    if rule.measured_library is None or rule.measured_library == library:
        if starts in rule.marker_starts:
            cell = MARKER
        for region in rule.regions:
            if starts == region.starts:
                cell = region.name, "".join(atoms[site] for site in region.sites)
                break
    return Option(starts, cell, requirements)


def _singleton_differences(frames, records, work):
    candidates = defaultdict(set)
    for frame in frames:
        if frame.status != "bounded_complete":
            continue
        by_position = defaultdict(list)
        counts = Counter()
        origins = defaultdict(set)
        for group in frame.allocation.groups:
            raw = records[group.members[0]].pair
            footprints = []
            for layout in group.layouts:
                work.spend()
                fixed = len(group.layouts) == 1
                by_position[layout.starts].append((raw, len(group.members), fixed))
                atoms = set(enumerate(raw.r1, layout.starts[0])) | set(enumerate(reverse_complement(raw.r2), layout.starts[1]))
                footprints.append(atoms)
                if fixed:
                    for atom in atoms:
                        origins[atom].add(layout.starts)
            if footprints:
                counts.update({atom: len(group.members) for atom in set.intersection(*footprints)})
        for starts, templates in by_position.items():
            for raw, size, fixed in templates:
                if size != 1 or not fixed:
                    continue
                for witness, _, _ in templates:
                    if witness.pair_id == raw.pair_id:
                        continue
                    work.spend()
                    mismatches = []
                    for mate, (a, b) in enumerate(((raw.r1, witness.r1), (raw.r2, witness.r2))):
                        mismatches.extend((mate, pos, base) for pos, (base, seen) in enumerate(zip(a, b, strict=True)) if base != seen)
                    if len(mismatches) == 1:
                        mate, pos, base = mismatches[0]
                        atom = ((starts[0] + pos, base) if mate == 0 else
                                (starts[1] + DEFAULT_READ_LENGTH - 1 - pos, reverse_complement(base)))
                        if counts[atom] == 1:
                            site, allele = atom
                            support = tuple((letter, counts[site, letter], len(origins[site, letter]))
                                            for letter in "ACGT" if counts[site, letter])
                            candidates[raw.pair_id, mate, pos].add(Neighborhood(frame.poses, site, allele, support))
    return tuple((key, tuple(sorted(values))) for key, values in sorted(candidates.items()))


def infer_quality_flow(seeds, reads, config=GrowthConfig(), *, rule=None, design=None, minimum_phred=20,
                       anchor_bases=24, verification_budget=1_000_000, genome_budget=1_000_000, limits=None,
                       check_single_mismatch=True, counterfactual_budget=8, audit_single=False):
    """Build the rooted catalogue independently of every masked observation."""
    joint = (limits or {}).get("joint_occurrences", False)
    if len(seeds) < (1 if joint else 2) or len(seeds) != len({seed.pair_id for seed in seeds}):
        if joint:
            raise ValueError("at least one seed with a distinct ID required")
        raise ValueError("at least two distinct seed IDs required")
    if (any(type(value) is not int for value in (minimum_phred, anchor_bases, verification_budget, counterfactual_budget))
            or not 1 <= minimum_phred <= 93 or not 1 <= anchor_bases <= DEFAULT_READ_LENGTH
            or min(verification_budget, counterfactual_budget) < 1 or type(check_single_mismatch) is not bool):
        raise ValueError("invalid quality threshold, anchor length or verification budget")
    seed_map = {seed.pair_id: seed for seed in seeds}
    uncertain = tuple(sorted(seed.pair_id for seed in seeds if any("?" in arm for arm in _mask(seed, minimum_phred))))
    records, trusted, pending = {}, {}, defaultdict(list)
    seed_replays = {}
    for row in reads:
        name = row.pair.pair_id
        if not isinstance(name, str) or not name or not isinstance(row.library, str):
            raise ValueError("valid physical ID and library required")
        if name in seed_map:
            if row.pair != seed_map[name]:
                raise ValueError("conflicting seed replay")
            if joint and seed_replays.setdefault(name, row) != row:
                raise ValueError("conflicting seed replay library")
            continue
        if name in records:
            if records[name] != row:
                raise ValueError("conflicting physical read or library")
            continue
        records[name] = row
        arms = _mask(row.pair, minimum_phred)
        if any("?" in arm for arm in arms):
            pending[arms, row.library].append(name)
        else:
            trusted[name] = row
    deferred = tuple(sorted(name for members in pending.values() for name in members))
    unresolved = SampledFit("genome_copy_unresolved")
    if uncertain:
        return QualityFit("seed_quality_unresolved", None, records, deferred, uncertain, (), unresolved)
    local = infer_multi_seed(seeds, (*trusted.values(), *seed_replays.values()) if seed_replays else trusted.values(),
                             config, **(limits or {}))
    if local.status != "bounded_complete":
        sampled = SampledFit("resource_unresolved") if local.status == "resource_unresolved" else unresolved
        return QualityFit(local.status, local, records, deferred, (), (), sampled)

    grouped = tuple((signature, tuple(sorted(names))) for signature, names in sorted(pending.items()))
    evidence, prepared = [], {}
    work = _Work(verification_budget)
    try:
        for frame in local.frames:
            if frame.status != "bounded_complete":
                continue
            matches = _catalog(frame, trusted, records, tuple(signature for signature, _ in grouped), anchor_bases, work)
            summaries = []
            for (arms, _), members in grouped:
                witnesses = defaultdict(set)
                for starts, head in matches[arms]:
                    witnesses[starts].add(head)
                mask = tuple(tuple(i for i, base in enumerate(end) if base == "?") for end in arms)
                summaries.append(QualityGroup(members, mask, tuple((starts, tuple(sorted(heads)))
                                                                  for starts, heads in sorted(witnesses.items())),
                                              "catalogue_compatible" if witnesses else "placement_unresolved"))
            evidence.append(QualityFrame(frame.poses, tuple(summaries)))
            prepared[frame.poses] = matches
    except _Exhausted:
        return QualityFit("resource_unresolved", local, records, deferred, (), tuple(evidence),
                          SampledFit("resource_unresolved"), work.operations)

    def prepare(frame, reads, rule, budget):
        groups, unread = _options(frame, trusted, rule, budget)
        by_options, unknown = defaultdict(list), list(unread)
        for (arms, library), members in grouped:
            alternatives = set()
            for starts, name in prepared[frame.poses][arms]:
                budget.spend()
                alternatives.add(_option(trusted[name].pair, starts, library, rule))
            if not alternatives:
                unknown.extend(members)
            role = "measured" if rule.measured_library is None or library == rule.measured_library else "context"
            choices = tuple(sorted(alternatives, key=lambda option: (option.starts, option.cell, option.requirements)))
            by_options[role, choices].extend(members)
        added = []
        for (role, choices), names in by_options.items():
            members = tuple(sorted(names))
            added.append(CohortGroup(members[0], members, role, choices))
        return (*groups, *sorted(added, key=lambda group: group.source)), tuple(sorted(unknown))

    fit = fit_sampled_flow(replace(local, reads=records), rule, design, budget=genome_budget, prepare=prepare,
                           audit_single=audit_single)
    literal_minimum = fit.minimum_genomes
    investigate = fit.status == "sampling_model_conflict" or literal_minimum is not None and literal_minimum >= 2
    if not check_single_mismatch or not investigate:
        return QualityFit("bounded_complete", local, records, deferred, (), tuple(evidence), fit, work.operations, literal_minimum)

    try:
        candidates = _singleton_differences(local.frames, trusted, work)
    except _Exhausted:
        candidates = None
    if candidates is None or len(candidates) > counterfactual_budget:
        flow = replace(fit, status="resource_unresolved", minimum_genomes=None)
        return QualityFit("resource_unresolved", local, records, deferred, (), tuple(evidence), flow, work.operations, literal_minimum)

    checks = []
    for (name, mate, pos), neighborhoods in candidates:
        record = records[name]
        key = "q1" if mate == 0 else "q2"
        qualities = getattr(record.pair, key)
        alternate_pair = replace(record.pair, **{key: qualities[:pos] + chr(32 + minimum_phred) + qualities[pos + 1:]})
        alternate_pool = (replace(row, pair=alternate_pair) if ident == name else row for ident, row in records.items())
        attempted = infer_quality_flow(seeds, alternate_pool, config, rule=rule, design=design, minimum_phred=minimum_phred,
                                       anchor_bases=anchor_bases, verification_budget=verification_budget,
                                       genome_budget=genome_budget, limits=limits, check_single_mismatch=False,
                                       audit_single=audit_single)
        checks.append(SubstitutionCheck(name, mate, pos, neighborhoods, attempted.genome_copy))
    sensitive = any((trial.alternative.minimum_genomes is not None
                     and (literal_minimum is None or trial.alternative.minimum_genomes < literal_minimum))
                    or trial.alternative.status in {"genome_copy_unresolved", "resource_unresolved",
                                                    "calibration_frame_unresolved", "calibration_seed_unresolved"}
                    for trial in checks)
    if sensitive:
        fit = replace(fit, status="genome_copy_unresolved", minimum_genomes=None)
    return QualityFit("high_quality_sensitive" if sensitive else "bounded_complete", local, records, deferred, (), tuple(evidence),
                      fit, work.operations, literal_minimum, tuple(checks))
