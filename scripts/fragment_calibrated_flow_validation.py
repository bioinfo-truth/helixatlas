"""Validate calibrated copy/genome hypotheses against individual-molecule enumeration."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import replace
from functools import lru_cache
from itertools import combinations_with_replacement, product
import json

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_calibrated_flow import (
    Calibration, CohortGroup, Option, Region, SupportedOption, _assign, _Work,
    check_flow_allocation, fit_calibrated_flow,
)
from scripts.fragment_window_join import join_windows
from scripts.fragment_window_join_validation import CONFIG, SITES, panel


SEEDS = (12301, 12302, 12303, 12304, 12305, 12306)
CASES = {"one": (1, 1, 3, False), "two": (2, 1, 4, False), "two_linked": (2, 1, 4, True),
         "both": (2, 2, 6, False), "both_linked": (2, 2, 6, True)}


def fixture(number, case):
    units, allele_count, repeat_count, linked = CASES[case]
    seeds, windows, link, translation, repeats, raw = panel(number)
    marker = next(row for row in windows[0] if row.pair_id == "path_24")
    baseline = tuple(replace(marker, pair_id=f"marker_{i}") for i in range(units))
    variants = []
    for label, site in zip(("left", "right"), SITES, strict=True):
        a, b = site - 20, site + 16
        for allele in "AG":
            r1 = raw[a:site] + allele + raw[site + 1:a + 40]
            r2 = reverse_complement(raw[b:b + 40])
            variants.extend(PairObservation(f"flow_{label}_{allele}_{i}", r1, r2) for i in range(allele_count))
    repeat = next(row for row in windows[0] if row.pair_id == "repeat_0")
    ambiguous = tuple(replace(repeat, pair_id=f"flow_repeat_{i}") for i in range(repeat_count))
    added = (*baseline, *variants, *ambiguous, *((link,) if linked else ()))
    inputs = tuple((seed, (*rows, *added), CONFIG) for seed, rows in zip(seeds, windows, strict=True))
    regions = (Region("left", (104, 140), (124,), 2), Region("right", (224, 260), (244,), 2),
               *(Region(f"repeat_{i}", (s, s + 2), (s + 9,), 2) for i, s in enumerate(repeats)))
    calibration = Calibration(((24, 60),), tuple(row.pair_id for row in baseline),
                              tuple(row.pair_id for row in (*variants, *ambiguous)), regions)
    return inputs, calibration, translation, raw


def physical_oracle(inputs, calibration, raw):
    """Use literal template slices and recursive, individual source assignment."""
    units = len(set(calibration.marker_ids)) // calibration.marker_yield
    rows = {row.pair_id: row for _, view, _ in inputs for row in view}
    single_sites = tuple(region.sites[0] for region in calibration.regions)
    exact_alleles = tuple("AG" if site in SITES else raw[site] for site in single_sites)
    templates = tuple(raw[:SITES[0]] + a + raw[SITES[0] + 1:SITES[1]] + b + raw[SITES[1] + 1:]
                      for a, b in product("AG", repeat=2))

    @lru_cache(maxsize=None)
    def starts_of(word):
        return tuple(tuple(p for p in range(len(template) - 39) if template[p:p + 40] == word) for template in templates)

    domains = {}
    markers, captures = set(calibration.marker_ids), set(calibration.flow_ids)
    region_of = {region.starts: i for i, region in enumerate(calibration.regions)}
    for name, row in rows.items():
        options = set()
        mate = row.r2.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        for template, xs, ys in zip(templates, starts_of(row.r1), starts_of(mate), strict=True):
            for a, b in product(xs, ys):
                if b + 40 - a not in CONFIG.allowed_inserts:
                    continue
                requirements = tuple((i, template[site]) for i, site in enumerate(single_sites)
                                     if a <= site < a + 40 or b <= site < b + 40)
                channel = None
                if name in markers:
                    if (a, b) not in calibration.marker_starts:
                        continue
                    channel = (-1, "")
                if name in captures:
                    if (a, b) not in region_of:
                        continue
                    i = region_of[a, b]
                    channel = (i, template[single_sites[i]])
                options.add((channel, requirements))
        assert options or name == "gap"
        if options:
            domains[name] = options

    composed = tuple(product(*(tuple("".join(copy) for n in range(region.minimum_copies, region.maximum_copies + 1)
                                     for copy in combinations_with_replacement(alleles, n))
                               for region, alleles in zip(calibration.regions, exact_alleles, strict=True))))
    result = set()
    for unit_profiles in combinations_with_replacement(composed, units):
        profiles = Counter(unit_profiles)
        supply = {}
        for genotype, weight in profiles.items():
            supply[genotype, (-1, "")] = weight * calibration.marker_yield
            for i, copies in enumerate(genotype):
                for allele, count in Counter(copies).items():
                    supply[genotype, (i, allele)] = count * weight * calibration.regions[i].yield_per_copy
        # For these fixtures the marginal count of each singleton channel is exact.
        if sum(supply.values()) != len(markers) + len(captures):
            continue
        bins = tuple(supply)
        choices = []
        for options in domains.values():
            allowed = set()
            for channel, requirements in options:
                for genotype in profiles:
                    if all(base in genotype[i] for i, base in requirements):
                        if channel is None:
                            allowed.add(None)
                        elif (genotype, channel) in supply:
                            allowed.add(bins.index((genotype, channel)))
            if not allowed:
                break
            if None not in allowed:
                choices.append(tuple(sorted(allowed)))
        else:
            choices.sort(key=len)

            @lru_cache(maxsize=None)
            def assign(index, remaining):
                if index == len(choices):
                    return not any(remaining)
                for i in choices[index]:
                    if remaining[i] and assign(index + 1, (*remaining[:i], remaining[i] - 1, *remaining[i + 1:])):
                        return True
                return False

            if assign(0, tuple(supply.values())):
                result.add(tuple(sorted(profiles.items())))
    return result


def genome_set(frame):
    return {tuple(sorted((tuple("".join(state * c for state, c in zip(states, copies, strict=True))
                                for (_, states), copies in zip(frame.states, genome.copies, strict=True)), genome.weight)
                         for genome in explanation.genomes)) for explanation in frame.alternatives}


def assay(number, case, controls=False):
    inputs, calibration, delta, raw = fixture(number, case)
    joined = join_windows(inputs)
    assert joined.status == "bounded_complete" and len(joined.frames) == 1 and joined.frames[0].translation == delta
    fit = fit_calibrated_flow(joined, calibration)
    assert fit.status == "bounded_complete" and len(fit.frames) == 1
    frame = fit.frames[0]
    assert frame.marker_molecules == frame.marker_units == CASES[case][0]
    assert sum(len(group.members) for group in frame.groups if group.role == "flow") == len(calibration.flow_ids)
    assert frame.unresolved_owners == ("gap",) and joined.bridge is None
    alternatives = genome_set(frame)
    assert alternatives == physical_oracle(inputs, calibration, raw)
    allowed_sizes = sorted({len(models) for models in alternatives})
    assert allowed_sizes == ([1] if case == "one" else [2] if case.startswith("two") else [1, 2])
    assert fit.minimum_genomes == allowed_sizes[0]
    if case.startswith("two"):
        assert frame.single_exclusions and all(w.observed == 1 and w.required_multiple == 2 for w in frame.single_exclusions)
    repeat_group = next(group for group in frame.groups if group.members[0] == "flow_repeat_0")
    assert len(repeat_group.options) == 2 and len(repeat_group.members) == CASES[case][2]
    memberships = set()
    for explanation in frame.alternatives:
        repeat_count = sum(n for (region, _), n in explanation.flows if region == "repeat_0")
        memberships.add((len(explanation.genomes), repeat_count, len(repeat_group.members) - repeat_count))
        for request in range(len(repeat_group.members) + 1):
            status = check_flow_allocation(frame, explanation, {("flow_repeat_0", repeat_group.options[0].starts): request})
            assert (status == "feasible") == (request == repeat_count)
    if case.startswith("both"):
        assert {(1, 2, 4), (1, 4, 2), (2, 3, 3)} <= memberships and (1, 3, 3) not in memberships
    details = {}
    if controls:
        assert fit_calibrated_flow(joined).status == "genome_copy_unresolved"
        for incomplete in (replace(calibration, marker_ids=("absent_marker",)),
                           replace(calibration, flow_ids=(*calibration.flow_ids, "gap")),
                           replace(calibration, regions=calibration.regions[1:])):
            missing = fit_calibrated_flow(joined, incomplete)
            assert missing.status == "genome_copy_unresolved" and missing.minimum_genomes is None
        assert fit_calibrated_flow(joined, calibration, budget=1).status == "resource_unresolved"
        assert check_flow_allocation(frame, frame.alternatives[0], {}, budget=1) == "resource_unresolved"
        replay_inputs = tuple((seed, (*reversed(rows), rows[0]), cfg) for seed, rows, cfg in reversed(inputs))
        duplicate_captures = replace(calibration, marker_ids=(*calibration.marker_ids, calibration.marker_ids[0]),
                                     flow_ids=(*calibration.flow_ids, calibration.flow_ids[0]))
        assert fit_calibrated_flow(join_windows(replay_inputs), duplicate_captures) == fit
        assert len(joined.owners) < sum(len(rows) for _, rows, _ in inputs)
        inconsistent = fit_calibrated_flow(joined, replace(calibration, marker_yield=3))
        assert inconsistent.status == "genome_copy_unresolved" and inconsistent.frames[0].status == "calibration_inconsistent"
        minimum_two = replace(calibration.regions[0], minimum_copies=2)
        conflict = fit_calibrated_flow(joined, replace(calibration, regions=(minimum_two, *calibration.regions[1:])))
        assert conflict.status == "calibrated_conflict" and conflict.minimum_genomes is None
        enrolled = set(calibration.marker_ids) | set(calibration.flow_ids)
        scaled_inputs = tuple((seed, (*rows, *(replace(row, pair_id="double_" + row.pair_id)
                                              for row in rows if row.pair_id in enrolled)), cfg)
                              for seed, rows, cfg in inputs)
        doubled = replace(calibration, marker_yield=2,
                          marker_ids=(*calibration.marker_ids, *("double_" + name for name in calibration.marker_ids)),
                          flow_ids=(*calibration.flow_ids, *("double_" + name for name in calibration.flow_ids)),
                          regions=tuple(replace(region, yield_per_copy=2) for region in calibration.regions))
        doubled_fit = fit_calibrated_flow(join_windows(scaled_inputs), doubled)
        assert doubled_fit.status == "bounded_complete" and doubled_fit.minimum_genomes == fit.minimum_genomes
        assert doubled_fit.frames[0].marker_molecules == 2 * frame.marker_molecules
        assert genome_set(doubled_fit.frames[0]) == alternatives == physical_oracle(scaled_inputs, doubled, raw)
        details = {"double_yield_preserved": True, "no_calibration_unresolved": True,
                   "missing_evidence_unresolved": True, "inconsistent_marker_yield_unresolved": True,
                   "calibrated_copy_conflict": True, "replay_and_order": True, "budget_unresolved": True}
    return alternatives, {"minimum_genomes": fit.minimum_genomes, "allowed_genome_counts": allowed_sizes,
                          "equivalent_profiles": len(alternatives), "repeat_splits_by_genome_count": sorted(memberships),
                          "single_exclusions": [{"cell": w.cell, "observed": w.observed, "multiple": w.required_multiple,
                                                 "owners": w.owners} for w in frame.single_exclusions],
                          "marker_molecules": frame.marker_molecules, "operations": fit.operations, **details}


def capacity_control():
    cell = ("left", "A")
    group = CohortGroup("a", ("a", "b"), "flow", (Option((10, 12), cell, ()), Option((50, 52), cell, ())))
    capacity = ((cell, 0, 1), (cell, 1, 1))
    edges = ((SupportedOption(0, (0,)), SupportedOption(1, (1,))),)
    assert _assign((group,), edges, capacity, _Work(100))
    assert not _assign((group,), edges, capacity, _Work(100), {("a", (10, 12)): 2})
    assert not _assign((group,), (edges[0][:1],), capacity, _Work(100))
    return {"same_allele_capacity_cannot_be_borrowed_between_genomes": True}


def run(pilot):
    selected = (12291,) if pilot else SEEDS
    results = {}
    for number in selected:
        cases = {case: assay(number, case, controls=(number == selected[0] and case == "two")) for case in CASES}
        for case in ("two", "both"):
            assert cases[case + "_linked"][0] < cases[case][0]
        assert len(cases["two"][0]) == 2 and len(cases["two_linked"][0]) == 1
        results[str(number)] = {case: record for case, (_, record) in cases.items()}
    return {"seeds": results, "genome_specific_capacity_control": capacity_control()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), sort_keys=True, indent=2))
