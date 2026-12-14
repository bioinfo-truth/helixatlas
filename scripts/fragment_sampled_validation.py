"""Validate PE150 sampling bounds with held-out physical coverage draws."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import replace
from itertools import product
import json
from random import Random

import numpy as np
from scipy.stats import beta, poisson

from scripts.fragment_calibrated_flow import CohortGroup, MARKER, Option, SupportedOption, _Work
from scripts.fragment_calibrated_flow_validation import genome_set
from scripts.fragment_joint_roles import fit_joint_roles
from scripts.fragment_multi_seed import infer_multi_seed
from scripts.fragment_pe150_validation import GROWTH, fixture, paired
from scripts.fragment_sampled_flow import (
    SamplingDesign, _allocate, check_sampled_allocation, fit_sampled_flow, prediction_interval,
)


SEEDS = (12701, 12702, 12703, 12704)
DEPTHS = (10, 40, 160)
REPETITIONS = 16
CHANNELS = ("marker", "left_A", "left_G", "right_A", "right_G")
TRUTHS = {"shared": (2, 2, 2, 2, 2), "near": (2, 1, 2, 1, 2), "separate": (4, 1, 3, 1, 3)}
PROFILES = {"one": ((('AG', 'AG'), 2),), "equivalent": ((('AA', 'AA'), 1), (('GG', 'GG'), 1)),
            "near": ((('A', 'A'), 1), (('GG', 'GG'), 1)), "separate": ((('A', 'A'), 1), (('G', 'G'), 3))}


def panel(number, *, linked=False):
    seeds, reads, rule, _, raw = fixture(number, "two_linked" if linked else "two", four=True)
    templates = {}
    for name in CHANNELS:
        prefix = "marker_" if name == "marker" else f"flow_{name}_"
        row = next(row for row in reads if row.pair.pair_id.startswith(prefix))
        templates[name] = replace(row, pair=replace(row.pair, pair_id=f"sample_{name}_000000"))
    group = tuple(row for row in reads if row.library != "measured") + tuple(templates.values())
    local = infer_multi_seed(seeds, group, GROWTH)
    assert local.status == "bounded_complete" and local.read_length == 150 and len(local.frames) == 1
    assert local.frames[0].fit.sites == (496, 976) and local.frames[0].bridge is None
    return seeds, local, replace(rule, regions=rule.regions[:2]), templates, raw


def draw_panel(topology, templates, counts):
    """Vary independent physical IDs while using fixed certified placements."""
    additions = {}
    registry = {name: row for name, row in topology.reads.items() if row.library != "measured"}
    for name, count in zip(CHANNELS, counts, strict=True):
        source = templates[name]
        ids = tuple(f"sample_{name}_{i:06}" for i in range(count))
        additions[source.pair.pair_id] = ids
        registry.update((ident, replace(source, pair=replace(source.pair, pair_id=ident))) for ident in ids)
    owners = {}
    frames = []
    for frame in topology.frames:
        groups = []
        for group in frame.allocation.groups:
            members = tuple(sorted(physical for name in group.members for physical in additions.get(name, (name,))))
            if members:
                groups.append(replace(group, members=members))
                owners[members[0]] = members
        frames.append(replace(frame, allocation=replace(frame.allocation, groups=tuple(groups))))
    return replace(topology, owners=owners, reads=registry, frames=tuple(frames))


def sampling(depth, mode):
    if mode == "uniform":
        return SamplingDesign(depth, (1, 4), (1, 1), {"left": (1, 1), "right": (1, 1)}), (1, 1, 1, 1, 1)
    design = SamplingDesign(depth, (1, 4), (1, 1), {"left": (0.55, 0.65), "right": (1.35, 1.45)})
    return design, (1, 0.6, 0.6, 1.4, 1.4)


def candidates(fit):
    return set().union(*(genome_set(frame) for frame in fit.frames))


def measure(number, topology, rule, templates, depth, mode, truth, repetitions):
    design, efficiencies = sampling(depth, mode)
    exact_rule = replace(rule, marker_yield=depth, regions=tuple(
        replace(region, yield_per_copy=round(depth * efficiencies[1 + 2 * index]))
        for index, region in enumerate(rule.regions)))
    rng = np.random.default_rng((number, depth, int(mode != "uniform"), tuple(TRUTHS).index(truth)))
    observed = Counter()
    for _ in range(repetitions):
        counts = tuple(map(int, rng.poisson(np.array(TRUTHS[truth]) * depth * efficiencies)))
        fitted = draw_panel(topology, templates, counts)
        result = fit_sampled_flow(fitted, rule, design)
        baseline = fit_joint_roles(fitted, exact_rule)
        assert result.status != "resource_unresolved"
        hypotheses = candidates(result)
        observed["replicates"] += 1
        for prefix, fit, models in (("sampled", result, hypotheses), ("exact", baseline, candidates(baseline))):
            observed[f"{prefix}_status_{fit.status}"] += 1
            observed[f"{prefix}_min_{fit.minimum_genomes}"] += 1
            if truth == "shared":
                observed[f"{prefix}_retains_one_truth"] += PROFILES["one"] in models
                observed[f"{prefix}_retains_two_equivalent_truth"] += PROFILES["equivalent"] in models
                observed[f"{prefix}_retains_both_truths"] += {PROFILES["one"], PROFILES["equivalent"]} <= models
                observed[f"{prefix}_false_split"] += fit.minimum_genomes is not None and fit.minimum_genomes >= 2
            else:
                observed[f"{prefix}_retains_two_truth"] += PROFILES[truth] in models
                observed[f"{prefix}_detects_two"] += fit.minimum_genomes == 2 and PROFILES[truth] in models
    return observed


def allocation_control(number):
    rng = Random(number)
    cells = (MARKER, ("region", "A"))
    lanes = tuple((cell, i) for cell in cells for i in (0, 1))
    comparisons = 0
    for case in range(96):
        groups, domains, physical = [], [], []
        for j in range(rng.randrange(1, 4)):
            members = tuple(f"fragment_{j}_{i}" for i in range(rng.randrange(1, 3)))
            options = tuple(Option((i, i + 5), cell, ()) for i, cell in enumerate(cells))
            available = tuple(SupportedOption(i, tuple(rng.sample((0, 1), rng.randrange(1, 3))))
                              for i in range(2) if rng.randrange(4)) or (SupportedOption(0, (0,)),)
            groups.append(CohortGroup(members[0], members, "measured", options))
            domains.append(available)
            physical.extend(tuple((options[row.option].cell, k) for row in available for k in row.genomes)
                            for _ in members)
        capacities = tuple((cell, k, (a := rng.randrange(3)), a + rng.randrange(4)) for cell, k in lanes)
        margins = tuple((cell, ((a := rng.randrange(4)), a + rng.randrange(5))) for cell in cells)
        expected = False
        for placement in product(*physical):
            counts = Counter(placement)
            if (all(a <= counts[cell, k] <= b for cell, k, a, b in capacities)
                    and all(a <= sum(counts[cell, k] for k in (0, 1)) <= b for cell, (a, b) in margins)):
                expected = True
                break
        assert _allocate(groups, domains, capacities, margins, _Work(100_000)) == expected, case
        comparisons += 1

    tails = 0
    for mean, spread, tail in product((0, 0.3, 4, 40, 150, 1000), (1, 1.3), (0.0025, 0.01)):
        lo, hi = prediction_interval(mean, mean * spread, tail)
        assert poisson.cdf(lo - 1, mean) <= tail and poisson.sf(hi, mean * spread) <= tail
        tails += 1
    return {"independent_physical_allocation_checks": comparisons, "poisson_tail_checks": tails}


def evidence_controls(number):
    seeds, topology, rule, templates, _ = panel(number)
    variable = draw_panel(topology, templates, (1, 1, 1, 1, 0))
    sparse_design = replace(sampling(1, "uniform")[0], unit_bounds=(2, 2))
    sparse = fit_sampled_flow(variable, rule, sparse_design)
    assert PROFILES["one"] in candidates(sparse) and PROFILES["equivalent"] in candidates(sparse)
    assert sparse.frames[0].states == (("left", ("A", "G")), ("right", ("A", "G")))
    missing = draw_panel(topology, templates, (0, 1, 1, 1, 0))
    assert fit_sampled_flow(missing, rule, sparse_design).status == "genome_copy_unresolved"
    assert fit_sampled_flow(variable, rule).status == "genome_copy_unresolved"
    tighter = replace(sampling(1, "uniform")[0], region_rates={"left": (1, 1)})
    assert fit_sampled_flow(variable, rule, tighter).status == "genome_copy_unresolved"
    assert fit_sampled_flow(variable, rule, sampling(1, "uniform")[0], budget=1).status == "resource_unresolved"

    # Full read-pool reruns, including new physical IDs and re-derived placement.
    linked_seeds, linked_topology, _, linked_templates, _ = panel(number, linked=True)
    single_copy = replace(rule, regions=tuple(replace(region, maximum_copies=1) for region in rule.regions))
    design = replace(sampling(40, "uniform")[0], unit_bounds=(2, 2))
    balanced = (80, 40, 40, 40, 40)
    flow, diagnostics = [], []
    for seed_group, views, exemplars in ((seeds, topology, templates), (linked_seeds, linked_topology, linked_templates)):
        constructed = draw_panel(views, exemplars, balanced)
        local = infer_multi_seed(seed_group, constructed.reads.values(), GROWTH)
        assert local.status == "bounded_complete" and local.frames[0].bridge is None
        direct = fit_sampled_flow(local, single_copy, design)
        assert direct.minimum_genomes == 2
        assert candidates(direct) == candidates(fit_sampled_flow(constructed, single_copy, design))
        flow.append(candidates(direct))
        diagnostics.append(len(flow[-1]))
    assert flow[1] < flow[0]
    assert ((('A', 'G'), 1), (('G', 'A'), 1)) in flow[0] - flow[1]
    assert ((('A', 'A'), 1), (('G', 'G'), 1)) in flow[1]
    seeds, reads, mixed_rule, _, _ = fixture(number, "mixed")
    raw_local = infer_multi_seed(seeds, reads, GROWTH)
    mixed_design = replace(sparse_design, maximum_genomes=1,
                           region_rates={region.name: (1, 1) for region in mixed_rule.regions})
    mixed_result = fit_sampled_flow(raw_local, mixed_rule, mixed_design)
    assert mixed_result.status == "bounded_complete"
    frame = mixed_result.frames[0]
    group = next(group for group in frame.groups if group.members[0] == "flow_repeat_0")
    assert len(group.members) == 3 and {option.cell[0] for option in group.options} == {"", "repeat_1"}
    feasible_counts = sorted({amount for model in frame.alternatives for amount in range(4) if
                              check_sampled_allocation(frame, model, {("flow_repeat_0", (304, 312)): amount}) == "feasible"})
    assert 1 in feasible_counts and len(feasible_counts) > 1
    return {"zero_sampled_G_retains_context_supported_states": True, "missing_marker_unresolved": True,
            "incomplete_rates_unresolved": True, "budget_unresolved": True, "linked_profile_counts": diagnostics,
            "raw_mixed_role_marker_counts": feasible_counts, "raw_pe150_reruns": 3}


def one_sided(count, total):
    return {"estimate": count / total,
            "lower_95": 0.0 if count == 0 else float(beta.ppf(0.05, count, total - count + 1)),
            "upper_95": 1.0 if count == total else float(beta.ppf(0.95, count + 1, total - count))}


def assess(totals):
    intervals = {}
    passed = True
    for key, row in sorted(totals.items()):
        _, d, truth = key.split(".")
        total = row["replicates"]
        if truth == "shared":
            channels = {"false_split": row["sampled_false_split"], "retains_one": row["sampled_retains_one_truth"],
                        "retains_both": row["sampled_retains_both_truths"]}
            passed &= channels["false_split"] <= total * 0.05 and channels["retains_one"] >= total * 0.95
            passed &= channels["retains_both"] >= total * 0.9
        else:
            channels = {"detects_two": row["sampled_detects_two"], "retains_two": row["sampled_retains_two_truth"]}
            passed &= channels["retains_two"] >= total * 0.95
            if int(d) == DEPTHS[-1]:
                passed &= channels["detects_two"] >= total * 0.8
        intervals[key] = {metric: one_sided(n, total) for metric, n in channels.items()}
    return bool(passed), intervals


def run(pilot):
    seeds = (12691,) if pilot else SEEDS
    repetitions = 2 if pilot else REPETITIONS
    totals = {}
    by_seed = {}
    for number in seeds:
        _, topology, rule, templates, _ = panel(number)
        records = {}
        for mode, depth, truth in product(("uniform", "biased"), DEPTHS, TRUTHS):
            key = f"{mode}.{depth}.{truth}"
            counts = measure(number, topology, rule, templates, depth, mode, truth, repetitions)
            totals.setdefault(key, Counter()).update(counts)
            records[key] = dict(counts)
        by_seed[str(number)] = records
    passed, intervals = assess(totals)
    return {"read_length": 150, "primary_criteria_passed": passed, "one_sided_intervals": intervals,
            "pooled": {key: dict(row) for key, row in totals.items()}, "by_seed": by_seed,
            "evidence_controls": evidence_controls(seeds[0]), "allocator_control": allocation_control(seeds[0])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), sort_keys=True, indent=2))
