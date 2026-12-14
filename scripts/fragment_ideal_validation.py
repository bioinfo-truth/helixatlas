"""Independently audit the ideal multi-seed and joint-role workflow."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import replace
from functools import lru_cache
from itertools import chain, combinations, combinations_with_replacement, product
import json
from random import Random
from types import SimpleNamespace
from time import perf_counter

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_calibrated_flow import check_flow_allocation
from scripts.fragment_calibrated_flow_validation import CASES, genome_set, physical_oracle
from scripts.fragment_engine_validation import proof_audit
from scripts.fragment_joint_roles import fit_joint_roles
from scripts.fragment_multi_seed import DEFAULT_READ_LENGTH, Offset, Pose, _positions, _swap, infer_multi_seed
from scripts.fragment_read_pool import PoolRead
from scripts.fragment_read_pool_validation import CONFIG, mixed
from scripts.fragment_window_join import _Work


SEEDS = (12501, 12502, 12503, 12504, 12505, 12506)
DEPTHS = (2_000, 20_000, 200_000)
START_COUNTS = (1, 4, 8, 16)
GROWTH = replace(CONFIG, minimum_start=-150, maximum_start=150)


def fixture(number, case, four=False):
    inputs, calibration, delta, raw, reads, rule = mixed(number, "one" if case == "mixed" else case)
    left, right = (row[0] for row in inputs)
    middle = PairObservation("middle", raw[162:202], reverse_complement(raw[635:675]))
    extra = PairObservation("near_right", raw[282:322], reverse_complement(raw[630:670]))
    left, right = (_swap(left) if case == "both_linked" else left), (_swap(right) if four else right)
    seeds = (left, _swap(middle), extra, right) if four else (left, _swap(middle), right)
    expected = [Pose("left", case == "both_linked", 0), Pose("middle", True, 162)]
    if four:
        expected.append(Pose("near_right", False, 282))
    expected.append(Pose("right", four, delta))
    if case == "mixed":
        rule = replace(rule, marker_starts=(*rule.marker_starts, rule.regions[2].starts),
                       regions=(*rule.regions[:2], rule.regions[3]))
    return seeds, reads, rule, tuple(expected), (inputs, calibration, raw)


def atoms_from_raw(raw, reads, *, length=40, sites=(124, 244), growth=GROWTH):
    """Direct literal search against every A/G template in this panel."""
    first, second = sites
    templates = tuple(raw[:first] + a + raw[first + 1:second] + b + raw[second + 1:]
                      for a, b in product("AG", repeat=2))

    @lru_cache(maxsize=None)
    def literal(word):
        return tuple(tuple(i for i in range(len(template) - length + 1) if template[i:i + length] == word)
                     for template in templates)

    table = {}
    for record in reads:
        pair = record.pair
        mate = pair.r2.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        table[pair.pair_id] = {(a, b): dict(enumerate(pair.r1, a)) | dict(enumerate(mate, b))
                              for left, right in zip(literal(pair.r1), literal(mate), strict=True)
                              for a, b in product(left, right) if b + length - a in growth.allowed_inserts}
    return table


def role_oracle(reads, table, rule):
    """Enumerate copy strings and assign each physical molecule independently."""
    regions = {region.starts: i for i, region in enumerate(rule.regions)}
    sites = tuple(region.sites[0] for region in rule.regions)
    records = {record.pair.pair_id: record for record in reads}
    choices = []
    available = [set() for _ in sites]
    possible = Counter()
    for name, layouts in table.items():
        if not layouts:
            assert records[name].library != rule.measured_library
            continue
        modes = set()
        for starts, atoms in layouts.items():
            requirements = tuple((i, atoms[site]) for i, site in enumerate(sites) if site in atoms)
            key = None
            if records[name].library == rule.measured_library:
                if starts in rule.marker_starts:
                    key = (-1, "")
                if starts in regions:
                    i = regions[starts]
                    key = i, atoms[sites[i]]
                    available[i].add(key[1])
            modes.add((key, requirements))
        choices.append(modes)
        possible.update({key for key, _ in modes})

    profiles = tuple(product(*(tuple("".join(c) for n in range(region.minimum_copies, region.maximum_copies + 1)
                                     for c in combinations_with_replacement(sorted(values), n))
                               for region, values in zip(rule.regions, available, strict=True))))
    upper = min(possible[-1, ""] // rule.marker_yield,
                *(sum(possible[i, base] for base in values) // (region.minimum_copies * region.yield_per_copy)
                  for i, (region, values) in enumerate(zip(rule.regions, available, strict=True))))
    observed = set()
    for units in range(1, upper + 1):
        for selected in combinations_with_replacement(profiles, units):
            genomes = Counter(selected)
            demand = {}
            for signature, weight in genomes.items():
                demand[signature, (-1, "")] = weight * rule.marker_yield
                for index, bases in enumerate(signature):
                    for allele, copies in Counter(bases).items():
                        demand[signature, (index, allele)] = weight * copies * rule.regions[index].yield_per_copy
            demand[None, None] = len(choices) - sum(demand.values())
            aggregated = Counter()
            for (_, key), count in demand.items():
                aggregated[key] += count
            if demand[None, None] < 0 or any(count > possible[key] for key, count in aggregated.items()):
                continue
            keys = tuple(demand)
            domains = []
            for modes in choices:
                admitted = set()
                for key, requirements in modes:
                    for signature in genomes:
                        if all(base in signature[i] for i, base in requirements):
                            dest = (signature, key) if key is not None else (None, None)
                            if dest in demand:
                                admitted.add(keys.index(dest))
                domains.append(tuple(sorted(admitted)))
            domains.sort(key=len)

            @lru_cache(maxsize=None)
            def visit(index, remaining):
                if index == len(domains):
                    return not any(remaining)
                return any(remaining[i] and visit(index + 1, (*remaining[:i], remaining[i] - 1, *remaining[i + 1:]))
                           for i in domains[index])

            if visit(0, tuple(demand.values())):
                observed.add(tuple(sorted(genomes.items())))
    return observed


def audit(number, case, controls=False):
    seeds, reads, rule, expected, (baseline, calibration, raw) = fixture(number, case, four=case in {"both", "both_linked"})
    local = infer_multi_seed(seeds, reads, GROWTH, read_length=40)
    assert local.status == "bounded_complete" and len(local.frames) == 1
    frame = local.frames[0]
    assert frame.poses == expected and frame.bridge is None and frame.fit.sites == (124, 244)
    assert not any(row.supported for row in local.offsets if row.left[0] == "left" and row.right[0] == "right")
    assert any(row.supported for row in local.offsets if row.left[0] == "left" and row.right[0] == "middle")
    table = atoms_from_raw(raw, reads)
    recovered = {name: {p.starts for p in group.layouts} for group in frame.allocation.groups for name in group.members}
    assert recovered == {name: set(options) for name, options in table.items()}
    assert sum(len(group) for group in local.owners.values()) == len(reads)
    assert all(source for _, _, source in frame.sources)
    root_reads = {seed.pair_id: seed for seed in seeds}
    for view in local.views:
        if view.status == "bounded_complete":
            root = root_reads[view.seed]
            proof_audit(view.growth.inference.growth, _swap(root) if view.swapped else root, GROWTH)
    possible = {combo for combo in combinations(("AA", "AG", "GA", "GG"), frame.fit.minimum_paths)
                if frame.fit.accepts_minimum(combo)}
    assert possible == ({("AA", "GG")} if case.endswith("linked") else {("AA", "GG"), ("AG", "GA")})
    assert not recovered["wrong_insert"] and not recovered["off_region"]
    flow = fit_joint_roles(local, rule)
    assert flow.status == "bounded_complete" and len(flow.frames) == 1
    counts = {len(explanation.genomes) for explanation in flow.frames[0].alternatives}
    actual = genome_set(flow.frames[0])
    assert actual == (role_oracle(reads, table, rule) if case == "mixed" else physical_oracle(baseline, calibration, raw))
    if case == "mixed":
        assert flow.minimum_genomes == 2 and counts == {2}
        assert flow.frames[0].marker_bounds == (1, 4)
        for explanation in flow.frames[0].alternatives:
            group = next(group for group in flow.frames[0].groups if group.members[0] == "flow_repeat_0")
            assert len(group.members) == 3 and {option.cell for option in group.options} == {
                ("", "marker"), ("repeat_1", raw[205])}
            for amount in range(4):
                result = check_flow_allocation(flow.frames[0], explanation, {("flow_repeat_0", (76, 78)): amount})
                assert (result == "feasible") == (amount == 1)
    if controls:
        replay = infer_multi_seed(tuple(reversed(seeds)), (*reversed(reads), reads[0]), GROWTH, read_length=40)
        assert replay.frames == local.frames and replay.owners == local.owners
        assert fit_joint_roles(replay, rule) == flow
        for cuts in ({"discovery_budget": 1}, {"coordinate_budget": 1}, {"boundary_budget": 1}):
            assert infer_multi_seed(seeds, reads, GROWTH, read_length=40, **cuts).status == "resource_unresolved"
        assert fit_joint_roles(local, rule, budget=1).status == "resource_unresolved"
        assert fit_joint_roles(local).status == "genome_copy_unresolved"
        missing = replace(rule, measured_library="missing")
        assert fit_joint_roles(local, missing).status == "genome_copy_unresolved"
    return actual, {"poses": [(pose.seed, pose.swapped, pose.start) for pose in frame.poses],
                    "local_combinations": len(possible), "minimum_genomes": flow.minimum_genomes,
                    "genome_numbers": sorted(counts), "genome_copy_combinations": len(actual),
                    "marker_bounds_before_joint_solve": flow.frames[0].marker_bounds,
                    "marker_numbers_after_joint_solve": sorted({sum(g.weight for g in row.genomes) * rule.marker_yield
                                                               for row in flow.frames[0].alternatives}),
                    "mixed_group_marker_count": 1 if case == "mixed" else None, "extra_controls": controls}


def coordinate_controls(number):
    views = tuple(SimpleNamespace(seed=seed, swapped=False) for seed in "abc")
    edges = tuple(Offset((a, False), (b, False), x, (), True)
                  for a, b, options in (("a", "b", (20, 40)), ("a", "c", (50, 70)), ("b", "c", (30,))) for x in options)
    joined = _positions(views, edges, _Work(1_000))
    expected = {(0, b, c) for b, c in product(range(100), repeat=2) if b in (20, 40) and c in (50, 70) and c - b == 30}
    assert {tuple(pose.start for pose in frame) for frame in joined} == expected

    rng = Random(number + 17_000)
    raw = [rng.choices("ACGT", k=180) for _ in range(2)]
    raw[1][48:96] = raw[0][48:96]

    def make(n, name, a, b):
        return PairObservation(name, "".join(raw[n][a:a + 40]), reverse_complement("".join(raw[n][b:b + 40])))

    seeds = make(0, "left", 32, 134), make(1, "right", 70, 134)
    rows = make(0, "left_support", 19, 56), make(1, "right_support", 48, 84), make(0, "repeat", 50, 52)
    config = replace(GROWTH, minimum_insert=42, maximum_insert=77, allowed_inserts=(42, 76, 77))
    result = infer_multi_seed(seeds, map(PoolRead, rows), config, read_length=40)
    assert result.status == "frame_evidence_unresolved" and not result.frames
    assert [(row.offset, row.supported) for row in result.offsets] == [(38, False)]
    return {"coordinate_cycle_solutions": sorted(expected), "unlinked_repeat_shift": 38, "unlinked_repeat_unresolved": True}


def scale(number, count, starts=0, extra=()):
    seeds, reads, rule, expected, (_, _, raw) = fixture(number, "both", four=True)
    root = next(record for record in reads if record.pair.pair_id == "repeat_0")
    shapes = tuple(PoolRead(PairObservation(f"start_{a}", raw[a:a + 40], reverse_complement(raw[a + 36:a + 76])), "context")
                   for a in range(2, 2 + starts)) or (root,)
    branches = []
    for site in extra:
        a, b = site - 20, site + 16
        base = "A" if raw[site] != "A" else "G"
        branches.append(PoolRead(PairObservation(f"branch_{site}", raw[a:site] + base + raw[site + 1:a + 40],
                                                reverse_complement(raw[b:b + 40])), "context"))
    additions = (replace(shapes[i % len(shapes)], pair=replace(shapes[i % len(shapes)].pair, pair_id=f"dense_{i:06}"))
                 for i in range(count - len(reads) - len(branches)))
    local = infer_multi_seed(seeds, chain(reads, branches, additions), GROWTH, read_length=40)
    assert local.status == "bounded_complete" and local.frames[0].poses == expected
    assert local.frames[0].fit.sites == tuple(sorted((124, 244, *extra)))
    assert sum(map(len, local.owners.values())) == count
    started = perf_counter()
    flow = fit_joint_roles(local, rule if not extra and not starts else None)
    elapsed = perf_counter() - started
    if not extra and not starts:
        assert len(flow.frames[0].alternatives) == 28
    return {"physical_molecules": count, "sequence_groups": len(local.owners), "distinct_added_starts": starts,
            "branch_sites": len(local.frames[0].fit.sites), "search_operations": local.search_operations,
            "overlap_checks": local.overlap_checks, "coordinate_operations": local.coordinate_operations,
            "genome_operations": flow.operations, "index_seconds": local.index_seconds,
            "recognition_seconds": local.recognition_seconds, "local_solve_seconds": local.solve_seconds,
            "genome_seconds": elapsed}


def run(pilot):
    seeds = (12491,) if pilot else SEEDS
    cases = {}
    for seed in seeds:
        evaluated = {case: audit(seed, case, controls=(seed == seeds[0] and case == "two")) for case in (*CASES, "mixed")}
        for case in ("two", "both"):
            assert evaluated[case + "_linked"][0] < evaluated[case][0]
        cases[str(seed)] = {case: detail for case, (_, detail) in evaluated.items()}
    coverage = [scale(seeds[0], n) for n in (DEPTHS[:1] if pilot else DEPTHS)]
    fields = ("sequence_groups", "search_operations", "overlap_checks", "coordinate_operations", "genome_operations")
    assert len({tuple(row[k] for k in fields) for row in coverage}) == 1
    diversity = [scale(seeds[-1], 2_000, starts=n) for n in (START_COUNTS[:2] if pilot else START_COUNTS)]
    structure = [scale(seeds[-1], 2_000, extra=extra) for extra in ((148,), (148, 268))]
    return {"small": cases, "coordinates": coordinate_controls(seeds[0]), "depth": coverage,
            "start_diversity": diversity, "branch_structure": structure}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--read-length", type=int, choices=(40, DEFAULT_READ_LENGTH), default=DEFAULT_READ_LENGTH)
    args = parser.parse_args()
    if args.read_length == DEFAULT_READ_LENGTH:
        from scripts.fragment_pe150_validation import run as run_pe150

        results = run_pe150(args.pilot)
    else:
        results = run(args.pilot)
    print(json.dumps(results, sort_keys=True, indent=2))
