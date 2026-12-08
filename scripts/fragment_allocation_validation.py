"""Accept exchangeable fragment allocations against literal assignment enumeration."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict, replace
from itertools import product
import json
from math import comb
from random import Random
from time import perf_counter

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_allocation import Allocation, AllocationGroup, AnchoredPair, check_counts, infer_allocations
from scripts.fragment_allocation_pipeline import infer_panel
from scripts.fragment_growth_engine import GrowthConfig
from scripts.two_hop_local_deconvolution import repeat_fixture

SEEDS = (11901, 11902, 11903, 11904, 11905, 11906)
DEPTHS = (2_000, 20_000, 200_000)
COPIES = (2, 4, 8, 16)


def repeated_panel(number, copies=2):
    rng = Random(number)

    def word(length):
        return "".join(rng.choices("ACGT", k=length))

    shared = word(100)
    raw_seed = word(145) + "".join(shared + word(80) for _ in range(copies))
    seed = PairObservation("seed", raw_seed, word(40))
    fragment = PairObservation("A", shared[:40], reverse_complement(shared[38:78]))
    starts = tuple(145 + 180 * offset for offset in range(copies))
    anchor = starts[-1] + 70
    pinned = PairObservation("B", fragment.r1, reverse_complement(raw_seed[anchor:anchor + 40]))
    config = GrowthConfig(maximum_start=len(raw_seed), allowed_inserts=(78, 110))
    return seed, fragment, pinned, starts, config


def literal(seed, reads, config):
    domain = range(config.minimum_start, config.maximum_start + 1)
    result = {}
    for row in reads:
        ends = (row.r1, reverse_complement(row.r2))
        options = []
        for raw in ends:
            starts = []
            for start in domain:
                overlap = range(max(0, start), min(len(seed.r1), start + len(raw)))
                if len(overlap) >= config.overlap and all(seed.r1[i] == raw[i - start] for i in overlap):
                    starts.append(start)
            options.append(starts)
        result[row.pair_id] = {
            (a, b) for a, b in product(*options) if a <= b
            and b + len(ends[1]) - a in config.allowed_inserts
            and all(ends[0][i - a] == ends[1][i - b] for i in range(b, min(a + len(ends[0]), b + len(ends[1]))))
        }
    return result


def audit(seed, reads, config, positions):
    allocation = infer_allocations(seed, reads, config)
    assert allocation.status == "bounded_complete"
    expected = literal(seed, reads, config)
    recovered = {name: {p.starts for p in group.layouts} for group in allocation.groups for name in group.members}
    assert recovered == expected
    assert all(expected.values())
    physical = set()
    for choices in product(*(sorted(layouts) for layouts in expected.values())):
        counts = Counter(layout[0] for layout in choices)
        physical.add(tuple(counts[site] for site in positions))
    accepted = set()
    for totals in product(range(len(expected) + 1), repeat=len(positions)):
        decision = check_counts(allocation, dict(zip(positions, totals, strict=True)))
        if decision.status == "feasible":
            accepted.add(totals)
            assert sum(amount for _, _, amount in decision.distribution) == len(expected)
    assert accepted == physical
    return allocation, accepted


def small(number):
    seed, a, pinned, starts, config = repeated_panel(number)
    b = replace(a, pair_id="B")
    before, choices = audit(seed, (a, b), config, starts)
    after, linked = audit(seed, (a, pinned), config, starts)
    assert choices == {(2, 0), (1, 1), (0, 2)}
    assert linked == {(1, 1), (0, 2)}
    assert len(before.groups) == 1 and len(after.groups) == 2
    again, replay = audit(seed, (b, a, b), config, starts)
    assert replay == choices and again.groups == before.groups
    single, alone = audit(seed, (a,), config, starts)
    assert alone == {(0, 1), (1, 0)}
    assert check_counts(single, dict.fromkeys(starts, 1)).status == "infeasible"
    assert infer_allocations(seed, (a, b), replace(config, budget=1)).status == "resource_unresolved"
    assert check_counts(before, dict.fromkeys(starts, 1), budget=1).status == "resource_unresolved"

    # R2 dependency and chained placement leave the independent-count scope.
    old_seed, parent, child = repeat_fixture(number + 500)
    growth = GrowthConfig(allowed_inserts=(118, 152, 162, 172))
    fallback = infer_panel({"seed": asdict(old_seed), "fragments": list(map(asdict, (parent, child))),
                            "growth": asdict(growth)})
    assert fallback["status"] == "conditional_scope_unresolved"
    assert len(fallback["conditional_exact"]["explanations"]) == 2
    rng = Random(number + 700)
    gap = PairObservation("gap", a.r1, "".join(rng.choices("ACGT", k=40)))
    absent = infer_allocations(seed, (a, gap), config)
    assert absent.status == "bounded_complete"
    unresolved = next(group for group in absent.groups if group.members == ("gap",))
    assert unresolved.layouts == () and unresolved.partial == tuple((0, start) for start in starts)
    return {"unlinked": sorted(choices), "linked": sorted(linked), "same_ID_replay": True,
            "two_distinct_ids": True, "resource": True, "conditional_fallback_keeps_both": True}


def flow_control():
    # Two ambiguous owners: individual range checks accept the request,
    # but the same physical capacity would be spent twice.
    def position(a):
        return AnchoredPair((a, a + 38), 78, ((a, a + 40), (a + 38, a + 78)))
    a = AllocationGroup(("a",), (position(10), position(20)), ())
    b = AllocationGroup(("b",), (position(30), position(40)), ())
    separate = Allocation("bounded_complete", "seed", (a, b))
    assert check_counts(separate, {10: 1, 20: 1}).status == "infeasible"
    assert check_counts(separate, {10: 1, 30: 1}).status == "feasible"
    constrained = Allocation("bounded_complete", "seed", (a, replace(b, layouts=(position(10),))))
    routed = check_counts(constrained, {10: 1, 20: 1})
    assert routed.distribution == (("a", 20, 1), ("b", 10, 1))
    rng = Random(11872)
    sites = (10, 20, 30, 40)
    queries = 0
    for trial in range(24):
        groups = tuple(AllocationGroup(
            tuple(f"{i}_{j}" for j in range(rng.randrange(1, 3))),
            tuple(position(site) for site in sorted(rng.sample(sites, rng.randrange(1, 5)))), (),
        ) for i in range(rng.randrange(1, 4)))
        fits = Allocation("bounded_complete", f"random_{trial}", groups)
        molecule_choices = [tuple(x.starts[0] for x in row.layouts) for row in groups for _ in row.members]
        expected = {tuple(choice.count(site) for site in sites) for choice in product(*molecule_choices)}
        total = len(molecule_choices)
        for occupancies in product(range(total + 1), repeat=len(sites)):
            if sum(occupancies) != total:
                continue
            actual = check_counts(fits, dict(zip(sites, occupancies, strict=True)))
            assert (actual.status == "feasible") == (occupancies in expected)
            if actual.distribution:
                assert tuple(sum(n for _, coord, n in actual.distribution if coord == site)
                             for site in sites) == occupancies
            queries += 1
    return {"cannot_double_spend": True, "rerouting": routed.distribution, "random_exact_queries": queries}


def boundary_conflict():
    rng = Random(11873)
    root = "".join(rng.choices("ACGT", k=100))
    seed = PairObservation("seed", root, "".join(rng.choices("ACGT", k=40)))
    a = PairObservation("a", root[43:83], reverse_complement(root[81:] + "A" * 21))
    b = PairObservation("b", root[43:83], reverse_complement(root[81:] + "C" + "A" * 20))
    config = GrowthConfig(maximum_start=100, allowed_inserts=(78,))
    assert literal(seed, (a, b), config) == {"a": {(43, 81)}, "b": {(43, 81)}}
    result = infer_panel({"seed": asdict(seed), "fragments": list(map(asdict, (a, b))),
                          "growth": asdict(config), "count_queries": [{43: 2}]})
    assert result["status"] == result["count_decisions"][0]["status"] == "conditional_scope_unresolved"
    exact = result["conditional_exact"]
    assert exact["minimum_local_paths"] == 2
    return {"shared_seed_start": 43, "conditional_minimum_local_paths": 2,
            "status": result["count_decisions"][0]["status"]}


def depth(number, count):
    seed, a, pinned, starts, config = repeated_panel(number)
    rows = [replace(a, pair_id=f"molecule_{i:06}") for i in range(count - 1)]
    result = infer_allocations(seed, (*rows, replace(a, pair_id="B")), config)
    narrowed = infer_allocations(seed, (*rows, pinned), config)
    assert len(result.groups) == 1 and len(narrowed.groups) == 2
    assert result.start_ranges() == dict.fromkeys(starts, (0, count))
    assert narrowed.start_ranges() == {starts[0]: (0, count - 1), starts[1]: (1, count)}
    started = perf_counter()
    midpoint = {starts[0]: count // 2, starts[1]: count - count // 2}
    before, after = check_counts(result, midpoint), check_counts(narrowed, midpoint)
    assert before.status == after.status == "feasible"
    assert check_counts(result, {starts[0]: count}).status == "feasible"
    assert check_counts(narrowed, {starts[0]: count}).status == "infeasible"
    elapsed = perf_counter() - started
    return {"physical_molecules": count, "ambiguous_molecules": len(result.groups[0].members),
            "group_layouts": len(result.groups[0].layouts), "compact_count_vectors": count + 1,
            "count_vectors_after_link": count, "overlap_checks": result.overlap_checks,
            "anchor_operations": result.operations, "query_augmentations": (before.augmentations, after.augmentations),
            "index_seconds": result.registration_seconds, "verify_seconds": result.verification_seconds,
            "solve_seconds": elapsed}


def structure(number, copies):
    seed, a, _, starts, config = repeated_panel(number, copies)
    rows = (replace(a, pair_id=f"molecule_{i:06}") for i in range(2_000))
    result = infer_allocations(seed, rows, config)
    assert result.status == "bounded_complete" and len(result.groups) == 1
    assert {p.starts for p in result.groups[0].layouts} == {(a, a + 38) for a in starts}
    targets = {start: 2_000 // copies for start in starts}
    decision = check_counts(result, targets)
    assert decision.status == "feasible" and decision.augmentations == copies
    return {"positions": copies, "group_layouts": len(result.groups[0].layouts),
            "overlap_checks": result.overlap_checks, "query_augmentations": decision.augmentations,
            "compact_count_vectors": comb(2_000 + copies - 1, copies - 1)}


def run(pilot):
    selected = (11891,) if pilot else SEEDS
    small_cases = {str(seed): small(seed) for seed in selected}
    depth_rows = [depth(selected[0], count) for count in (DEPTHS[:1] if pilot else DEPTHS)]
    assert len({(row["overlap_checks"], row["anchor_operations"], row["query_augmentations"]) for row in depth_rows}) == 1
    structure_rows = [structure(selected[-1], copies) for copies in (COPIES[:2] if pilot else COPIES)]
    return {"small": small_cases, "joint_capacity_control": flow_control(), "boundary_conflict": boundary_conflict(),
            "ambiguous_depth": depth_rows, "repeat_structure": structure_rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), sort_keys=True, indent=2))
