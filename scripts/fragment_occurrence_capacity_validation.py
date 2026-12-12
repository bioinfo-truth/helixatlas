"""Validate compressed PE150 layouts against physical assignments and deep coverage."""

from __future__ import annotations

import argparse
from dataclasses import asdict, replace
from itertools import combinations, product
import json
from random import Random
from time import perf_counter

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import Molecule, Placement
from scripts.fragment_engine_validation import proof_audit
from scripts.fragment_growth_engine import Growth, GrowthConfig, Layout
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_occurrence_capacity import check_capacity, fit_capacity
from scripts.fragment_occurrence_pipeline import infer_panel
from scripts.fragment_phase_pe150_validation import GROWTH, LENGTH, SITES, fixture, fragment, oracle, relative


PILOT = 13191
HOLDOUT = range(13201, 13207)
DEPTHS = (2_000, 20_000, 200_000)
LEFT = relative((15, 23))
RIGHT = relative((770, 778))
PHASES = tuple(combinations(("AA", "AG", "GA", "GG"), 2))


def repeat_members(rows, count):
    common = next(row for row in rows if row.pair_id == "repeat")
    return tuple(replace(common, pair_id=f"repeat_{i:06}") for i in range(1, count))


def local_phase(capacity):
    return {paths for paths in PHASES if capacity.fit.accepts_minimum(paths)}


def raw_case(number):
    seed, rows, link, raw = fixture(number)
    specimens = (*rows, *repeat_members(rows, 4))
    result = {}
    for linked in (False, True):
        pool = (*specimens, link) if linked else specimens
        found = infer_occurrences(seed, pool, GROWTH, compress_allocations=True)
        assert found.capacity_mode == "compressed" and found.inference.status == "bounded_complete"
        capacity = found.capacity
        options, assignments = oracle(raw, pool, SITES)
        grown = found.inference.growth
        proof_audit(grown, seed, GROWTH)
        layouts = {member: {row.starts for row in grown.molecules[name].local}
                   for name, members in found.owners.items() for member in members}
        assert layouts == options
        phases = local_phase(capacity)
        assert phases == {paths for _, paths in assignments}
        assert len(phases) == (1 if linked else 2)
        owners = found.owners["repeat"]
        assert len(owners) == 4
        checked = 0
        for paths, left, member_layout in product(PHASES, range(5), (None, LEFT, RIGHT)):
            pinned = () if member_layout is None else ((owners[1], member_layout),)
            goal = (("repeat", LEFT, left), ("repeat", RIGHT, 4 - left))
            expected = any(
                paths == phase and sum(dict(selected)[owner] == LEFT for owner in owners) == left
                and (member_layout is None or dict(selected)[owners[1]] == member_layout)
                for selected, phase in assignments
            )
            queried = check_capacity(capacity, counts=goal, pins=pinned, paths=paths).status
            assert queried == ("feasible" if expected else "infeasible")
            checked += 1
        result["linked" if linked else "unlinked"] = {
            "phase": sorted(phases), "physical_layout_assignments": len(assignments), "queries": checked,
        }
    repeated = next(row for row in pool if row.pair_id == owners[-1])
    replay = infer_occurrences(seed, (*reversed(pool), repeated, seed), GROWTH, compress_allocations=True)
    assert replay.inference == found.inference and replay.capacity == found.capacity

    # Same pool size and library geometry. One fragment gains a unique flank.
    config = replace(GROWTH, allowed_inserts=(*GROWTH.allowed_inserts, 231))
    before = infer_occurrences(seed, pool, config, compress_allocations=True)
    fine = fragment(raw, owners[-1], 15, 96)
    changed = tuple(fine if row.pair_id == fine.pair_id else row for row in pool)
    after = infer_occurrences(seed, changed, config, compress_allocations=True)
    assert len(before.owners["repeat"]) == 4 and len(after.owners["repeat"]) == 3
    assert after.owners[fine.pair_id] == (fine.pair_id,)
    assert tuple(after.capacity.terms[fine.pair_id]) == (relative((15, 96)),)
    assert local_phase(before.capacity) == local_phase(after.capacity) == {("AA", "GG")}
    assert check_capacity(before.capacity, counts=(("repeat", RIGHT, 4),)).status == "feasible"
    assert check_capacity(after.capacity, counts=(("repeat", RIGHT, 4),)).status == "infeasible"
    assert check_capacity(after.capacity, counts=(("repeat", RIGHT, 3),)).status == "feasible"
    assert check_capacity(after.capacity, pins=((fine.pair_id, RIGHT),)).status == "infeasible"
    result["unique_flank"] = {"shared_capacity": [4, 3], "member": fine.pair_id,
                              "member_placement": relative((15, 96))}
    return result


def conditional_count_controls():
    """Isolate phase-dependent placement counts and compare to literal assignments."""
    left, right = (-3, 0), (0, 5)
    known = {
        "first_a": ((1, "A"),), "first_g": ((1, "G"),),
        "second_a": ((2, "A"),), "second_g": ((2, "G"),),
    }
    stable = {name: Molecule((Placement((0, 1), 151, term),), ()) for name, term in known.items()}
    terms = {left: "AA", right: "AG"}
    repeated = Molecule(tuple(Placement(starts, 150 + starts[1] - starts[0],
                                        tuple(enumerate(bases, 1))) for starts, bases in terms.items()), ())
    molecules = stable | {"repeat": repeated}
    growth = Growth("bounded_complete", molecules, {Layout("repeat", left): ()}, {}, (), 0)
    phases = (("AA", "GG"), ("AG", "GA"))
    queries = 0
    for count in range(1, 5):
        members = ("repeat", *(f"repeat_{i}" for i in range(1, count)))
        _, capacity = fit_capacity(growth, {name: (name,) for name in stable} | {"repeat": members}, 1000)
        assert local_phase(capacity) == set(phases)
        worlds = {
            (paths, layout) for paths in phases for layout in product(terms, repeat=count)
            if all(terms[starts] in paths for starts in layout)
        }
        for a, b, paths, pin in product((None, *range(count + 2)), (None, *range(count + 2)),
                                        (None, *phases), (None, left, right)):
            pins = () if pin is None else ((members[-1], pin), (members[-1], pin))
            counts = tuple(("repeat", starts, amount) for starts, amount in ((left, a), (right, b))
                           if amount is not None)
            expected = any(
                (paths is None or phase == paths) and (pin is None or layout[-1] == pin)
                and (a is None or layout.count(left) == a) and (b is None or layout.count(right) == b)
                for phase, layout in worlds
            )
            status = check_capacity(capacity, counts=counts, pins=pins, paths=paths).status
            assert status == ("feasible" if expected else "infeasible")
            queries += 1
        assert check_capacity(capacity, pins=((members[0], left), (members[0], right))).status == "infeasible"
    assert check_capacity(capacity, counts=(("repeat", left, 4),), budget=1).status == "resource_unresolved"
    return queries


def dependency_case(number):
    rng = Random(number)

    def letters(length):
        return "".join(rng.choices("ACGT", k=length))

    left, right = letters(17), letters(17)
    root = ("".join(left[i % 17] for i in range(63)) + letters(10)
            + "".join(right[(i - 73) % 17] for i in range(73, 150)))
    r1 = letters(87) + "".join(left[i % 17] for i in range(-3, 60))
    r2 = "".join(right[(i - 73) % 17] for i in range(90, 167)) + letters(73)
    seed = PairObservation("seed", root, letters(150))
    anchor = PairObservation("anchor", r1, reverse_complement(r2))
    child = PairObservation("child", letters(120) + r1[:30], reverse_complement(r2[-30:] + letters(120)))
    rows = (anchor, child, replace(anchor, pair_id="anchor_2"))
    config = GrowthConfig(overlap=28, minimum_insert=330, maximum_insert=570, allowed_inserts=(330, 570),
                          minimum_start=-245, maximum_start=260, budget=200_000)
    exact = infer_occurrences(seed, rows, config)
    fallback = infer_occurrences(seed, rows, config, compress_allocations=True)
    assert fallback.capacity_mode == "exact_fallback" and fallback.capacity is None
    assert fallback.inference == exact.inference and fallback.owners == exact.owners
    assert fallback.inference.status == "bounded_complete"
    proof_audit(fallback.inference.growth, seed, config)
    anchors, children = ((-107, 73), (-90, 90)), ((-227, 193), (-210, 210))
    expected = {(anchors[a], anchors[b], children[c]) for a, b, c in product(range(2), repeat=3) if c in (a, b)}
    actual = {tuple(layout.starts for layout in detail.scenario.layouts) for detail in exact.inference.explanations}
    assert actual == expected
    bounded = infer_occurrences(seed, rows, config, scenario_budget=1, compress_allocations=True)
    assert bounded.inference.status == "resource_unresolved" and not bounded.inference.explanations
    return {"mode": fallback.capacity_mode, "assignments": len(actual), "low_budget": bounded.inference.status}


def scale(number, count, *, repeat_copies=2):
    seed, rows, link, _ = fixture(number, repeat_copies=repeat_copies)
    pool = (*rows, link, *repeat_members(rows, count))
    result = infer_occurrences(seed, pool, GROWTH, compress_allocations=True)
    capacity = result.capacity
    assert result.capacity_mode == "compressed" and result.inference.status == "bounded_complete"
    assert len(result.owners["repeat"]) == count and sum(map(len, result.owners.values())) == len(pool)
    assert tuple(capacity.terms["repeat"]) == ((LEFT, RIGHT) if repeat_copies == 2 else (LEFT,))
    assert local_phase(capacity) == {("AA", "GG")}
    last = result.owners["repeat"][-1]
    requested = (("repeat", LEFT, count // 2), ("repeat", RIGHT, count - count // 2))
    queries = ((requested, ((last, RIGHT),)), ((("repeat", LEFT, count),), ((last, RIGHT),))) if repeat_copies == 2 else (
        ((("repeat", LEFT, count),), ((last, LEFT),)), ((("repeat", LEFT, count - 1),), ()),
    )
    started = perf_counter()
    feasible, rejected = (check_capacity(capacity, counts=counts, pins=pins) for counts, pins in queries)
    query_seconds = perf_counter() - started
    assert feasible.status == "feasible" and rejected.status == "infeasible"
    return {"ambiguous_members": count if repeat_copies == 2 else 0, "repeat_members": count,
            "represented_groups": len(capacity.terms), "repeat_layouts": len(capacity.terms["repeat"]),
            "recognition_operations": result.inference.growth.operations, "overlap_checks": result.overlap_checks,
            "expanded_layouts": result.expanded_layouts, "solve_transitions": capacity.fit.transitions_checked,
            "query_transitions": feasible.boundary_transitions, "index_seconds": result.index_seconds,
            "recognize_seconds": result.recognize_seconds, "solve_seconds": result.solve_seconds,
            "query_seconds": query_seconds}


def json_control(number):
    seed, rows, link, _ = fixture(number)
    window = {"seed": asdict(seed), "fragments": [asdict(row) for row in (*rows, link)], "growth": asdict(GROWTH),
              "count_queries": [{"counts": [["repeat", LEFT, 1]]}, {"counts": [["repeat", RIGHT, 2]]}]}
    output = infer_panel(json.loads(json.dumps({"windows": [window]})))
    row = output["local"]["seed"]
    assert row["capacity_mode"] == "compressed"
    assert [query["status"] for query in row["count_queries"]] == ["feasible", "infeasible"]
    assert row["allocation_groups"]["repeat"] == {"capacity": 1, "layouts": (LEFT, RIGHT)}
    assert output["joint"]["status"] == "genome_copy_unresolved"


def run(pilot):
    seeds = (PILOT,) if pilot else tuple(HOLDOUT)
    raw = {seed: raw_case(seed) for seed in seeds}
    depth = {seed: [scale(seed, n) for n in (DEPTHS[:1] if pilot else DEPTHS)] for seed in seeds[:3]}
    counters = ("represented_groups", "repeat_layouts", "recognition_operations", "overlap_checks",
                "expanded_layouts", "solve_transitions", "query_transitions")
    for series in depth.values():
        assert len({tuple(row[key] for key in counters) for row in series}) == 1
    structure = {copies: scale(seeds[-1], DEPTHS[0], repeat_copies=copies) for copies in (1, 2)}
    assert structure[1]["expanded_layouts"] == 0 < structure[2]["expanded_layouts"]
    json_control(seeds[0])
    return {"read_length": LENGTH, "raw": raw, "conditional_queries": conditional_count_controls(), "depth": depth,
            "structure": structure, "dependency": dependency_case(seeds[0]), "json_control": "passed"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    options = parser.parse_args()
    print(json.dumps(run(options.pilot), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
