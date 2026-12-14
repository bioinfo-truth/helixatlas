"""Audit single-seed PE150 local phase and work at increasing depth."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import replace
from itertools import combinations, product
import json
from random import Random

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_engine_validation import proof_audit
from scripts.fragment_growth_engine import GrowthConfig, Layout
from scripts.fragment_occurrence import infer_occurrences


LENGTH = 150
ROOT = 420
SITES = (250, 659)
REPEATS = (15, 770)
BACKBONE = (
    (70, 96), (119, 139), (147, 168), (178, 197), (211, 236), (243, 261),
    (271, 297), (300, 320), (328, 352), (359, 381), (390, 410), (428, 447),
    (461, 484), (498, 520), (530, 551), (560, 580), (589, 612), (624, 647),
    (653, 675), (689, 710), (725, 743),
)
GROWTH = GrowthConfig(
    overlap=83, minimum_insert=158, maximum_insert=559,
    allowed_inserts=tuple(sorted({158, 292, 293, 559} | {b - a + LENGTH for a, b in BACKBONE})),
    minimum_start=-420, maximum_start=425, maximum_hops=26, budget=300_000,
)
PILOT = 12991
HOLDOUT = (13001, 13002, 13003, 13004, 13005, 13006)
DEPTHS = (2_000, 20_000, 200_000)


def relative(starts):
    return tuple(start - ROOT for start in starts)


def variant(raw, sites, alleles):
    template = list(raw)
    for site, base in zip(sites, alleles, strict=True):
        template[site] = base
    return "".join(template)


def fragment(raw, name, a, b):
    return PairObservation(name, raw[a:a + LENGTH], reverse_complement(raw[b:b + LENGTH]))


def fixture(number, *, sites=SITES, repeat_copies=2):
    rng = Random(number)
    raw = rng.choices("ACGT", k=1480)
    if repeat_copies == 2:
        left, right = REPEATS
        raw[right:right + 166] = raw[left:left + 166]
    raw = variant(raw, SITES, "AA")
    seed = fragment(raw, "seed", ROOT, 1200)
    rows = [fragment(raw, f"backbone_{i:02}", a, b) for i, (a, b) in enumerate(BACKBONE)]
    for site in sites:
        alternate = variant(raw, (site,), "G")
        rows.extend(fragment(alternate, f"rare_{site}_{i}", site - 120 + 4 * i, site + 22 + 5 * i)
                    for i in range(2))
    rows.extend((fragment(raw, "repeat", REPEATS[0], REPEATS[0] + 8),
                 fragment(raw, "off_region", 1000, 1030)))
    link_start = (SITES[0] - 120, SITES[1] - 120)
    alternate = variant(raw, SITES, "GG")
    rows.append(fragment(alternate, "wrong_insert", link_start[0], link_start[1] + 2))
    link = fragment(alternate, "link", *link_start)
    rng.shuffle(rows)
    return seed, tuple(rows), link, raw


def literal_starts(template, arm):
    """Find all exact arm matches using only the withheld template."""
    start = template.find(arm)
    while start != -1:
        if GROWTH.minimum_start <= start - ROOT <= GROWTH.maximum_start:
            yield start
        start = template.find(arm, start + 1)


def oracle(raw, rows, sites):
    """Enumerate full placement assignments and minimal phase, independently of the solver."""
    paths = tuple("".join(values) for values in product("AG", repeat=len(sites)))
    support = defaultdict(lambda: defaultdict(set))
    for path in paths:
        template = variant(raw, sites, path)
        for row in rows:
            for a, b in product(literal_starts(template, row.r1),
                                literal_starts(template, reverse_complement(row.r2))):
                if b >= a and b - a + LENGTH in GROWTH.allowed_inserts:
                    support[row.pair_id][path].add(relative((a, b)))
    options = {row.pair_id: set().union(*support[row.pair_id].values()) for row in rows}
    names = sorted(name for name, starts in options.items() if starts)
    for count in range(1, len(paths) + 1):
        explanations = set()
        for mixture in combinations(paths, count):
            choices = [sorted(set().union(*(support[name][path] for path in mixture))) for name in names]
            for assignments in product(*choices):
                explanations.add((tuple(zip(names, assignments, strict=True)), mixture))
        if explanations:
            return options, explanations
    raise AssertionError("no feasible reference assignment")


def accepted(result, sites):
    paths = tuple("".join(values) for values in product("AG", repeat=len(sites)))
    inference = result.inference
    assert inference.status == "bounded_complete" and inference.growth.bridge is None
    assignments = set()
    for detail in inference.explanations:
        assert detail.fit.sites == relative(sites)
        if detail.fit.minimum_paths == inference.minimum_paths:
            layouts = tuple((layout.molecule, layout.starts) for layout in detail.scenario.layouts)
            for mixture in combinations(paths, inference.minimum_paths):
                if detail.fit.accepts_minimum(mixture):
                    assignments.add((layouts, mixture))
    assert assignments
    return assignments


def record(result, sites, repeat_copies):
    assignments = accepted(result, sites)
    inference = result.inference
    growth = inference.growth
    repeated_starts = tuple(placement.starts for placement in growth.molecules["repeat"].local)
    assert repeated_starts == tuple(relative((start, start + 8)) for start in REPEATS[:repeat_copies])
    counts = {site: defaultdict(int) for site in sites}
    origins = {site: set() for site in sites}
    for head, molecule in growth.molecules.items():
        if len(molecule.local) != 1 or molecule.symbolic:
            continue
        placement = molecule.local[0]
        atoms = dict(placement.observations)
        for site in sites:
            base = atoms.get(site - ROOT)
            if base is not None:
                counts[site][base] += len(result.owners[head])
            if base == "G":
                origins[site].add(placement.starts)
    for site in sites:
        assert len(origins[site]) >= 2
        assert all(counts[site][base] > 0 for base in "AG")
    assert not growth.molecules["off_region"].local and not growth.molecules["wrong_insert"].local
    # Count distinct fitted boundary problems once. Repeated placements may share a fit.
    fits = {id(detail.fit): detail.fit for detail in inference.explanations}
    return {
        "molecules": sum(map(len, result.owners.values())),
        "representatives": len(result.owners),
        "sites": relative(sites),
        "repeat_placements": repeated_starts,
        "support": {site - ROOT: {"physical_counts": dict(counts[site]), "g_starts": sorted(origins[site])}
                    for site in sites},
        "phase_classes": sorted({phase for _, phase in assignments}),
        "placement_phase_assignments": len(assignments),
        "placement_scenarios": len(inference.explanations),
        "recognition_operations": growth.operations,
        "overlap_checks": result.overlap_checks,
        "expanded_layouts": result.expanded_layouts,
        "distinct_boundary_fits": len(fits),
        "boundary_transitions": sum(fit.transitions_checked for fit in fits.values()),
        "peak_boundary_states": max(fit.peak_states for fit in fits.values()),
        "index_seconds": result.index_seconds,
        "recognize_seconds": result.recognize_seconds,
        "solve_seconds": result.solve_seconds,
    }


def small(number):
    seed, rows, link, raw = fixture(number)
    output = {}
    for key, pool in (("without_link", rows), ("with_link", (*rows, link))):
        result = infer_occurrences(seed, pool, GROWTH)
        expected_options, expected = oracle(raw, pool, SITES)
        grown = result.inference.growth
        actual = {name: {row.starts for row in grown.molecules[head].local}
                  for head, members in result.owners.items() for name in members}
        assert actual == expected_options
        assert accepted(result, SITES) == expected
        proof_audit(grown, seed, GROWTH)
        output[key] = record(result, SITES, 2)
        assert output[key]["placement_phase_assignments"] == (4 if key == "without_link" else 2)
        assert all(summary["physical_counts"]["G"] == (2 if key == "without_link" else 3)
                   for summary in output[key]["support"].values())
    source = Layout(link.pair_id, relative((SITES[0] - 120, SITES[1] - 120)))
    output["link_proofs"] = [
        {"depth": proof.depth, "anchors": [
            {"molecule": anchor.parent.molecule, "starts": anchor.parent.starts,
             "mate": anchor.mate + 1, "overlap": anchor.overlap} for anchor in proof.anchors
        ]}
        for proof in grown.proofs[source]
    ]
    output["link_starts"] = source.starts
    assert output["without_link"]["phase_classes"] == [("AA", "GG"), ("AG", "GA")]
    assert output["with_link"]["phase_classes"] == [("AA", "GG")]
    replay = infer_occurrences(seed, (*reversed(pool), pool[0], seed), GROWTH)
    assert replay.inference == result.inference and replay.owners == result.owners
    return output


def scale(number, count, *, sites=SITES, repeat_copies=2, linked=False, starts=12):
    seed, rows, link, raw = fixture(number, sites=sites, repeat_copies=repeat_copies)
    if linked:
        rows = (*rows, link)
    # Vary start combinations within each branch window without introducing new branches.
    assert 0 < starts <= 12
    first_starts = tuple(SITES[i % 2] - 125 + i // 2 for i in range(starts))
    pairs = tuple(fragment(raw, "dense", a, a + 20 + 3 * (i % 2)) for i, a in enumerate(first_starts))
    assert len({(row.r1, row.r2) for row in pairs}) == starts
    dense = (replace(pairs[i % starts], pair_id=f"dense_{i:06}") for i in range(count - len(rows)))
    result = infer_occurrences(seed, (*rows, *dense), GROWTH)
    output = record(result, sites, repeat_copies)
    assert output["molecules"] == count
    assert output["placement_phase_assignments"] == repeat_copies * (1 if linked or len(sites) == 1 else 2)
    assert all(output["support"][site - ROOT]["physical_counts"]["G"] == (3 if linked else 2) for site in sites)
    return output | {"start_signatures_in_dense_input": starts}


def repeat_depth(number, copies):
    seed, rows, _, _ = fixture(number)
    repeated = next(row for row in rows if row.pair_id == "repeat")
    stable = next(row for row in rows if row.pair_id == "backbone_11")
    extra = tuple(replace(repeated, pair_id=f"repeat_other_{i}") for i in range(copies - 1))
    fill = tuple(replace(stable, pair_id=f"fill_{i}") for i in range(2_000 - len(rows) - len(extra)))
    result = infer_occurrences(seed, (*rows, *extra, *fill), GROWTH)
    inference = result.inference
    assert sum(map(len, result.owners.values())) == 2_000
    owners = (repeated, *extra)
    assert all(result.owners[row.pair_id] == (row.pair_id,) for row in owners)
    scenarios = len(inference.explanations)
    if copies < 16:
        assert inference.status == "bounded_complete" and scenarios == 2**copies
    else:
        assert inference.status == "resource_unresolved" and scenarios == 0
    return {"status": inference.status, "repeat_molecules": copies, "placement_scenarios": scenarios,
            "recognition_operations": inference.growth.operations, "expanded_layouts": result.expanded_layouts,
            "overlap_checks": result.overlap_checks, "index_seconds": result.index_seconds,
            "recognize_seconds": result.recognize_seconds, "solve_seconds": result.solve_seconds}


def run(pilot):
    seeds = (PILOT,) if pilot else HOLDOUT
    audits = {seed: small(seed) for seed in seeds}
    depths = DEPTHS[:1] if pilot else DEPTHS
    depth = {seed: [scale(seed, n, linked=True) for n in depths] for seed in seeds[:3]}
    invariants = ("recognition_operations", "overlap_checks", "expanded_layouts", "boundary_transitions")
    for series in depth.values():
        assert len({tuple(row[key] for key in invariants) for row in series}) == 1
    structures = {
        "one_branch": scale(seeds[-1], 2000, sites=SITES[:1]),
        "one_repeat_occurrence": scale(seeds[-1], 2000, repeat_copies=1),
        "two_branches_two_repeat_occurrences": scale(seeds[-1], 2000),
    }
    starts = {count: scale(seeds[-1], 2000, starts=count) for count in (2, 6, 12)}
    assert starts[2]["overlap_checks"] < starts[6]["overlap_checks"] < starts[12]["overlap_checks"]
    seed, rows, _, _ = fixture(seeds[0])
    capped = infer_occurrences(seed, rows, replace(GROWTH, budget=100))
    assert capped.inference.status == "resource_unresolved" and not capped.inference.explanations
    broad = infer_occurrences(seed, rows, replace(GROWTH, allowed_inserts=(), overlap=38,
                                                  maximum_start=700, minimum_start=-500))
    assert broad.inference.status == "resource_unresolved" and not broad.inference.explanations
    return {"read_length": LENGTH, "audits": audits, "depth": depth, "structure": structures,
            "start_diversity": starts, "budget_control": capped.inference.status,
            "ambiguous_repeat_depth": [repeat_depth(seeds[-1], n) for n in (2, 8, 16)],
            "broader_search_control": {"status": broad.inference.status,
                                       "recognition_operations": broad.inference.growth.operations,
                                       "expanded_layouts": broad.expanded_layouts}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    options = parser.parse_args()
    print(json.dumps(run(options.pilot), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
