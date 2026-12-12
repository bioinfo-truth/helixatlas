"""Held-out synthetic exact-read panels for local recognition and joint flow."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict, replace
from itertools import product
import json
from random import Random

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_exact_depth import infer_exact_depth
from scripts.fragment_joint_flow import Genome, measure_block, solve_joint
from scripts.fragment_inference_engine import infer_local
from scripts.fragment_pipeline import infer_panel
from scripts.two_hop_local_deconvolution import repeat_fixture
from scripts.fragment_growth_engine import GrowthConfig

HELD_OUT = (11201, 11202, 11203, 11204)


def region(number, tag, width):
    rng = Random(number)
    observed = list(rng.choices("ACGT", k=260))
    origin = 45
    sites = range(origin - 16, origin - 16 + width)
    for site in sites:
        observed[site] = "A"
    seed = PairObservation(f"{tag}_seed", "".join(observed[origin:origin + 80]),
                           reverse_complement("".join(observed[190:230])))
    right = reverse_complement("".join(observed[origin + 34:origin + 74]))
    first = PairObservation(f"{tag}_primary", "".join(observed[origin - 16:origin + 24]), right)
    for site in sites:
        observed[site] = "G"
    second = PairObservation(f"{tag}_alternate", "".join(observed[origin - 16:origin + 24]), right)
    return seed, first, second


def raw_depth(seed_number, width, count, alternate=32):
    seed, first, second = region(seed_number, "depth", width)
    rows = [replace(second, pair_id=f"alternate_{i:06}") for i in range(alternate)]
    rows.extend(replace(first, pair_id=f"primary_{i:06}") for i in range(count - alternate))
    grouped = infer_exact_depth(seed, rows)
    if grouped.inference is None:
        return {"status": grouped.status, "molecules": count, "sites": width}
    fit = grouped.inference
    assert fit.minimum_paths == 2
    assert len(fit.explanations) == 1
    assert fit.accepts_minimum(("A" * width, "G" * width))
    assert not fit.accepts_minimum(("A" * width,))
    assert fit.explanations[0].fit.ordered_histories == 2
    assert tuple(sorted(map(len, grouped.owners.values()))) == (alternate, count - alternate)
    return {
        "status": grouped.status, "molecules": count, "sites": len(fit.explanations[0].fit.sites),
        "distinct_sequence_pairs": len(grouped.owners), "rare_support": alternate,
        "placement_operations": fit.growth.operations,
        "phase_transitions": fit.explanations[0].fit.transitions_checked,
        "index_seconds": grouped.index_seconds, "recognition_seconds": grouped.recognition_seconds,
    }


def exhaustive_flow(blocks, marker, link):
    """Independent oracle using one state vector for each calibrated unit of flow."""
    state_vectors = [tuple(
        copies for copies in product(range(block.capacity + 1), repeat=len(block.options))
        if 0 < sum(copies) <= block.capacity
    ) for block in blocks]
    states = tuple(product(*state_vectors))
    result = set()
    for units in product(states, repeat=marker):
        summed = tuple(tuple(sum(unit[i][j] for unit in units) for j in range(len(block.flow)))
                       for i, block in enumerate(blocks))
        if summed != tuple(block.flow for block in blocks):
            continue
        if link and not any(all(unit[i][j] > 0 for i, j in link) for unit in units):
            continue
        result.add(tuple(sorted(Genome(state, count) for state, count in Counter(units).items())))
    return result


def joint_case(number):
    observed = [region(number + i * 900, f"block_{i}", 1) for i in range(2)]
    results = {}
    measured = {}
    for label, marker, depth, capacity in (
        ("two_copies", 1, 1, 2), ("two_genomes", 2, 1, 1), ("ambiguous", 2, 2, 2),
    ):
        blocks = []
        for seed, primary, alternate in observed:
            rows = tuple(replace(row, pair_id=f"{row.pair_id}_{i}")
                         for row in (primary, alternate) for i in range(depth))
            block, status = measure_block(seed, rows, capacity)
            assert status == "bounded_complete" and block.flow == (depth, depth)
            replay, status = measure_block(seed, reversed(rows + rows[:1]), capacity)
            assert status == "bounded_complete" and replay == block
            blocks.append(block)
        inferred = solve_joint(blocks, marker)
        assert set(inferred.equivalent) == exhaustive_flow(blocks, marker, None)
        expected_counts = {"two_copies": [1], "two_genomes": [2], "ambiguous": [1, 2]}[label]
        assert sorted({len(g) for g in inferred.equivalent}) == expected_counts
        results[label] = {"minimum_genomes": inferred.minimum_genomes,
                          "equivalent_genome_counts": expected_counts, "equivalent": len(inferred.equivalent)}
        measured[label] = blocks

    bridge = PairObservation("physical_bridge", observed[0][1].r1, reverse_complement(observed[1][2].r1))
    middle = measured["two_genomes"]
    linked = solve_joint(middle, 2, (bridge, bridge))
    assert set(linked.equivalent) == exhaustive_flow(middle, 2, ((0, 0), (1, 1)))
    assert len(linked.equivalent) == 1 < results["two_genomes"]["equivalent"]
    unknown = PairObservation("unplaced_bridge", "A" * 40, "A" * 40)
    neutral = solve_joint(middle, 2, (unknown,))
    assert neutral.unresolved_molecules == ("unplaced_bridge",)
    assert len(neutral.equivalent) == results["two_genomes"]["equivalent"]
    conflict = solve_joint((middle[0], replace(middle[1], owners=middle[0].owners)), 2)
    assert conflict.status == "shared_flow_ownership_unresolved"
    limited = solve_joint(middle, 2, budget=1)
    assert limited.status == "resource_unresolved" and not limited.equivalent
    return results | {"linked_equivalent": len(linked.equivalent), "unplaced_bridge": neutral.unresolved_molecules,
                      "shared_owner": conflict.status, "resource": limited.status}


def controls(number):
    seed, first, second = region(number, "order", 2)
    rows = tuple(replace(p, pair_id=f"{p.pair_id}-{i}") for p in (first, second) for i in range(3))
    compact = infer_exact_depth(seed, reversed(rows + rows[:1]))
    exact = infer_local(seed, rows)
    assert compact.status == exact.status == "bounded_complete"
    for mixture in (("AA", "GG"), ("AG", "GA"), ("AG", "GG"), ("AA",)):
        assert compact.inference.accepts_minimum(mixture) == exact.accepts_minimum(mixture)
    assert sum(map(len, compact.owners.values())) == len(rows)
    repeated_seed, a, b = repeat_fixture(number)
    rejected = infer_exact_depth(repeated_seed, (a, b, replace(b, pair_id="B_copy")),
                                 GrowthConfig(allowed_inserts=(118, 152, 162, 172)))
    assert rejected.status == "grouped_placement_unresolved"
    windows = [{"seed": asdict(s), "fragments": list(map(asdict, (a, b))), "copy_capacity": 1, "exact_depth": True}
               for s, a, b in (region(number, "a", 1), region(number + 900, "b", 1))]
    local_only = infer_panel({"windows": windows})
    assert local_only["joint"]["status"] == "genome_copy_unresolved"
    assert all(report["minimum_local_paths"] == 2 for report in local_only["local"].values())
    joint = infer_panel({"windows": windows, "marker_flow": 2})
    assert joint["joint"]["minimum_genomes"] == 2 and len(joint["joint"]["equivalent"]) == 2
    json.dumps(joint, sort_keys=True)
    return {"order_and_replay": True, "ambiguous_optimization": rejected.status,
            "pipeline_without_calibration": local_only["joint"]["status"], "pipeline_joint_minimum": 2}


def run(pilot):
    numbers = (11191,) if pilot else HELD_OUT
    result = {"joint": {str(n): joint_case(n) for n in numbers}, "controls": controls(numbers[0])}
    depths = (2_000,) if pilot else (2_000, 20_000, 200_000)
    result["depth"] = [raw_depth(numbers[0], 4, d) for d in depths]
    assert all(row["status"] == "bounded_complete" for row in result["depth"])
    assert len({(r["placement_operations"], r["phase_transitions"]) for r in result["depth"]}) == 1
    widths = (1, 4, 8) if pilot else (1, 4, 8, 12)
    result["structure"] = [raw_depth(numbers[-1], w, 2_000) for w in widths]
    assert all(row["status"] == "bounded_complete" for row in result["structure"] if row["sites"] <= 8)
    if not pilot:
        assert result["structure"][-1]["status"] == "resource_unresolved"
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), indent=2, sort_keys=True))
