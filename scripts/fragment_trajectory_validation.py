"""Freeze fixed-length staggered raw-read controls for trajectory sharing."""

from __future__ import annotations

import argparse
from dataclasses import asdict, replace
from itertools import combinations, product
import json
from random import Random
from unittest.mock import patch

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import agrees, brute_layouts
from scripts.fragment_engine_end_to_end import exhaustive_flow
from scripts.fragment_engine_validation import exact_minima, nested_fixture, proof_audit
from scripts.fragment_exact_depth import infer_exact_depth
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_inference_engine import infer_local
from scripts.fragment_joint_flow import Genome, measure_block
from scripts.fragment_trajectory import infer_trajectory
from scripts.fragment_trajectory_pipeline import infer_panel
from scripts.two_hop_local_deconvolution import fixture, independent, repeat_fixture

SEEDS = (11601, 11602, 11603, 11604, 11605, 11606)
OFFSETS = (1, 4, 8, 16)
DEPTHS = (2_000, 20_000, 200_000)


def source(number, tag, width):
    bases = list(Random(number).choices("ACGT", k=340))
    origin = 100
    sites = range(origin - 7 - width + 1, origin - 7 + 1)
    for position in sites:
        bases[position] = "A"
    seed = PairObservation(f"{tag}_seed", "".join(bases[origin:origin + 80]),
                           reverse_complement("".join(bases[265:305])))

    def pair(name, slot, allele):
        content = bases.copy()
        for position in sites:
            content[position] = allele
        left = origin - 26 + slot
        right = origin + 31 + slot % 4
        return PairObservation(name, "".join(content[left:left + 40]),
                               reverse_complement("".join(content[right:right + 40])))

    return seed, pair


def panel(number, offsets, depth, width=1):
    seed, make = source(number, "depth", width)
    prototypes = [tuple(make(f"{allele}_{i}", i, allele) for i in range(offsets)) for allele in "AG"]
    reads = [replace(prototypes[1][i % offsets], pair_id=f"rare_{i:06}") for i in range(32)]
    reads += [replace(prototypes[0][i % offsets], pair_id=f"main_{i:06}") for i in range(depth - len(reads))]
    return seed, reads


def record(out):
    inference = out.inference
    return {
        "status": inference.status, "mode": out.mode, "sequence_pairs": len(out.owners),
        "molecules": sum(map(len, out.owners.values())), "placement_checks": out.placement_checks,
        "index_incidence_visits": out.incidence_visits,
        "phase_transitions": sum(item.fit.transitions_checked for item in inference.explanations),
        "all_minimums_per_scenario": [item.fit.minimum_paths for item in inference.explanations],
        "index_seconds": out.index_seconds, "recognize_seconds": out.recognize_seconds,
        "solve_seconds": out.solve_seconds,
    }


def ordinary_case(number, offsets, depth, width=1):
    seed, rows = panel(number, offsets, depth, width)
    out = infer_trajectory(seed, rows)
    assert out.mode == "trajectory"
    if width < 10:
        assert out.inference.status == "bounded_complete"
        assert out.inference.accepts_minimum(("A" * width, "G" * width))
        assert len(out.inference.explanations) == 1
        assert out.inference.explanations[0].fit.ordered_histories == 2
        assert sum(len(members) for owner, members in out.owners.items() if owner.startswith("rare_")) == 32
    return record(out)


def exact_minimum_audit(inference):
    shape = inference.explanations[0].fit.sites
    domains = tuple((site, tuple(sorted({base for molecule in inference.growth.molecules.values()
                                       for row in molecule.local for coord, base in row.observations if coord == site})))
                    for site in shape)
    answers = set().union(*(exact_minima(domains, case.constraints) for case in inference.explanations))
    minimum = min(map(len, answers))
    candidates = tuple("".join(path) for path in product(*(bases for _, bases in domains)))
    assert inference.minimum_paths == minimum
    assert {tuple(sorted(group)) for group in combinations(candidates, minimum) if inference.accepts_minimum(group)
            } == {tuple(sorted(group)) for group in answers if len(group) == minimum}
    return sum(len(case.layers) for case in (e.fit for e in inference.explanations))


def placement_case(number):
    seed, rows = panel(number, 8, 64)
    out = infer_trajectory(seed, rows)
    assert out.mode == "trajectory" and out.inference.status == "bounded_complete"
    independent_rows = brute_layouts(seed, rows)
    for representative, physical in out.owners.items():
        found = {choice.starts for choice in out.inference.growth.molecules[representative].local}
        assert len(found) == 1
        for name in physical:
            expected = {(item[0][1], item[1][1]) for item in independent_rows[name] if item and item[2] is not None}
            assert found == expected
    proof_audit(out.inference.growth, seed, GrowthConfig())
    before = out.inference
    same = infer_trajectory(seed, (rows[-1], *reversed(rows), rows[0]))
    assert same.inference == before and same.owners == out.owners
    exact_minimum_audit(before)
    limit = infer_trajectory(seed, rows, GrowthConfig(budget=1))
    assert limit.inference.status == "resource_unresolved" and not limit.inference.explanations

    paired, anchor, background, child, gap = fixture(number + 200)
    full = (anchor, *background, child)
    combined = infer_trajectory(paired, full)
    literal = independent(paired, full, range(70, 201))
    assert combined.mode == "trajectory" and combined.inference.growth.molecules == literal.molecules
    assert combined.inference.accepts_minimum(("AC", "GA"))
    assert not combined.inference.accepts_minimum(("AA", "GC"))
    exact_minimum_audit(combined.inference)
    proof_audit(combined.inference.growth, paired, GrowthConfig())
    missing = infer_trajectory(paired, (anchor, gap))
    assert not missing.inference.growth.molecules["gap"].local
    assert missing.inference.growth.partial["gap"] == ((1, 86),)

    deep_seed, chain = nested_fixture(number + 400)
    deep = infer_trajectory(deep_seed, reversed(chain), GrowthConfig(maximum_insert=300))
    assert deep.mode == "trajectory" and deep.inference.status == "bounded_complete"
    assert {layout.molecule: observations[0].depth for layout, observations in deep.inference.growth.proofs.items()
            } == {"A": 1, "B": 2, "C": 3, "D": 4}
    proof_audit(deep.inference.growth, deep_seed, GrowthConfig(maximum_insert=300))

    repeated_seed, a, b = repeat_fixture(number + 600)
    config = GrowthConfig(allowed_inserts=(118, 152, 162, 172))
    repeated = infer_trajectory(repeated_seed, (a, b), config)
    assert repeated.mode == "exact_fallback" and repeated.inference == infer_local(repeated_seed, (a, b), config)
    assert [layout.starts for layout in repeated.inference.growth.proofs if layout.molecule == "B"] == [
        (-46, 76), (-36, 86)]
    return {"physical_placements": len(rows), "replay_and_order": True, "two_hop": True,
            "gap_right_only": True, "four_hop": True, "repeat_fallback": True,
            "cutoff": limit.inference.status}


def fit_from_payload(response):
    return {
        tuple(sorted(Genome(tuple(tuple(block) for block in entry["copies"]), entry["weight"]) for entry in mixture))
        for mixture in response["joint"]["equivalent"]
    }


def joint_case(number):
    batches = []
    for i, marker in enumerate(("first", "second")):
        seed, make = source(number + i * 97, marker, 1)
        rows = [make(marker + "-A", 0, "A"), make(marker + "-G", 4, "G")]
        batches.append((seed, rows))
    windows, blocks = [], []
    for seed, rows in batches:
        block, status = measure_block(seed, rows, 1)
        assert status == "bounded_complete"
        blocks.append(block)
        windows.append({"seed": asdict(seed), "fragments": [asdict(row) for row in rows], "copy_capacity": 1})
    payload = {"windows": windows, "marker_flow": 2}
    before = infer_panel(payload)
    assert all(item["recognition_mode"] == "trajectory" for item in before["local"].values())
    assert fit_from_payload(before) == exhaustive_flow(blocks, 2, None)
    bridge = PairObservation("cross_seed", batches[0][1][0].r1, reverse_complement(batches[1][1][1].r1))
    after = infer_panel(payload | {"links": [asdict(bridge)]})
    assert fit_from_payload(after) == exhaustive_flow(blocks, 2, ((0, 0), (1, 1)))
    assert (len(fit_from_payload(before)), len(fit_from_payload(after))) == (2, 1)
    copy_windows = [window | {"copy_capacity": 2} for window in windows]
    copies = infer_panel({"windows": copy_windows, "marker_flow": 1})
    assert fit_from_payload(copies) == exhaustive_flow(tuple(replace(block, capacity=2) for block in blocks), 1, None)
    assert copies["joint"]["minimum_genomes"] == 1
    doubled_windows = [
        window | {"fragments": window["fragments"] + [row | {"pair_id": row["pair_id"] + "_new"}
                                                     for row in window["fragments"]]}
        for window in copy_windows
    ]
    ambiguous = infer_panel({"windows": doubled_windows, "marker_flow": 2})
    allowed = fit_from_payload(ambiguous)
    assert allowed == exhaustive_flow(tuple(replace(block, capacity=2, flow=(2, 2)) for block in blocks), 2, None)
    assert {len(mixture) for mixture in allowed} == {1, 2}
    return {"minimum_genomes": after["joint"]["minimum_genomes"], "equivalent_before_after": (2, 1),
            "single_genome_copies": len(fit_from_payload(copies)), "equivalent_genome_counts": (1, 2)}


def comparable_work(number, offsets):
    seed, rows = panel(number, offsets, 64)
    new = ordinary_case(number, offsets, 64)
    with patch("scripts.fragment_growth_engine.agrees", wraps=agrees) as observed:
        old = infer_exact_depth(seed, rows)
    return new | {"legacy_status": old.status, "legacy_overlaps": observed.call_count}


def run(pilot):
    selected = (11591,) if pilot else SEEDS
    panels = {str(seed): placement_case(seed) | {"joint": joint_case(seed)} for seed in selected}
    offset_counts = OFFSETS[:3] if pilot else OFFSETS
    depth_counts = DEPTHS[:1] if pilot else DEPTHS
    increasing_offsets = [comparable_work(selected[0], value) | {"start_positions": value} for value in offset_counts]
    increasing_depth = [ordinary_case(selected[-1], 16, value, 4) for value in depth_counts]
    assert len({(row["placement_checks"], row["index_incidence_visits"], row["phase_transitions"])
                for row in increasing_depth}) == 1
    width_counts = (1, 4, 8) if pilot else (1, 4, 8, 12)
    changing_structure = [ordinary_case(selected[-1], 8, 2_000, value) | {"sites": value} for value in width_counts]
    if not pilot:
        assert changing_structure[-1]["status"] == "resource_unresolved"
    for row in increasing_offsets:
        assert row["placement_checks"] <= 8 * row["sequence_pairs"]
        assert row["placement_checks"] < row["legacy_overlaps"]
    return {"small_panels": panels, "increasing_offsets": increasing_offsets,
            "increasing_depth": increasing_depth, "changing_structure": changing_structure}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), indent=2, sort_keys=True))
