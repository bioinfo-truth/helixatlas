"""Validate local repeat choices on fixed-length exact paired reads."""

from __future__ import annotations

import argparse
from dataclasses import asdict, replace
from itertools import product
import json
from random import Random

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_engine_validation import compare_minima, proof_audit
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_inference_engine import infer_local
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_occurrence_pipeline import infer_panel
from scripts.two_hop_local_deconvolution import fixture, repeat_fixture

SEEDS = (11801, 11802, 11803, 11804, 11805, 11806)
DEPTHS = (2_000, 20_000, 200_000)
COPIES = (2, 4, 8, 16)


def scenario_keys(result):
    return {tuple((layout.molecule, layout.starts) for layout in explanation.scenario.layouts)
            for explanation in result.explanations}


def repeat_worlds(seed, anchor, children, inserts):
    """Independent direct offset enumeration on a single repeat-anchor family."""
    root = dict(enumerate(seed.r1))
    starts = range(-90, len(seed.r1) + 81)

    def matches(row, others):
        spans = [row.keys() & region.keys() for region in others]
        return all(all(row[i] == region[i] for i in common) for region, common in zip(others, spans)) and (
            any(len(common) >= 14 for common in spans)
        )

    def choices(pair, parents):
        arms = (pair.r1, reverse_complement(pair.r2))
        candidates = [[(start, dict(enumerate(raw, start))) for start in starts] for raw in arms]
        hits = [[(start, atoms) for start, atoms in candidates[mate] if matches(atoms, parents)]
                for mate in (0, 1)]
        for (a, left), (b, right) in product(*hits):
            if a <= b and b + len(arms[1]) - a in inserts and all(left[i] == right[i] for i in left.keys() & right.keys()):
                yield (a, b), (left, right)

    sets = set()
    for root_layout, literal in choices(anchor, (root,)):
        branches = [tuple(layout for layout, _ in choices(row, (root, *literal))) for row in children]
        for options in product(*branches):
            sets.add(tuple(sorted(((anchor.pair_id, root_layout),
                                   *((row.pair_id, place) for row, place in zip(children, options))))))
    return sets


def mixed(number, depth):
    seed, anchor, child = repeat_fixture(number)
    padding = "".join(Random(number + 1_000).choices("ACGT", k=180))
    seed = replace(seed, r1=seed.r1[:29] + padding + seed.r1[29:])
    offset = len(padding)
    spans = (78, *(insert + offset for insert in (118, 152, 162, 172)))
    config = GrowthConfig(maximum_insert=max(spans), maximum_start=len(seed.r1) + 80, allowed_inserts=spans)
    prototypes = tuple(PairObservation(
        f"stable_{shift:02}", seed.r1[50 + shift:90 + shift],
        reverse_complement(seed.r1[88 + shift:128 + shift])
    ) for shift in range(16))
    rows = [anchor, child] + [replace(prototypes[i % 16], pair_id=f"stable_{i:06}")
                              for i in range(depth - 2)]
    extra = PairObservation("unique_mate", child.r1, reverse_complement(seed.r1[32 + offset:72 + offset]))
    return seed, rows, extra, config


def repeat_case(number):
    seed, a, b = repeat_fixture(number)
    c = PairObservation("C", b.r1, reverse_complement(seed.r1[32:72]))
    config = GrowthConfig(allowed_inserts=(118, 152, 162, 172))
    before = infer_occurrences(seed, (a, b), config)
    after = infer_occurrences(seed, (c, a, b), config)
    expected = [repeat_worlds(seed, a, children, config.allowed_inserts) for children in ((b,), (b, c))]
    assert tuple(map(len, expected)) == (2, 1)
    for result, rows, oracle in zip((before, after), ((a, b), (a, b, c)), expected, strict=True):
        assert result.inference.status == "bounded_complete"
        assert scenario_keys(result.inference) == scenario_keys(infer_local(seed, rows, config)) == oracle
        proof_audit(result.inference.growth, seed, config)
    replay = infer_occurrences(seed, (b, c, a, b), config)
    assert replay.inference == after.inference and replay.owners == after.owners
    assert len(after.inference.growth.molecules["B"].local) == 2
    twin = replace(b, pair_id="B_second_molecule")
    twins = infer_occurrences(seed, (a, b, twin), config)
    assert twins.owners["B"] == ("B",) and twins.owners[twin.pair_id] == (twin.pair_id,)
    assert scenario_keys(twins.inference) == repeat_worlds(seed, a, (b, twin), config.allowed_inserts)
    limit = infer_occurrences(seed, (a, b), replace(config, budget=1))
    assert limit.inference.status == "resource_unresolved" and not limit.inference.growth.proofs
    limit = infer_occurrences(seed, (a, b), config, scenario_budget=1)
    assert limit.inference.status == "resource_unresolved" and not limit.inference.explanations

    paired, a, marginal, b, gap = fixture(number + 600)
    success = infer_occurrences(paired, (a, *marginal, b))
    baseline = infer_local(paired, (a, *marginal, b))
    assert success.inference.growth.molecules == baseline.growth.molecules
    assert success.inference.accepts_minimum(("AC", "GA")) and compare_minima(success.inference) == 1
    missing = infer_occurrences(paired, (a, gap))
    assert not missing.inference.growth.molecules["gap"].local
    assert missing.inference.growth.partial["gap"] == ((1, 86),)
    return {"before": len(expected[0]), "after": len(expected[1]), "supported_B_placements": 2,
            "identical_sequence_distinct_ambiguous_molecules": True,
            "gap_remains_unknown": True, "replay_order_independent": True, "resource": limit.inference.status}


def record(out):
    return {"status": out.inference.status, "physical_fragments": sum(map(len, out.owners.values())),
            "representatives": len(out.owners), "ambiguous": len(out.ambiguous),
            "overlap_checks": out.overlap_checks, "expanded_layouts": out.expanded_layouts,
            "placement_scenarios": len(out.inference.explanations),
            "index_seconds": out.index_seconds, "recognize_seconds": out.recognize_seconds,
            "solve_seconds": out.solve_seconds}


def depth_case(number, n):
    seed, rows, extra, config = mixed(number, n)
    out = infer_occurrences(seed, rows, config)
    assert out.inference.status == "bounded_complete" and out.ambiguous == ("A", "B")
    assert len(out.inference.explanations) == 2 and len(out.owners) == 18
    assert sum(map(len, out.owners.values())) == n
    refined = infer_occurrences(seed, [*rows, extra], config)
    assert refined.inference.status == "bounded_complete" and len(refined.inference.explanations) == 1
    assert len(refined.inference.growth.molecules["B"].local) == 2
    return record(out) | {"scenarios_after_new_link": len(refined.inference.explanations)}


def structure_case(number, copies):
    rng = Random(number + 23)
    prefix = "".join(rng.choices("ACGT", k=145))
    repeat = "".join(rng.choices("ACGT", k=90))
    separators = ["".join(rng.choices("ACGT", k=80)) for _ in range(copies)]
    first = prefix + "".join(repeat + pad for pad in separators)
    seed = PairObservation("seed", first, "".join(rng.choices("ACGT", k=40)))
    b = PairObservation("repeat", repeat[:40], reverse_complement(repeat[38:78]))
    prototypes = tuple(PairObservation(f"stable_{shift:02}", first[shift:shift + 40],
                                       reverse_complement(first[shift + 38:shift + 78]))
                       for shift in range(16))
    rows = [b] + [replace(prototypes[i % 16], pair_id=f"stable_{i:06}") for i in range(1_999)]
    out = infer_occurrences(seed, rows, GrowthConfig(maximum_start=len(first), allowed_inserts=(78,)))
    assert out.inference.status == "bounded_complete" and out.ambiguous == ("repeat",)
    actual = {p.starts for p in out.inference.growth.molecules["repeat"].local}
    assert actual == {(145 + 170 * i, 183 + 170 * i) for i in range(copies)}
    assert len(out.inference.explanations) == copies
    return record(out) | {"copy_occurrences": copies}


def run(pilot):
    selected = (11791,) if pilot else SEEDS
    small = {str(number): repeat_case(number) for number in selected}
    depth = [depth_case(selected[0], n) for n in (DEPTHS[:1] if pilot else DEPTHS)]
    assert len({(row["overlap_checks"], row["expanded_layouts"]) for row in depth}) == 1
    structure = [structure_case(selected[-1], copies) for copies in (COPIES[:2] if pilot else COPIES)]
    assert [row["expanded_layouts"] for row in structure] == [row["copy_occurrences"] for row in structure]
    seed, rows, _, config = mixed(selected[0], 34)
    response = infer_panel({"windows": [{"seed": asdict(seed), "fragments": list(map(asdict, rows)),
                                        "growth": asdict(config)}]})
    assert response["joint"]["status"] == "genome_copy_unresolved"
    assert len(response["local"]["seed"]["explanations"]) == 2
    json.dumps(response, sort_keys=True)
    return {"small": small, "depth": depth, "structure": structure, "json_entry": True}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), indent=2, sort_keys=True))
