"""Frozen PE150 shape workloads with physical identity and separate work counters."""

from argparse import ArgumentParser
from dataclasses import replace
import json
from random import Random
from time import perf_counter

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_context_morphology import find_context_contacts
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_occurrence import infer_occurrences


FIXTURES = (48131, 48173, 48197, 48221, 48239, 48247)


def paired(sequence, name, starts):
    first, second = starts
    return PairObservation(name, sequence[first:first + 150],
                           reverse_complement(sequence[second:second + 150]), "D" * 150, "D" * 150)


def sequence_fixture(number):
    rng = Random(number)
    return "".join(rng.choices("ACGT", k=550)), "".join(rng.choices("ACGT", k=230))


def bridge_fixture(number):
    near, other = sequence_fixture(number)
    extension = near[:320] + other
    return paired(near, "seed", (0, 80)), (
        paired(near, "local", (100, 170)), paired(extension, "bridge", (170, 270)),
        paired(extension, "outer_a", (325, 355)), paired(extension, "outer_b", (365, 395)),
    )


def measure(seed, pool):
    fit = infer_occurrences(seed, pool, CONFIG, compress_allocations=True, seed_mate_offset=80,
                            seed_is_observation=True)
    before = perf_counter()
    shape = find_context_contacts(fit, seed.pair_id, overlap=CONFIG.overlap, maximum_hops=CONFIG.maximum_hops)
    elapsed = perf_counter() - before
    solves = {id(row.fit): row.fit for row in fit.inference.explanations}
    return {"observed_fragments": 1 + len(pool), "geometry_operations": fit.inference.growth.operations,
            "shape_tracks": shape.tracks, "shape_overlap_checks": shape.overlap_checks,
            "shape_reachability_checks": shape.reachability_checks, "shape_contacts": len(shape.contacts),
            "local_status": fit.inference.status, "minimum_paths": fit.inference.minimum_paths,
            "variant_sites": sorted({len(row.sites) for row in solves.values()}),
            "boundary_transitions": sum(row.transitions_checked for row in solves.values()),
            "index_seconds": fit.index_seconds, "shape_seconds": elapsed,
            "geometry_seconds": fit.recognize_seconds, "solve_seconds": fit.solve_seconds}


def depth_workload(number, depths):
    seed, tracks = bridge_fixture(number)
    depth = []
    for copies in depths:
        started = perf_counter()
        pool = tuple(replace(row, pair_id=f"{row.pair_id}_{i:02d}") for row in tracks for i in range(copies))
        depth.append({"copies": copies, "pool_generation_seconds": perf_counter() - started} | measure(seed, pool))
    return depth


def workload(number):
    seed, _ = bridge_fixture(number)
    near, _ = sequence_fixture(number)
    starts = ((12, 82), (20, 90), (28, 98), (36, 106), (42, 112), (48, 118))
    sites = (58, 115, 170)
    alternatives = tuple(near[:site] + next(base for base in "ACGT" if base != near[site]) + near[site + 1:]
                         for site in sites)
    structures = []
    for branches in (0, 1, 3):
        pool = tuple(paired(alternatives[i // 2] if i // 2 < branches else near, f"fragment_{i}", coord)
                     for i, coord in enumerate(starts))
        structures.append({"introduced_sites": branches} | measure(seed, pool))
    return {"fixture": number, "fixed_structure": depth_workload(number, (1, 4, 16)), "fixed_raw_depth": structures}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--large-depth", action="store_true")
    args = parser.parse_args()
    report = {"fixtures": [workload(number) for number in FIXTURES]}
    if args.large_depth:
        report["large_depth"] = {"fixture": FIXTURES[0], "fixed_structure": depth_workload(FIXTURES[0], (500, 5_000, 50_000))}
    print(json.dumps(report, indent=2))
