"""Four-way replay of frozen truth controls on paired read observations."""

from argparse import ArgumentParser
from dataclasses import replace
import json
from time import perf_counter

from scripts.fragment_context_early import EarlyContextProbe
from scripts.fragment_context_morphology_synthetic import bridge_fixture, paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_real_fastq import make_index, recruit


SEEDS = (58711, 58727, 58733, 58741)
MODES = ("columns", "constraints", "early_columns", "early_constraints")
PHASES = (("AA", "GG"), ("AG", "GA"))


def cases(number):
    source, _ = sequence_fixture(number)
    seed = paired(source, "seed", (0, 80))
    backbone = tuple(paired(source, f"regular_{i}", starts) for i, starts in enumerate(
        ((15, 85), (40, 100), (65, 135), (80, 155))))
    alternative = source[:50] + next(base for base in "ACGT" if base != source[50]) + source[51:]
    rare = (paired(alternative, "sparse_1", (12, 82)), paired(alternative, "sparse_2", (20, 90)))
    depth = (*backbone, *rare)
    yield "continuous", seed, backbone, 1, ()
    yield "sparse", seed, depth, 2, ()
    for scale in (4, 16):
        expanded = tuple(replace(row, pair_id=f"{row.pair_id}_{i:02d}") for row in depth for i in range(scale))
        yield f"sparse_{scale}x", seed, expanded, 2, ()

    original = source[:150] + "A" + source[151:450] + "A" + source[451:]
    other = original[:150] + "G" + original[151:450] + "G" + original[451:]
    seed = paired(original, "seed", (200, 280))
    observations = tuple(paired(raw, f"{name}_{i}", starts)
                         for name, raw in (("a", original), ("g", other))
                         for i, starts in enumerate(((140, 210), (145, 225), (270, 360), (295, 380))))
    links = (paired(other, "link_1", (139, 377)), paired(other, "link_2", (145, 383)))
    yield "unknown_phase", seed, observations, 2, PHASES
    yield "witnessed_phase", seed, (*observations, *links), 2, PHASES[:1]

    seed, observations = bridge_fixture(number)
    yield "joint_bridge", seed, observations, 1, ()


def replay(seed, pool, expected_paths, expected_phases):
    start = perf_counter()
    index = make_index(pool, 25, 10)
    indexed = perf_counter()
    context, _, _, state = recruit(seed, pool, index, 25, CONFIG.overlap, 1000, seed_is_observation=True)
    recruited = perf_counter()
    results = {}
    if state == "bounded":
        for mode in MODES:
            observer = None
            if mode.startswith("early_"):
                observer = EarlyContextProbe(seed, pool, {row.pair_id: i for i, row in enumerate(pool)}, CONFIG,
                                             k=25, stride=10, maximum_context=1000)
            fit = infer_occurrences(seed, context, CONFIG, seed_mate_offset=80, seed_is_observation=True,
                                    compress_allocations=True, path_state=mode.removeprefix("early_"),
                                    on_paired_frontier=observer)
            phases = tuple(phase for phase in PHASES if expected_phases and any(
                result.fit.sites == (-50, 250) and result.fit.accepts_minimum(phase)
                for result in fit.inference.explanations))
            early = observer.report(fit) if observer else None
            placed = {name for layout in fit.inference.growth.proofs for name in fit.owners[layout.molecule]}
            expected = {row.pair_id for row in pool}
            fits = {id(row.fit): row.fit for row in fit.inference.explanations}
            results[mode] = {"status": fit.inference.status, "minimum_paths": fit.inference.minimum_paths,
                             "observed_phases": phases, "missing_physical_ids": sorted(expected - placed),
                             "geometry_operations": fit.inference.growth.operations,
                             "complete_boundary_transitions": sum(row.transitions_checked for row in fits.values()),
                             "geometry_seconds": fit.recognize_seconds, "solve_seconds": fit.solve_seconds,
                             "truth_preserved": placed >= expected and fit.inference.minimum_paths == expected_paths
                             and phases == expected_phases, "early": early}
    return {"input_pairs": len(pool) + 1, "index_seconds": indexed - start, "recruit_seconds": recruited - indexed,
            "recruited_pairs": len(context), "recruit_status": state, "expected_paths": expected_paths,
            "expected_phases": expected_phases, "results": results}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--dense-coverage", action="store_true",
                        help="also verify that raw recruitment admits identical geometry at up to 200,001 pairs")
    args = parser.parse_args()
    result = {str(number): {name: replay(seed, pool, expected_paths, expected_phases)
                            for name, seed, pool, expected_paths, expected_phases in cases(number)}
              for number in SEEDS}
    if args.dense_coverage:
        seed, fragments = bridge_fixture(SEEDS[0])
        result["dense_coverage"] = {}
        for copies in (1, 500, 5_000, 50_000):
            pool = tuple(replace(row, pair_id=f"{row.pair_id}_{i:02d}") for row in fragments for i in range(copies))
            result["dense_coverage"][copies] = replay(seed, pool, 1, ())
    print(json.dumps(result, indent=2))
