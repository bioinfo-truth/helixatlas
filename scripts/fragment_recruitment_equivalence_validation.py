"""Replay PE150 exact recruitment groups with all physical members restored."""

from argparse import ArgumentParser
from dataclasses import replace
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from zlib import crc32

from scripts.fragment_context_end_to_end_synthetic import PHASES, SEEDS, cases
from scripts.fragment_context_morphology_synthetic import bridge_fixture, paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_placed_quality import audit_placed_quality
from scripts.fragment_real_fastq import GroupedRecruitment, run


def copies_of(rows, count):
    return tuple(replace(row, pair_id=f"{row.pair_id}_{index:05d}") for row in rows for index in range(count))


def measure(seed, pool, expected_paths, expected_phases=()):
    started = perf_counter()
    grouped = GroupedRecruitment(pool, 25, 10)
    indexed = perf_counter()
    context, _, ambiguous, state = grouped.recruit(seed, 38, 1000, seed_is_observation=True)
    recruited = perf_counter()
    expected_ids = {row.pair_id for row in pool}
    assert state == "bounded" and ambiguous == 0
    assert len(context) == len(expected_ids) and {row.pair_id for row in context} == expected_ids
    fit = infer_occurrences(seed, context, CONFIG, seed_mate_offset=80, seed_is_observation=True,
                            compress_allocations=True, path_state="constraints")
    assert fit.inference.status == "bounded_complete" and fit.inference.minimum_paths == expected_paths
    placements = {}
    for layout in fit.inference.growth.proofs:
        for name in fit.owners[layout.molecule]:
            placements.setdefault(name, set()).add(layout.starts)
    assert placements.keys() == expected_ids | {seed.pair_id}
    phases = tuple(phase for phase in PHASES if expected_phases and any(
        result.fit.sites == (-50, 250) and result.fit.accepts_minimum(phase) for result in fit.inference.explanations))
    assert phases == expected_phases
    structure = {str(group): [list(pair) for pair in sorted(placements[grouped.rows[member_ids[0]].pair_id])]
                 for group, member_ids in enumerate(grouped.members)}
    quality = audit_placed_quality(fit)
    return {"input_records": len(pool) + 1, "physical_ids": len(grouped.rows) + 1,
            "indexed_groups": len(grouped.representatives), "postings": sum(map(len, grouped.postings.values())),
            "recruited": len(context), "placed": len(placements), "geometry_operations": fit.inference.growth.operations,
            "minimum_paths": fit.inference.minimum_paths, "phases": phases, "group_placements": structure,
            "allele_support": quality["allele_support"], "index_seconds": indexed - started,
            "recruit_seconds": recruited - indexed, "geometry_seconds": fit.recognize_seconds,
            "solve_seconds": fit.solve_seconds}


def case_results():
    seed, rows = bridge_fixture(SEEDS[0])
    dense = {count: measure(seed, copies_of(rows, count), 1) for count in (1, 500, 5_000, 50_000)}
    stable = ("indexed_groups", "postings", "geometry_operations", "minimum_paths", "group_placements")
    assert all(all(row[key] == dense[1][key] for key in stable) for row in dense.values())
    panels = {}
    for number in SEEDS:
        outcomes = {}
        for name, seed, pool, paths, phases in cases(number):
            outcomes[name] = measure(seed, pool, paths, phases)
            if name != "sparse":
                continue
            main, rare = pool[:4], pool[4:]
            for count in (500, 5_000):
                checked = measure(seed, (*copies_of(main, count), *rare), paths)
                site, = [item for item in checked["allele_support"] if item["site"] == 50]
                assert len(site["confirmed"]) == 2
                assert any(site["fixed_physical_molecules"][base] == 2
                           and set(site["high_quality_paired_starts"][base]) == {(12, 82), (20, 90)}
                           for base in site["confirmed"])
                outcomes[f"sparse_fixed_main_{count}"] = checked
        panels[number] = outcomes
    return {"dense": dense, "panels": panels}


def _fold_name(name, calibration):
    suffix = 0
    while (crc32(f"{name}.{suffix}".encode()) % 8 == 0) != calibration:
        suffix += 1
    return f"{name}.{suffix}"


def dense_fastq(root):
    seed, fragments = bridge_fixture(SEEDS[0])
    seed = replace(seed, pair_id=_fold_name(seed.pair_id, False))
    calibration, _ = sequence_fixture(66901)
    training = tuple(paired(calibration, _fold_name(f"calibration_{offset}", True), (0, offset))
                     for offset in (27, 60, 94))
    outcomes = {}
    with TemporaryDirectory(dir=root, prefix="fragment_grouped_fastq.") as work:
        mates = tuple(Path(work) / f"r{side}.fastq.gz" for side in (1, 2))
        for count in (1, 50_000):
            def observations():
                yield from training
                yield seed
                for row in fragments:
                    for index in range(count):
                        yield replace(row, pair_id=_fold_name(f"{row.pair_id}_{index:05d}", False))

            with gzip.open(mates[0], "wt", compresslevel=1) as left, gzip.open(mates[1], "wt", compresslevel=1) as right:
                ids = set()
                for row in observations():
                    if row not in training:
                        ids.add(row.pair_id)
                    left.write(f"@{row.pair_id}/1\n{row.r1}\n+\n{row.q1}\n")
                    right.write(f"@{row.pair_id}/2\n{row.r2}\n+\n{row.q2}\n")
            result = run(*mates, max_pairs=4 * count + 4, seeds=1, seed_ids={seed.pair_id}, seed_is_observation=True,
                         path_state="constraints", group_identical_neighbors=True, audit_search_cost=True)
            report, = result["windows"]
            assert report["status"] == "bounded_complete" and report["minimum_local_paths"] == 1
            assert {name for item in report["placement_groups"] for name in item["physical_ids"]} == ids
            outcomes[count] = {"scanned_pairs": result["scanned_pairs"], "index": result["recruitment_index"],
                               "recruited": report["context"], "placed": report["physical_placed"],
                               "geometric_work": report["growth_operations"], "paths": report["minimum_local_paths"],
                               "read_seconds": result["read_seconds"], "index_seconds": result["index_seconds"],
                               "total_seconds": result["total_seconds"]}
    return outcomes


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--fastq-directory", type=Path, help="also validate the generated high-depth paired FASTQ")
    args = parser.parse_args()
    report = case_results()
    if args.fastq_directory is not None:
        report["fastq"] = dense_fastq(args.fastq_directory)
    print(json.dumps(report, indent=2))
