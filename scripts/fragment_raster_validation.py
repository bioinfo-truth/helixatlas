"""Replay fixed-grid shape controls and the archived BL020 seed."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import asdict, replace
from itertools import chain, islice
import json
from pathlib import Path
from time import perf_counter
from zlib import crc32

from scripts.fragment_context_end_to_end_synthetic import PHASES, SEEDS, cases
from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_multi_seed import _swap
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_raster import BASE, FragmentRaster, Projection
from scripts.fragment_real_fastq import fastq_pairs, reference_validation, seed_offset
from scripts.fragment_trajectory_validation import exact_minimum_audit


def summarize(raster):
    started = perf_counter()
    shape = raster.recognize()
    recognized = perf_counter()
    audits = raster.audit(shape)
    result = {
        "input_fragments": len(raster.rows), "distinct_paired_sequences": len(raster.members),
        "shape": asdict(shape), "recognition_seconds": recognized - started,
        "audit_selection_seconds": perf_counter() - recognized,
        "evidence": {label: {"sequence_groups": len(groups), "fragments": sum(map(len, groups))}
                     for label, groups in audits.items()},
    }
    return result, audits


def measure(seed, rows, config=CONFIG):
    start = perf_counter()
    raster = FragmentRaster(seed, seed_offset(seed, config.overlap), config)
    painted = raster.add(rows)
    elapsed = perf_counter() - start
    result, audits = summarize(raster)
    result.update(painted, input_and_raster_seconds=elapsed)
    return result, raster, audits


def mutation(raw, position):
    return raw[:position] + next(base for base in "ACGT" if base != raw[position]) + raw[position + 1:]


def quality_serial(number):
    digits = []
    for _ in range(6):
        number, digit = divmod(number, 8)
        digits.append(chr(68 + digit))
    return "".join(digits)


def fixed_structure(number, sizes):
    raw, _ = sequence_fixture(number)
    seed = paired(raw, "seed", (90, 170))
    variant = mutation(raw, 200)
    common = tuple(paired(raw, f"major_{start}", (start, start + 70)) for start in range(60, 146))
    rare = (paired(variant, "rare_1", (97, 167)), paired(variant, "rare_2", (113, 183)))
    results = {}
    baseline = None
    for depth in sizes:
        expanded = (replace(common[i % len(common)], pair_id=f"main_{i}",
                            q1=quality_serial(i) + "D" * 144) for i in range(depth - 3))
        result, raster, audits = measure(seed, chain(expanded, rare))
        assert not audits["unprojected"] and not audits["ambiguous"]
        assert result["shape"]["conflicts"] == (110,)
        assert raster.base[(110 - raster.origin) * 4 + BASE[variant[200]]] == 2
        assert tuple(raster.placements[row.r1, row.r2][0].starts for row in rare) == ((7, 77), (23, 93))
        stable = (result["shape"], result["evidence"]["conflict"]["sequence_groups"])
        baseline = stable if baseline is None else baseline
        assert stable == baseline
        result["distinct_sequence_quality_groups"] = depth - 1
        result["rare_support_fragments"] = 2
        results[depth] = result
    return results


def fixed_depth(number):
    raw, _ = sequence_fixture(number)
    seed = paired(raw, "seed", (90, 170))
    starts = (114, 123, 142, 151, 178, 189)
    sites = (150, 225, 310)
    variants = tuple(mutation(raw, site) for site in sites)
    results = {}
    for count in (0, 1, 3):
        rows = tuple(paired(variants[i // 2] if i // 2 < count else raw, f"pair_{i}", (start, start + 70))
                     for i, start in enumerate(starts))
        # The last site's alternate is covered by the right arms of the last two pairs.
        result, _, _ = measure(seed, rows)
        assert result["shape"]["conflicts"] == tuple(site - 90 for site in sites[:count])
        assert len(result["shape"]["split_sites"]) == len(result["shape"]["merge_sites"]) == count
        results[count] = result
    return results


def phase_controls(number):
    raw, _ = sequence_fixture(number)
    background = tuple(paired(raw, f"background_{i}", starts)
                       for i, starts in enumerate(((201, 269), (211, 279), (223, 297))))
    results = {}
    for name, seed, rows, expected_paths, expected_phases in cases(number):
        if not expected_phases:
            continue
        rows = (*rows, *background)
        result, raster, audits = measure(seed, rows)
        assert result["shape"]["conflicts"] == (-50, 250)
        assert not audits["ambiguous"] and not audits["unprojected"]
        audited_ids = {name for group in audits["conflict"] for name in group}
        audited_rows = tuple(row for row in raster.rows.values() if row.pair_id in audited_ids)
        assert len(audited_rows) == len(rows) - len(background)
        languages = []
        for observations in (rows, audited_rows):
            fit = infer_occurrences(seed, observations, CONFIG, compress_allocations=True,
                                    seed_mate_offset=80, seed_is_observation=True, path_state="constraints")
            assert fit.inference.status == "bounded_complete"
            exact_minimum_audit(fit.inference)
            phases = tuple(phase for phase in PHASES if fit.inference.accepts_minimum(phase))
            languages.append((fit.inference.minimum_paths, phases))
        assert languages == [(expected_paths, expected_phases)] * 2
        result["enumerated_minimum_paths"], result["enumerated_phases"] = languages[0]
        result["checked_raw_fragments"] = len(audited_rows)
        results[name] = result
    return results


def repeat_control():
    template, _ = sequence_fixture(SEEDS[0])
    repeat = template[:40] * 12
    seed = paired(repeat, "seed", (0, 80))
    row = paired(repeat, "repeat", (40, 120))
    config = replace(CONFIG, minimum_start=0, maximum_start=120, allowed_inserts=(230,))
    raster = FragmentRaster(seed, 80, config)
    raster.add((row, row))
    shape = raster.recognize()
    options = raster.placements[row.r1, row.r2]
    assert options == (Projection((0, 80)), Projection((40, 120)))
    assert raster.audit(shape)["ambiguous"] == [[row.pair_id]]
    assert sum(raster.geometry) == 1
    return {"placement_options": [asdict(option) for option in options], "physical_fragments": len(raster.rows) - 1,
            "conflicts": shape.conflicts}


def compare_reference(raster, baseline):
    checked = Counter()
    placements = {}
    for name, (reference, prior_correct, swapped) in baseline.items():
        row = raster.rows[name]
        candidates = raster.placements[row.r1, row.r2]
        bucket = "correct_in_baseline" if prior_correct else "misplaced_in_baseline"
        truth = Projection(reference, swapped)
        if not candidates:
            outcome = "unprojected"
        elif truth not in candidates:
            outcome = "different_starts"
        else:
            outcome = "unique_reference_starts" if len(candidates) == 1 else "alternative_includes_reference"
        checked[bucket, outcome] += 1
        placements[name] = {"reference": asdict(truth), "projected": [asdict(item) for item in candidates],
                            "baseline_class": bucket, "outcome": outcome}
    comparison = {"-".join(key): value for key, value in sorted(checked.items())}
    return {"previously_scored_positions": comparison, "placement_checks": placements}


def independently_score_projections(raster, seed, mapper):
    root = mapper(seed)
    if root is None:
        raise ValueError("the BL020 reference did not uniquely place the seed")
    counts = Counter()
    for pair, members in raster.members.items():
        options = raster.placements[pair]
        if not options:
            continue
        row = raster.rows[members[0]]
        locations = {rev: mapper(_swap(row) if rev else row) for rev in {option.reversed for option in options}}
        comparable = tuple(Projection((loc[1] - root[1], loc[2] - root[1]), rev)
                           for rev, loc in locations.items() if loc is not None and loc[0] == root[0])
        if set(options).intersection(comparable):
            status = "unique_reference_starts" if len(options) == 1 else "alternative_includes_reference"
        elif comparable:
            status = "different_starts"
        else:
            status = "different_strand" if any(locations.values()) else "exact_reference_unresolved"
        counts[status] += len(members)
    return dict(sorted(counts.items()))


def replay_bl020(stage):
    run = "SRR37693802"
    seed_id = run + ".80"
    reads = stage / "reads" / "sra_mirror" / run
    baseline_file = stage / "validation" / (run + ".grouped_recruitment_180000_grouped.json")
    separate = json.loads(baseline_file.read_text())["windows"][0]
    baseline = {name: (tuple(group["reference_starts"]), group["reference_starts"] in group["locally_proved_starts"],
                       name in group["mate_order_swapped_ids"])
                for group in separate["placement_groups"] if "reference_starts" in group for name in group["physical_ids"]}
    config = replace(CONFIG, minimum_start=-350, maximum_start=400, minimum_insert=150, maximum_insert=446)
    mapper, _, _ = reference_validation(stage / "reference" / "JBWDMS010000001.1.fna", ())
    output = {}
    for depth in (180_000, 360_000):
        started = perf_counter()
        pool = [row for row in islice(fastq_pairs(reads / f"{run}_1.fastq.gz", reads / f"{run}_2.fastq.gz"), depth)
                if len(row.r1) == len(row.r2) == 150 and not set(row.r1 + row.r2) - BASE.keys()
                and crc32(row.pair_id.encode()) % 8 != 0]
        read_seconds = perf_counter() - started
        seed, = (row for row in pool if row.pair_id == seed_id)
        result, raster, _ = measure(seed, pool, config)
        result.update(compare_reference(raster, baseline), read_seconds=read_seconds,
                      all_projected_exact_reference=independently_score_projections(raster, seed, mapper))
        started = perf_counter()
        anchored_positions = raster.expand_once()
        expansion_seconds = perf_counter() - started
        extended, _ = summarize(raster)
        extended.update(compare_reference(raster, baseline), expansion_seconds=expansion_seconds,
                        anchored_positions=anchored_positions,
                        all_projected_exact_reference=independently_score_projections(raster, seed, mapper))
        output[depth] = result | {"exploratory_layer": extended}
    return output


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--large", action="store_true", help="include the 200,001-fragment controls")
    parser.add_argument("--bl020-stage", type=Path, help="replay archived BL020 data from this directory")
    args = parser.parse_args()
    sizes = (89, 2_001, 20_001, 200_001) if args.large else (89, 2_001)
    report = {"fixed_structure": fixed_structure(SEEDS[0], sizes),
              "fixed_depth": {number: fixed_depth(number) for number in SEEDS},
              "phase_controls": {number: phase_controls(number) for number in SEEDS},
              "repeat_control": repeat_control()}
    if args.bl020_stage is not None:
        report["bl020"] = replay_bl020(args.bl020_stage)
    print(json.dumps(report, indent=2))
