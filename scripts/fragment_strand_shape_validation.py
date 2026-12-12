"""Frozen PE150 shape-first controls and revealed wave2 replay."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import replace
from itertools import product
from pathlib import Path
from random import Random
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_adapter_qc_validation import record_alignment_input
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_real_fastq import seed_offset
from scripts.fragment_stage3_acceptance import read_json, score_options, sha, write_json
from scripts.fragment_stage3_branch_validation import load_ready
from scripts.fragment_strand_shape import Corridor, discover, minimum_covers, window_groups


CASES = ("fresh_52_replicate", "fresh_53_replicate")
GOOD = {"correct", "truth_retained_in_alternatives"}


def fixture(arms, *, linked=False, copies=1, core_length=164, groups=32, extra_links=0):
    rng = Random(7405)
    dna = lambda n: "".join(rng.choices("ACGT", k=n))
    core = dna(core_length)
    prefix = 250
    genomes = [dna(prefix - 1) + base + core + base + dna(249) for base in "ACGT"[:arms]]
    rows = []
    for i in range(groups):
        arm = i % arms
        # Stagger the starts on both sides of the shared interval.
        delta = i // (2 * arms)
        start = prefix + delta if i // arms % 2 == 0 else prefix + core_length - 216 - delta
        if linked and i < arms + extra_links:
            start = prefix - 20 - i
        first, second = genomes[arm][start:start + 150], genomes[arm][start + 66:start + 216]
        for copy in range(copies):
            rows.append(PairObservation(f"sim-{i}-{copy}", first, reverse_complement(second)))
    return rows[0], rows, core


def run_fixture(seed, rows):
    config = GrowthConfig(overlap=38, minimum_insert=216, maximum_insert=216)
    patches, group_count = window_groups({seed.pair_id: (seed.r1, seed.r2)}, rows, 38)
    return discover(seed, patches[seed.pair_id], config, seed_offset(seed, 38)), group_count


def oracle():
    rng = Random(1908)
    checks = 0
    for n, m in product((2, 3), repeat=2):
        corridor = Corridor("core", tuple("ACG"[:n]), tuple("ACT"[:m]))
        routes = list(product(corridor.incoming, corridor.outgoing))
        for _ in range(16):
            evidence = [rng.sample(routes, rng.randint(1, 3)) for _ in range(rng.randrange(5))]
            possible = []
            for mask in range(1 << len(routes)):
                options = {route for i, route in enumerate(routes) if mask >> i & 1}
                if ({a for a, b in options} == set(corridor.incoming)
                        and {b for a, b in options} == set(corridor.outgoing)
                        and all(options.intersection(group) for group in evidence)):
                    possible.append(frozenset(options))
            smallest = min(map(len, possible))
            exact = {s for s in possible if len(s) == smallest}
            fit = minimum_covers(corridor, evidence)
            assert {frozenset(s) for s in fit["covers"]} == exact
            checks += 1
    assert minimum_covers(corridor, [], budget=1)["status"] == "resource_unresolved"
    return checks


def synthetic():
    report = {}
    for n, linked, copies, length in ((2, False, 1, 164), (2, True, 1, 164), (2, True, 32, 164),
                                       (3, False, 1, 164), (4, False, 1, 164), (2, True, 1, 82)):
        seed, rows, core = fixture(n, linked=linked, copies=copies, core_length=length)
        result, index = run_fixture(seed, rows)
        junction, = [row for row in result["junctions"] if row["core"] == core]
        fit = junction["route_family"]
        observed = {frozenset(s) for s in fit["covers"]}
        assert len(observed) == (1 if linked else {2: 2, 3: 6, 4: 24}[n])
        assert frozenset((base, base) for base in "ACGT"[:n]) in observed
        modes = Counter(t[5] for item in junction["observations"] for t in item["traces"])
        if linked:
            assert modes["mate_link" if length > 150 else "read_span"] > 0
        report[n, linked, copies, length] = {"input": len(rows), "indexed_groups": index, **result["work"],
                                             "minimum_families": len(observed), "evidence_modes": modes}
        if n == 2 and linked and copies == 1 and length == 164:
            repeat, _ = run_fixture(seed, list(reversed(rows)) + [rows[0]])
            assert result == repeat
            swapped = [replace(row, r1=row.r2, r2=row.r1) for row in rows]
            reverse, _ = run_fixture(swapped[0], swapped)
            rev, = [item for item in reverse["junctions"] if item["core"] == reverse_complement(core)]
            assert {frozenset((reverse_complement(b), reverse_complement(a)) for a, b in routes)
                    for routes in observed} == {frozenset(s) for s in rev["route_family"]["covers"]}
    shallow, deep = (report[2, True, c, 164] for c in (1, 32))
    for metric in ("states", "sequence_groups", "group_base_visits", "grouped_trace_checks", "route_checks"):
        assert shallow[metric] == deep[metric]
    seed, rows, _ = fixture(2, linked=True)
    one_arm, _ = run_fixture(seed, rows[::2])
    assert one_arm["work"]["corridors"] == 0
    return {"exhaustive_cases": oracle(), "panels": {str(k): v for k, v in report.items()},
            "one_arm": one_arm["work"], "input_order_duplicate_id_and_strand": "pass"}


def extra_controls():
    seed, rows, core = fixture(2, linked=True, extra_links=1)
    result, _ = run_fixture(seed, rows)
    child = rows[2].pair_id
    assert result["placements"] == {child: [((-2, 64), False)]}
    swap_query = list(rows)
    swap_query[2] = replace(rows[2], r1=rows[2].r2, r2=rows[2].r1)
    reverse, _ = run_fixture(seed, swap_query)
    assert reverse["placements"] == {child: [((-2, 64), True)]}
    # One rare, independently extending physical fragment against abundant same-route coverage.
    rare = [row for i, row in enumerate(rows) if i % 2 == 0 or i == 1]
    sparse, _ = run_fixture(seed, rare)
    junction, = [row for row in sparse["junctions"] if row["core"] == core]
    assert len(junction["route_family"]["covers"]) == 1
    assert set(map(tuple, junction["route_family"]["covers"][0])) == {("A", "A"), ("C", "C")}
    scaled = []
    for copies in (1, 6250):
        seed, rows, _ = fixture(2, linked=True, copies=copies)
        start = perf_counter()
        patches, count = window_groups({seed.pair_id: (seed.r1, seed.r2)}, rows, 38)
        indexed = perf_counter()
        found = discover(seed, patches[seed.pair_id], GrowthConfig(minimum_insert=216, maximum_insert=216),
                         seed_offset(seed, 38))
        scaled.append({"molecules": len(rows), "groups": count, **found["work"], "index_seconds": indexed-start,
                       "shape_trace_and_identity_output_seconds": perf_counter()-indexed})
    for key in ("states", "group_base_visits", "grouped_trace_checks", "route_checks"):
        assert scaled[0][key] == scaled[1][key]

    staggered = []
    for group_count in (32, 96, 192):
        seed, rows, _ = fixture(2, linked=True, groups=group_count)
        found, count = run_fixture(seed, rows)
        staggered.append({"molecules": len(rows), "groups": count, **found["work"]})
    assert all(value["corridors"] == 1 and value["route_checks"] == 6 for value in staggered)
    return {"exact_plus": result["placements"], "exact_reversed": reverse["placements"],
            "rare_arm_molecules": 1, "sparse_family": junction["route_family"], "fixed_starts": scaled,
            "diverse_starts": staggered}


def coverage(wave, output, case):
    baseline = {w["seed"]: w["scored_placements"]["supported"]
                for w in read_json(wave / f"{case}.score.json")["windows"]}
    scored = {w["seed"]: w["matches"] for w in read_json(output / f"{case}.score.json")["windows"]}
    result = Counter()
    for w in read_json(output / f"{case}.shape.json")["windows"]:
        seed = w["seed"]
        full = []
        for junction in w["junctions"]:
            patterns = {name: {(t[0], t[1]) for t in item["traces"] if t[0] and t[1]}
                        for item in junction["observations"] for name in item["ids"]}
            full.append(patterns)
        for name, record in baseline[seed].items():
            if record["status"] not in GOOD:
                continue
            if scored[seed].get(name, {}).get("status") in GOOD:
                label = "recovered"
            elif not full:
                label = "window_without_two_sided_junction"
            elif name not in w["patch_ids"]:
                label = "outside_seed_word_patch"
            elif not any(name in patterns and seed in patterns for patterns in full):
                label = "no_common_recognized_junction"
            elif any(patterns.get(name, set()) & patterns.get(seed, set()) for patterns in full):
                label = "shared_route_without_recovered_coordinates"
            elif any(patterns.get(name) and patterns.get(seed) for patterns in full):
                label = "distinct_observed_routes"
            else:
                label = "incomplete_two_sided_trace"
            result[label] += 1
    return result


def real(stage, wave, output, case):
    lock = read_json(wave / f"{case}.clean_freeze.json")
    files = [Path(f) for f in lock["files"]]
    assert all(sha(f) == lock["file_sha256"][str(f)] for f in files)
    config = GrowthConfig(**lock["geometry"])
    started = perf_counter()
    rows = load_ready(files)
    targets = {r["seed"] for r in lock["seeds"]}
    seeds = {r.pair_id: r for r in rows if r.pair_id in targets}
    assert seeds.keys() == targets
    loaded = perf_counter()
    patches, groups = window_groups({key: (r.r1, r.r2) for key, r in seeds.items()}, rows, 38)
    indexed = perf_counter()
    windows = [discover(seed, patches[name], config, seed_offset(seed, 38)) for name, seed in sorted(seeds.items())]
    write_json(output / f"{case}.shape.json", {"input_lock_sha256": sha(wave / f"{case}.clean_freeze.json"),
               "physical_input": len(rows), "indexed_groups": groups, "load_seconds": loaded-started,
               "index_seconds": indexed-loaded, "shape_and_trace_seconds": perf_counter()-indexed, "windows": windows})


def score(stage, wave, output, case, *, compare_prior=True):
    sys.path.insert(0, str(stage / "metadata"))
    from mock_reference_calibration import mapped_pairs, panel_selection, read_panel

    lock = read_json(wave / f"{case}.clean_freeze.json")
    path = output / f"{case}.shape.json"
    result = read_json(path)
    baseline = {w["seed"]: w for w in read_json(wave / f"{case}.score.json")["windows"]} if compare_prior else {}
    targets = {w["seed"] for w in result["windows"]} | {p for w in result["windows"] for p in w["placements"]}
    with TemporaryDirectory(dir=output) as directory:
        work = Path(directory)
        mates = record_alignment_input(tuple(map(Path, lock["files"])), work, targets)
        amounts, files = panel_selection(lock["run"])
        read_panel(work / "panel.fa", amounts, **files)
        positions = {name: (a, b, length) for name, a, b, length in mapped_pairs(work / "panel.fa", mates, 4)}
    summaries = []
    for w in result["windows"]:
        options = {p: {(tuple(starts), swapped) for starts, swapped in choices} for p, choices in w["placements"].items()}
        calls, _ = score_options(options, positions, w)
        prior = baseline[w["seed"]]["scored_placements"]["supported"] if compare_prior else {}
        good = {p for p, value in prior.items() if value["status"] in GOOD}
        summaries.append({"seed": w["seed"], "work": w["work"], "prior_correct": len(good),
                          "recovered": sum(calls.get(p, {}).get("status") in GOOD for p in good),
                          "matches": calls, "status_counts": dict(Counter(row["status"] for row in calls.values()))})
    write_json(output / f"{case}.score.json", {"discovery_sha256": sha(path), "windows": summaries})


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=("synthetic", "extra", "discover", "score", "coverage"))
    p.add_argument("output", type=Path)
    p.add_argument("--stage", type=Path)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.mode == "synthetic":
        write_json(args.output / "synthetic.json", synthetic())
        return
    if args.mode == "extra":
        write_json(args.output / "extra_controls.json", extra_controls())
        return
    if not args.stage:
        p.error("--stage is required for the real replay")
    wave = args.stage / "validation/fragment_stage3_branch_acceptance/wave2"
    if args.mode == "coverage":
        write_json(args.output / "coverage.json", {case: coverage(wave, args.output, case) for case in CASES})
        return
    for case in CASES:
        (real if args.mode == "discover" else score)(args.stage, wave, args.output, case)


if __name__ == "__main__":
    main()
