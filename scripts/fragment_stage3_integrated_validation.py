"""Run the frozen integrated PE150 local qualification on archived reads."""

from argparse import ArgumentParser
from dataclasses import replace
from itertools import islice
from pathlib import Path
import signal
from time import perf_counter
from zlib import crc32

from scripts.fragment_adapter_qc import clean_pe150
from scripts.fragment_adapter_qc_validation import WindowTimedOut, alarm_expired
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_real_fastq import fastq_pairs
from scripts.fragment_stage3_acceptance import DEPTH, calibrated, files, pool_and_geometry, prepare_slice, read_json, sha, write_json
from scripts.fragment_stage3_branch_validation import NEW, WINDOW_SECONDS, choose_material, freeze_clean, load_ready
from scripts.fragment_trunk_links import trunk_patches


def prepare(stage, output, case, start):
    name = NEW[case]
    paths = prepare_slice(stage, output, name, start=start)
    write_json(output / f"{name}.freeze.json", {"run": name, "input_pairs": DEPTH, "skip_pairs": start,
               "files": list(map(str, paths)), "input_identity": {str(p): sha(p) for p in paths}})
    clean_pe150(paths, output / f"{name}_fresh_qc", cutadapt=str(stage / "tools/cutadapt-5.2/bin/cutadapt"))
    freeze_clean(stage, output, case)


def discover_case(stage, output, case, material, seed_list=None):
    from scripts.fragment_integrated_local import integrated_window
    freeze, paths = choose_material(stage, material, case)
    config = GrowthConfig(**freeze["geometry"])
    begin = perf_counter()
    if case == "inStrain_branch_raw":
        rows = [r for _, r in pool_and_geometry(paths, calibrated(stage, freeze["run"]))[0]]
    else:
        rows = load_ready(paths)
    loaded = perf_counter()
    wanted = {s["seed"]: s["stratum"] for s in freeze["seeds"]}
    if seed_list is not None:
        wanted = {name: "frozen_regression" for name in read_json(seed_list)[case]}
    by_id = {r.pair_id: r for r in rows}
    seeds = {name: (by_id[name].r1, by_id[name].r2) for name in wanted if name in by_id}
    first, patches, _ = trunk_patches(seeds, rows)
    indexed = perf_counter()
    windows = []
    handler = signal.signal(signal.SIGALRM, alarm_expired)
    try:
        for name, stratum in sorted(wanted.items()):
            record = {"seed": name, "stratum": stratum, "status": "seed_outside_clean_pe150", "supported": [], "candidates": []}
            if name in seeds:
                signal.setitimer(signal.ITIMER_REAL, WINDOW_SECONDS)
                try:
                    record.update(integrated_window(by_id[name], first[name], patches[name], by_id, config))
                except WindowTimedOut:
                    record.update(status="operational_unfinished")
                finally:
                    signal.setitimer(signal.ITIMER_REAL, 0)
            windows.append(record)
            print(case, name, record["status"], record.get("minimum_paths"), len(record["supported"]), flush=True)
    finally:
        signal.signal(signal.SIGALRM, handler)
    write_json(output / f"{case}.discovery.json", {"case": case, "run": freeze["run"], "files": list(map(str, paths)),
               "windows": windows, "geometry": freeze["geometry"], "raw_read_seconds": loaded-begin,
               "batch_patch_seconds": indexed-loaded})


def bl020(stage, output):
    from scripts.fragment_context_morphology_validation import CONFIG
    from scripts.fragment_integrated_local import integrated_window
    name = "SRR37693802"
    pair_files = files(stage / "reads/sra_mirror" / name, name)
    config = replace(CONFIG, minimum_start=-350, maximum_start=400, minimum_insert=150, maximum_insert=446)
    results, discoveries = {}, {}
    for depth in (180000, 360000):
        rows = [r for r in islice(fastq_pairs(*pair_files), depth) if len(r.r1) == len(r.r2) == 150 and
                crc32(r.pair_id.encode()) % 8 and not set(r.r1+r.r2)-set("ACGT")]
        by_id = {r.pair_id: r for r in rows}
        seed = by_id[name + ".80"]
        first, patches, _ = trunk_patches({seed.pair_id: (seed.r1, seed.r2)}, rows)
        discoveries[depth] = integrated_window(seed, first[seed.pair_id], patches[seed.pair_id], by_id, config)
    write_json(output / "BL020.discovery.json", discoveries)
    from scripts.fragment_stage3_acceptance import options
    for depth, row in discoveries.items():
        previous = read_json(stage / "validation" / f"fragment_pair_frontier_bl020_{depth}.json")
        known = previous["bl020"][str(depth)]["modes"]["contiguous"]["known_cases"]
        supported, proposed = (options(row[k]) for k in ("supported", "candidates"))
        checks = {}
        for tag, old in known.items():
            truth = (tuple(old["reference"]["starts"]), old["reference"]["reversed"])
            checks[tag] = {"reference": old["reference"], "context_supported": truth in supported.get(tag, ()),
                           "candidate_retained": bool(proposed.get(tag)), "options": sorted(supported.get(tag, ()))}
        results[depth] = {"status": row["status"], "known_cases": checks}
    write_json(output / "BL020.regression.json", {"bl020": results})


if __name__ == "__main__":
    from scripts.fragment_stage3_branch_validation import score
    p = ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("prepare", "discover", "score", "bl020"))
    p.add_argument("stage", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--case")
    p.add_argument("--start", type=int)
    p.add_argument("--material", type=Path)
    p.add_argument("--seed-list", type=Path, help="replay an existing development seed list")
    a = p.parse_args()
    if a.action == "prepare":
        prepare(a.stage, a.output, a.case, a.start)
    elif a.action == "discover":
        discover_case(a.stage, a.output, a.case, a.material or a.output, a.seed_list)
    elif a.action == "score":
        score(a.stage, a.output, a.case)
    else:
        bl020(a.stage, a.output)
