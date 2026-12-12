"""Replay the frozen wave2 PE150 slices with single-end trunk extension."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import perf_counter

from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_stage3_acceptance import read_json, sha, write_json
from scripts.fragment_stage3_branch_validation import load_ready
from scripts.fragment_strand_shape_validation import CASES, score
from scripts.fragment_trunk_links import discover, trunk_patches, verify_registered


def replay(wave, output, case, additional=False):
    lockfile = wave / f"{case}.clean_freeze.json"
    lock = read_json(lockfile)
    paths = [Path(f) for f in lock["files"]]
    if any(sha(f) != lock["file_sha256"][str(f)] for f in paths):
        raise ValueError("frozen FASTQ digest changed")
    rows = load_ready(paths)
    wanted = {item["seed"] for item in lock["seeds"]}
    if additional:
        pool = {row["seed"] for row in lock["raw_screening"]} - wanted
        wanted = set(sorted(pool, key=lambda name: sha256(("trunk-link-replay-v2/" + name).encode()).digest())[:12])
    roots = {r.pair_id: r for r in rows if r.pair_id in wanted}
    if roots.keys() != wanted:
        raise ValueError("missing frozen seed")
    started = perf_counter()
    first, patches, count = trunk_patches({name: (r.r1, r.r2) for name, r in roots.items()}, rows)
    by_name = {r.pair_id: r for r in rows}
    indexed = perf_counter()
    windows = []
    for name in sorted(roots):
        w = discover(roots[name], first[name], patches[name], GrowthConfig(**lock["geometry"]))
        verify_registered(roots[name], GrowthConfig(**lock["geometry"]), w, by_name)
        windows.append(w)
        print(name, w["status"], len(first[name]), len(patches[name]), len(w["placements"]), flush=True)
    write_json(output / f"{case}.shape.json", {"windows": windows, "input_sha256": sha(lockfile),
               "physical_input": len(rows), "indexed_groups": count, "geometry": lock["geometry"],
               "patch_seconds": indexed-started, "recognition_seconds": perf_counter()-indexed})


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("discover", "score"))
    parser.add_argument("stage", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--additional", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    wave = args.stage / "validation/fragment_stage3_branch_acceptance/wave2"
    for case in CASES:
        if args.mode == "discover":
            replay(wave, args.output, case, args.additional)
        else:
            score(args.stage, wave, args.output, case, compare_prior=not args.additional)
