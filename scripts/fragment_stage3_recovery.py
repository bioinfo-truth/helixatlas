"""Resume a stalled batch as unchanged per-seed jobs with explicit operational timeouts."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
from time import perf_counter

from scripts.fragment_stage3_acceptance import read_json, write_json


def recover(stage, output, name, seconds):
    frozen = read_json(output / f"{name}.freeze.json")
    baseline = read_json(output / f"{name}.baseline.json")
    old = {row["seed"]: row for row in baseline["windows"]}
    private = output / f"{name}.recovery"
    private.mkdir()

    def one(entry):
        seed = entry["seed"]
        directory = private / seed
        directory.mkdir()
        write_json(directory / f"{name}.freeze.json", frozen | {"seeds": [entry]})
        begin = perf_counter()
        with (directory / "process.log").open("w") as log:
            try:
                completed = subprocess.run([sys.executable, "-m", "scripts.fragment_stage3_acceptance", "discover", name,
                                            str(stage), str(directory)], stdout=log, stderr=log, timeout=seconds)
                outcome = "completed" if completed.returncode == 0 else f"exit_{completed.returncode}"
            except subprocess.TimeoutExpired:
                outcome = "timeout"
        elapsed = perf_counter() - begin
        print(seed, outcome, round(elapsed, 2), flush=True)
        if outcome == "completed":
            report = read_json(directory / f"{name}.discovery.json")
            return report["windows"][0], report, {"seed": seed, "outcome": outcome, "elapsed_seconds": elapsed}
        record = {"seed": seed, "stratum": entry["stratum"], "seed_insert": old[seed]["seed_insert"],
                  "status": "operational_unfinished", "rooted_placement_status": "operational_unfinished",
                  "resource_stage": "isolated_window_" + outcome, "min_paths": None,
                  "graph_seconds": 0, "index_seconds": 0, "index_bytes": 0, "search_seconds": 0,
                  "verification_seconds": 0, "geometry_seconds": 0, "path_solve_seconds": 0,
                  "minimum_language_summaries": [], "candidates": [], "supported": [], "additional_locations": [],
                  "allele_support": [], "operational_elapsed_seconds": elapsed}
        return record, None, {"seed": seed, "outcome": outcome, "elapsed_seconds": elapsed}

    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(one, sorted(frozen["seeds"], key=lambda item: item["ordinal"])))
    example = next((report for _, report, _ in results if report is not None), None)
    if example is None:
        raise ValueError("all isolated replays failed without producing a result")
    write_json(output / f"{name}.recovered_discovery.json", {"run": name, "source": frozen,
                 "geometry": example["geometry"], "scanned_pairs": example["scanned_pairs"], "read_seconds": example["read_seconds"],
                 "windows": [row for row, _, _ in results],
                 "operational_retry": {"isolated_timeout_seconds": seconds, "elapsed_by_seed": [note for _, _, note in results]}})


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stage", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("run")
    parser.add_argument("--seconds", type=int, required=True)
    args = parser.parse_args()
    recover(args.stage, args.output, args.run, args.seconds)
