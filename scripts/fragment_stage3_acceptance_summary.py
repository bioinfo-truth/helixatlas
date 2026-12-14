"""Summarize the frozen stage 3 rubric without rerunning discovery or mapping."""

from collections import Counter
import json
from pathlib import Path
import sys

from scripts.fragment_stage3_acceptance import RUNS, read_json, sha


GOOD = {"correct", "truth_retained_in_alternatives"}
DISCORDANT = {"different_coordinate", "different_direction"}


def summarize(output):
    controls = read_json(output / "BL020.regression.json")
    bl_pass = all(sum(case["context_supported"] for case in row["known_cases"].values()) == 11
                  and sum(case["candidate_retained"] for case in row["known_cases"].values()) == 11
                  for row in controls["bl020"].values())
    per_run = {}
    for name in RUNS:
        source = output / f"{name}.discovery.json"
        scored = read_json(output / f"{name}.score.json")
        if sha(source) != scored["input_discovery_sha256"]:
            raise ValueError(f"scored input no longer matches the frozen discovery for {name}")
        discovery = read_json(source)
        window_sources = {row["seed"]: row for row in discovery["windows"]}
        windows = scored["windows"]
        if len(windows) != 12 or {row["seed"] for row in windows} != set(window_sources):
            raise ValueError(f"frozen windows were not scored exactly once for {name}")
        totals = {variant: sum((Counter(row["score"][variant]) for row in windows), Counter())
                  for variant in ("baseline", "candidates", "supported", "additional_locations")}
        old_lost = [(row["seed"], tag, tag in row["old_correct_not_proposed"])
                    for row in windows for tag in row["old_correct_unsupported"]]
        disqualified = [(row["seed"], tag, detail["status"])
                        for row in windows for tag, detail in row["scored_placements"]["supported"].items()
                        if detail["status"] in DISCORDANT and len(detail["alternatives"]) == 1]
        challenges = [row["seed"] for row in windows if row["stratum"] in ("repeat", "one_end")
                      and any(detail["status"] in DISCORDANT | {"truth_retained_in_alternatives"}
                              for detail in row["scored_placements"]["candidates"].values())]
        branches = [(row["seed"], row["branch_sites_with_two_independent_starts_per_allele"])
                    for row in windows if row["branch_sites_with_two_independent_starts_per_allele"]
                    and (window_sources[row["seed"]]["min_paths"] or 0) >= 2]
        per_run[name] = {"windows": len(windows), "seed_reference_scored": sum(row["seed_reference_scored"] for row in windows),
                         "status": dict(Counter(row["status"] for row in windows)), "baseline_status": dict(Counter(row["baseline_status"] for row in windows)),
                         "total_scores": {mode: dict(tally) for mode, tally in totals.items()},
                         "old_correct_retained": sum(row["old_correct_stays"] for row in windows),
                         "old_correct_unsupported": old_lost, "definite_discordances": disqualified,
                         "repeat_or_misattachment_challenges": challenges, "read_supported_branches": branches,
                         "max_index_bytes": max(row["index_bytes"] for row in discovery["windows"]),
                         "read_seconds": discovery["read_seconds"],
                         "stage_seconds": {field: sum(row[field] for row in discovery["windows"]) for field in
                                           ("graph_seconds", "index_seconds", "search_seconds", "verification_seconds",
                                            "geometry_seconds", "path_solve_seconds")}}
    fresh = [per_run[name] for name in RUNS[1:]]
    checks = {
        "all_frozen_windows_returned": all(not row["status"].get("operational_unfinished") for row in per_run.values()),
        "BL020_regression": bl_pass,
        "synthetic_repeat_phase_sparse_controls": len(controls["phases"]) == len(controls["sparse_branches"]) == 4
        and bool(controls["decoy"]["short_seed_contact_remains_provisional"]) and len(controls["repeat"]) == 2,
        "baseline_correct_placements_retained": all(not row["old_correct_unsupported"] for row in per_run.values()),
        "no_definite_comparable_discordance": all(not row["definite_discordances"] for row in per_run.values()),
        "each_fresh_library_has_independent_nonseed_truth": all(
            any(row["total_scores"]["supported"].get(status, 0) for status in GOOD) for row in fresh),
        "fresh_repeat_or_misattachment_challenge_exercised": any(row["repeat_or_misattachment_challenges"] for row in fresh),
        "fresh_two_independent_starts_branch_exercised": any(row["read_supported_branches"] for row in fresh),
    }
    return {"verdict": "pass" if all(checks.values()) else "not_qualified", "checks": checks, "runs": per_run}


if __name__ == "__main__":
    print(json.dumps(summarize(Path(sys.argv[1])), indent=2))
