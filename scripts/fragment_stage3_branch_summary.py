"""Apply the frozen stage 3 local qualification checks to branch replay results."""

from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path

from scripts.fragment_stage3_acceptance import read_json, sha
from scripts.fragment_stage3_branch_validation import NEW, OLD


def case_summary(directory, case):
    source = directory / f"{case}.discovery.json"
    scored = read_json(directory / f"{case}.score.json")
    if sha(source) != scored["source_sha256"]:
        raise ValueError(f"reference score linked to a different discovery for {case}")
    score = scored["windows"]
    if len(score) != 12:
        raise ValueError(f"{case} does not contain all frozen windows")
    discovered = {row["seed"]: row for row in read_json(source)["windows"]}
    if {row["seed"] for row in score} != discovered.keys():
        raise ValueError(f"window identity changed in {case}")
    statuses = Counter(row["status"] for row in score)
    truth = sum((Counter(row["score"]["supported"]) for row in score), Counter())
    complete_branches = [row["seed"] for row in score if row["status"] == "bounded_complete"
                         and row["branch_sites"] and (row["minimum_paths"] or 0) >= 2]
    return {"run": scored["run"], "window_status": dict(statuses), "exact_scores": dict(truth),
            "old_known": sum(row["old_known"] for row in score), "old_retained": sum(row["old_retained"] for row in score),
            "wrong_unique": [(row["seed"], tag) for row in score for tag in row["confirmed_mistakes"]],
            "complete_independent_start_branch": complete_branches,
            "repeat_or_misattachment_challenges": [row["seed"] for row in score if row["repeat_or_misattachment_challenge"]],
            "symbolic": {seed: [dict(minimum=cover["minimum_paths"], clique=cover["clique_lower_bound"],
                                    work=cover["transitions_checked"], sites=len(cover["sites"]))
                                for cover in row["symbolic_covers"]]
                         for seed, row in discovered.items() if row.get("symbolic_covers")}}


def summarize(directory):
    results = {case: case_summary(directory, case) for case in (*OLD, *NEW)}
    synthetic = read_json(directory / "synthetic.json")
    bl = read_json(directory / "BL020.regression.json")
    bl_pass = all(sum(item["context_supported"] for item in row["known_cases"].values()) == 11
                  and sum(item["candidate_retained"] for item in row["known_cases"].values()) == 11
                  for row in bl["bl020"].values())
    known_branches = {"SRR12324253.1440680", "SRR12324253.1440760"}
    fresh = tuple(results[case] for case in NEW)
    checks = {
        "all_frozen_windows_returned": all(not (set(row["window_status"]) & {"operational_unfinished", "seed_outside_clean_pe150"})
                                          for row in results.values()),
        "BL020_regression": bl_pass,
        "synthetic_repeat_phase_sparse_controls": synthetic["exact_cover_oracles"] == 72 and len(synthetic["sparse"]) == len(synthetic["phase"]) == 4,
        "prior_correct_placements_retained": all(results[case]["old_retained"] == results[case]["old_known"] == count
                                                 for case, count in (("inStrain_holdout", 108), ("inStrain_branch_raw", 9),
                                                                     ("inStrain_branch_clean", 9), ("Treichel_clean", 4))),
        "no_definite_comparable_discordance": all(not row["wrong_unique"] for row in results.values()),
        "known_branches_completed_after_qc": known_branches <= set(results["inStrain_branch_clean"]["complete_independent_start_branch"]),
        "each_fresh_library_has_independent_nonseed_truth": all(row["exact_scores"].get("correct", 0)
                   or row["exact_scores"].get("truth_retained_in_alternatives", 0) for row in fresh),
        "fresh_repeat_or_misattachment_challenge_exercised": any(row["repeat_or_misattachment_challenges"] for row in fresh),
        "fresh_two_independent_starts_branch_exercised": any(row["complete_independent_start_branch"] for row in fresh),
    }
    return {"verdict": "pass" if all(checks.values()) else "not_qualified", "checks": checks, "cases": results}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(summarize(args.directory), indent=2))
