"""Project the completed #172 run into public, source-free evidence."""

import argparse
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
ARMS = ("C", "D")
ARTIFACTS = ("start.json", "stdout", "stderr", "resource.json")
ARM_FIELDS = ("outcome", "reason", "hard_legal", "hard_unassessed", "soft_support",
              "soft_unassessed", "decision", "odds_separated", "unassessed_ids")
SUMMARY_FIELDS = ("conclusion", "conditions", "planned_cases", "s_denominator", "s_families_with_gain",
                  "s_correct_net_gain", "new_misjudgments", "gates", "decision_coverage", "outcomes",
                  "transitions", "prediction_jobs", "score_jobs", "median_d_over_c_wall", "median_d_over_c_peak",
                  "prediction_stage_ns", "score_stage_ns", "freeze_sha256", "seal_sha256")


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def artifact(root, path):
    with (root / path).open("rb") as stream:
        return {"path": str(path), "sha256": file_digest(stream, "sha256").hexdigest()}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def resource_job(root, path):
    files = {name: artifact(root, path / name) for name in ARTIFACTS}
    resource = read(root / path / "resource.json")
    require(resource["raw_sha256"] == {name: files[name]["sha256"] for name in ("stdout", "stderr")},
            f"raw stream digest mismatch for {path}")
    start = read(root / path / "start.json")
    require(all(start[key] == resource[key] for key in ("case", "mode", "utc_started",
                                                       "wall_limit_seconds", "memory_limit_bytes")),
            f"resource start mismatch for {path}")
    fields = ("utc_started", "utc_finished", "wall_ns", "memory_peak_bytes", "cpu", "status",
              "exit_status", "limit", "wall_limit_seconds", "memory_limit_bytes")
    return resource, {key: resource[key] for key in fields} | {"artifacts": files}


def public_case(row):
    arms = {arm: {key: value for key, value in row["arms"][arm].items() if key in ARM_FIELDS}
            for arm in ARMS}
    strata = [{key: layer[key] for key in ("counts", "informative")}
              for layer in row.get("association", {}).get("strata", [])]
    resource = row.get("score_resource")
    return {key: row[key] for key in ("case", "family", "condition", "transition")} | {
        "arms": arms, "literal_hard_legal": row.get("legal"), "informative_starts": row.get("informative_starts"),
        "candidate_count": row.get("candidate_count"), "count_strata": strata,
        "score_resource": str(Path("batch") / resource) if resource else None,
    }


def export(root, output):
    score = Path("batch/scores")
    raw_ledger = score / "ledger.json"
    ledger = read(root / raw_ledger)
    prediction = read(HERE / "formal-evidence/prediction-seal-index.json")
    freeze = artifact(root, "batch/freeze.json")
    seal = artifact(root, "batch/seal.json")
    require(freeze["sha256"] == ledger["freeze_sha256"] == prediction["freeze"]["sha256"]
            and seal["sha256"] == ledger["seal_sha256"] == prediction["seal"]["sha256"],
            "freeze or seal digest mismatch")
    seal_receipt_path = root / "seal_receipt"
    require(seal_receipt_path.read_bytes() == (root / score / "admission.json").read_bytes()
            and read(seal_receipt_path)["subject_sha256"] == seal["sha256"], "seal receipt mismatch")
    require(artifact(root, "freeze_receipt")["sha256"] == prediction["freeze"]["receipt_sha256"]
            and (root / "freeze_receipt").read_bytes() == (root / "batch/predictions/admission.json").read_bytes(),
            "freeze receipt mismatch")
    require((root / "formal-score.exit").read_text().strip() == "0", "score runner failed")
    require((root / "formal-score-unittest.exit").read_text().strip() == "0", "regression failed")
    require((root / "formal-score-seal-verify.log").read_text().strip() == seal["sha256"],
            "post-score seal verification failed")
    regression_lines = (root / "formal-score-unittest.log").read_text().splitlines()
    require(regression_lines[-1].startswith("OK"), "missing regression success summary")
    stage_receipt = read(root / score / "stage-start.json")["review"]
    require(stage_receipt == read(seal_receipt_path), "score stage start receipt mismatch")

    probe_raw, probe = resource_job(root, score / "preflight")
    isolated = read(root / score / "preflight/stdout")["isolated"]
    require(isolated and probe_raw["status"] == "completed" and probe_raw["memory_peak_bytes"] > 0,
            "missing dedicated cgroup isolation preflight")
    jobs, raw_jobs = {}, []
    for row in ledger["cases"]:
        if row.get("score_resource") is None:
            continue
        case = row["case"]
        job = score / case
        require(Path("batch") / row["score_resource"] == job / "resource.json", "incorrect score job path")
        resource, jobs[case] = resource_job(root, job)
        require(resource["mode"] == "score" and resource["case"] == case and
                resource["wall_limit_seconds"] == 12 and resource["memory_limit_bytes"] == 512 * 1024**2,
                f"score job identity or limit mismatch for {case}")
        if resource["status"] == "completed":
            raw = read(root / job / "stdout")
            if "audit_failure" not in raw:
                require(raw == {key: row[key] for key in raw}, f"score stdout disagrees with ledger for {case}")
        raw_jobs.append(resource)
    require(len(jobs) == len(raw_jobs) == ledger["score_jobs"] <= 30, "incorrect score job count")
    require(all(a["utc_finished"] <= b["utc_started"] for a, b in zip(raw_jobs, raw_jobs[1:]))
            and len({r["cpu"] for r in raw_jobs}) <= 1
            and len({r["cgroup"] for r in raw_jobs}) == len(raw_jobs),
            "score jobs did not use serial CPU and dedicated cgroups")

    cases = [public_case(row) for row in ledger["cases"]]
    family_counts = Counter(row["family"] for row in cases)
    s_cases = [row for row in cases if row["condition"] in ("S+", "S-")]
    require(len(cases) == 30 and len(family_counts) == 6 and set(family_counts.values()) == {5}
            and len(s_cases) == 12, "incorrect full-panel denominators")
    families = {name: counts | {"s_correct": {
        arm: sum(row["family"] == name and row["arms"][arm]["outcome"] == "correct" for row in s_cases)
        for arm in ARMS
    }} for name, counts in ledger["families"].items()}
    arms = {arm: Counter(case["arms"][arm]["outcome"] for case in cases) for arm in ARMS}
    require(ledger["outcomes"] == arms, "incorrect arm outcome totals")
    public = {key: ledger[key] for key in SUMMARY_FIELDS}
    public.update(cases=cases, families=families,
                  stop_reason=ledger["stop"]["reason"] if ledger["stop"] else None,
                  quality_matched_pairs=len(ledger["same_quality_resource_pairs"]),
                  quality_matched_cases=len({pair["case"] for pair in ledger["same_quality_resource_pairs"]}))

    counterexample = score / "first-counterexample.json"
    used = ledger["prediction_stage_ns"] + ledger["score_stage_ns"]
    budget = prediction["total_budget_ns"]
    require(used <= budget, "score would exceed original wall budget")
    index = {
        "execution_commit": prediction["execution_commit"],
        "uv_lock_sha256": prediction["uv_lock_sha256"],
        "freeze": freeze, "seal": seal, "freeze_receipt": artifact(root, "freeze_receipt"),
        "seal_receipt": artifact(root, "seal_receipt"), "raw_ledger": artifact(root, raw_ledger),
        "raw_score_stage_start": artifact(root, score / "stage-start.json"),
        "raw_first_counterexample": artifact(root, counterexample) if (root / counterexample).exists() else None,
        "runner_log": artifact(root, "formal-score.log"), "runner_exit_status": 0,
        "post_score_seal_verification": artifact(root, "formal-score-seal-verify.log"),
        "regression_log": artifact(root, "formal-score-unittest.log"), "regression_exit_status": 0,
        "regression_summary": regression_lines[-4:],
        "score_preflight": probe | {"isolated": isolated},
        "score_jobs": jobs,
        "score_exit_status_counts": Counter(str(r["exit_status"]) for r in raw_jobs),
        "score_status_counts": Counter(r["status"] for r in raw_jobs),
        "score_limit_count": sum(r["limit"] is not None for r in raw_jobs),
        "score_max_wall_ns": max((r["wall_ns"] for r in raw_jobs), default=None),
        "score_max_memory_peak_bytes": max((r["memory_peak_bytes"] or 0 for r in raw_jobs), default=None),
        "budget": {"limit_ns": budget, "predictions_ns": ledger["prediction_stage_ns"],
                   "scoring_ns": ledger["score_stage_ns"], "used_ns": used, "remaining_ns": budget - used},
    }
    output.mkdir(parents=True, exist_ok=True)
    for name, data in (("score-ledger.json", public), ("score-index.json", index)):
        (output / name).write_text(json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
                                   encoding="utf-8")
    (output / "seal_receipt.json").write_bytes(seal_receipt_path.read_bytes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence_root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    export(args.evidence_root, args.output)
