"""Preregistered paired timing for #145. Only the run command starts the round."""

import argparse
from collections import defaultdict
import json
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
from time import perf_counter

from scripts.xt2_sample_contract import (
    CASE_RSS_KIB, CASE_SECONDS, INPUT_BYTES, MAX_CHECKS, MAX_PAIRS, MAX_PLACEMENTS, MAX_REGIONS,
    REPEATS, RUN_BYTES, TOTAL_SECONDS, decode_observation, digest, encoded,
)
from scripts.xt2_sample_reuse_audit import (
    Difference, EVIDENCE, PANEL, PLAN, audit_case, correct, equal, method_hashes, read_case,
)
from scripts.xt2_sample_run import (
    INFRASTRUCTURE_FAILURES, INVALID_OUTPUT_ERRORS, OUTPUT_BYTES, ROOT, batch_abort, run_case, runtime_versions,
    sha_file, sync_file, worker_output,
)

OUTPUT = ROOT / "results/xt2-sample-reuse-145-run"
MEASURES = ("prototype_calls", "coordinate_derivations", "witness_scan_fallbacks",
            "other_island_anchor_probes", "wall_s", "tree_peak_rss_kib")


def load_plan():
    plan = json.loads(PLAN.read_bytes())
    limits = dict(case_wall_s=CASE_SECONDS, case_cpu_s=CASE_SECONDS, tree_rss_kib=CASE_RSS_KIB,
                  output_fd_bytes=OUTPUT_BYTES, batch_wall_s=TOTAL_SECONDS, batch_bytes=RUN_BYTES,
                  raw_input_bytes=INPUT_BYTES, placement_checks=MAX_CHECKS, placements_per_path=MAX_PLACEMENTS,
                  regions=MAX_REGIONS, fragments=MAX_PAIRS)
    equal("limits", limits, plan["limits"])
    equal("threads", 1, plan["threads"])
    equal("issue", 145, plan["issue"])
    manifest = json.loads((PANEL / "manifest.json").read_bytes())["samples"]
    equal("samples", [dict(manifest[i], number=i) for i in (7, 8)], plan["samples"])
    order = []
    for repeat in range(REPEATS):
        for sample in ((7, 8) if repeat % 2 == 0 else (8, 7)):
            parity = (repeat + sample - 7) % 2
            for arm in ("CD" if parity == 0 else "DC"):
                for mode in (("scan", "reuse") if parity == 0 else ("reuse", "scan")):
                    order.append(dict(sample=sample, arm=arm, repeat=repeat, mode=mode))
    equal("order", order, plan["order"])
    return plan


def stem(row):
    return "{sample}-{repeat}-{arm}-{mode}".format(**row)


def get_measures(receipt):
    values = {key: None for key in MEASURES}
    if receipt["attempted"]:
        for key in ("wall_s", "tree_peak_rss_kib"):
            values[key] = receipt[key]
    if receipt["prediction_sha256"] is not None:
        prediction, _ = worker_output((OUTPUT / (stem(receipt) + ".json")).read_bytes(), receipt["arm"])
        work = prediction["work"]
        values.update({key: work.get(key, 0) for key in MEASURES[:-2]})
    return values


def dispersion(values):
    center = median(values)
    return {"median": center, "mad": median(abs(value - center) for value in values),
            "min": min(values), "max": max(values)}


def reduce_pairs(rows, science):
    paired = defaultdict(dict)
    for row in rows:
        paired[row["sample"], row["arm"], row["repeat"]][row["mode"]] = row
    arms = {arm: {"pairs": [], "valid": 0, "expected": 2 * REPEATS} for arm in "CD"}
    mismatch = any(audit["status"] == "scientific_mismatch" for audit in science.values())
    for (sample, arm, repeat), runs in sorted(paired.items()):
        result = {"sample": sample, "repeat": repeat}
        failures = {mode: row["failure"] for mode, row in runs.items() if row["failure"]}
        if failures:
            result["attempt_failures"] = failures
        if any(row["attempted"] and row["failure"] for row in runs.values()):
            result["status"] = "failed"
        elif len(runs) != 2 or not all(row["attempted"] for row in runs.values()):
            result["status"] = "not_measured"
        else:
            result.update(science.get((sample, arm, repeat), {"status": "failed", "detail": "missing_science_audit"}))
        if result["status"] == "passed":
            arms[arm]["valid"] += 1
            if not mismatch:
                scan, reuse = runs["scan"], runs["reuse"]
                result["reuse_minus_scan"] = {key: reuse[key] - scan[key] for key in MEASURES}
                result["wall_ratio_reuse_over_scan"] = reuse["wall_s"] / scan["wall_s"]
                result["rss_ratio_reuse_over_scan"] = reuse["tree_peak_rss_kib"] / scan["tree_peak_rss_kib"]
        arms[arm]["pairs"].append(result)
    for result in arms.values():
        if mismatch:
            result["efficiency_evidence"] = "scientific_mismatch"
        elif result["valid"] == result["expected"]:
            result["efficiency_evidence"] = "complete"
            rows = result["pairs"]
            result["reuse_minus_scan"] = {key: dispersion([row["reuse_minus_scan"][key] for row in rows])
                                           for key in MEASURES}
            for key in ("wall_ratio_reuse_over_scan", "rss_ratio_reuse_over_scan"):
                result[key] = dispersion([row[key] for row in rows])
        else:
            result["efficiency_evidence"] = "incomplete"
    return arms


def audit_persisted(plan, rows):
    samples = {sample["number"]: sample for sample in plan["samples"]}
    predictions = {}
    science = {}
    first_difference = None
    for row in rows:
        pair = row["sample"], row["arm"], row["repeat"]
        if row["failure"] or not row["attempted"] or pair in science:
            continue
        try:
            prediction, _ = worker_output((OUTPUT / (stem(row) + ".json")).read_bytes(), row["arm"])
        except (OSError, *INVALID_OUTPUT_ERRORS) as error:
            science[pair] = {"status": "failed", "detail": str(error), "mode": row["mode"]}
            continue
        compared = predictions.setdefault(pair, {})
        compared[row["mode"]] = prediction
        if len(compared) == 2:
            try:
                audit_case(read_case(samples[row["sample"]]), compared["scan"], compared["reuse"])
                science[pair] = {"status": "passed"}
            except (Difference, ValueError, TypeError, KeyError, IndexError) as error:
                detail = error.record if isinstance(error, Difference) else str(error)
                science[pair] = {"status": "scientific_mismatch", "detail": detail}
                if first_difference is None:
                    first_difference = {"sample": pair[0], "arm": pair[1], "repeat": pair[2], "detail": detail}
    return science, first_difference


def check_correctness(plan):
    """Replay the correctness gate before timing and verify the complete saved report."""
    try:
        raw = EVIDENCE.read_bytes()
        evidence = decode_observation(raw)
    except (OSError, *INVALID_OUTPUT_ERRORS) as error:
        raise Difference("correctness_report", "readable JSON with unique fields", str(error)) from error
    equal("correctness_report_type", True, isinstance(evidence, dict))
    equal("passed", True, evidence.get("passed"))
    equal("issue", plan["issue"], evidence.get("issue"))
    equal("plan_sha256", sha_file(PLAN), evidence.get("plan_sha256"))
    equal("method_sha256", method_hashes(), evidence.get("method_sha256"))
    scopes = [{"sample": sample["number"], "arm": arm, "input_sha256": sample["sha256"]}
              for sample in plan["samples"] for arm in "CD"]
    cases = evidence.get("cases")
    equal("cases_type", True, isinstance(cases, list))
    equal("cases_count", len(scopes), len(cases))
    for case, scope in zip(cases, scopes, strict=True):
        equal("case_type", True, isinstance(case, dict), **scope)
        for field, expected in scope.items():
            equal(field, expected, case.get(field), sample=scope["sample"], arm=scope["arm"])

    fresh = correct(plan)
    if not fresh.get("passed"):
        raise Difference("correctness_replay", True, fresh.get("first_difference"))
    equal("report_fields", sorted(fresh), sorted(evidence))
    for case, expected in zip(cases, fresh["cases"], strict=True):
        location = {"sample": expected["sample"], "arm": expected["arm"]}
        for field, value in expected.items():
            equal(field, value, case.get(field), **location)
        equal("case_fields", sorted(expected), sorted(case), **location)
    return digest(raw)


def run(plan):
    git = ["git", "--no-optional-locks", "-C", str(ROOT)]
    if subprocess.check_output([*git, "status", "--porcelain"]):
        raise ValueError("timing requires a clean committed task revision")
    commit = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
    subprocess.run([*git, "merge-base", "--is-ancestor", plan["baseline"], commit], check=True)
    correctness_sha256 = check_correctness(plan)
    dependencies = runtime_versions()
    cpu = plan["cpu"]
    os.sched_setaffinity(0, {cpu})
    OUTPUT.mkdir()
    started = perf_counter()
    sync_file(OUTPUT / "run.json", encoded({
        "issue": plan["issue"], "commit": commit, "baseline": plan["baseline"], "cpu": cpu,
        "threads": plan["threads"], "plan_sha256": sha_file(PLAN), "correctness_sha256": correctness_sha256,
        "python": sys.version, "dependencies": dependencies, "host": list(os.uname()),
        "cpu_model": next((line for line in Path("/proc/cpuinfo").read_text().splitlines()
                           if line.startswith("model name")), "unavailable"),
        "cold_start": "fresh process; shared OS page cache", "rss_poll_s": 0.01,
        "load_start": list(os.getloadavg()),
    }))

    rows = []
    samples = {sample["number"]: sample for sample in plan["samples"]}
    abort = None
    for row in plan["order"]:
        sample = samples[row["sample"]]
        remaining = RUN_BYTES - sum(path.stat().st_size for path in OUTPUT.iterdir())
        dispatch = perf_counter() - started
        abort = batch_abort(abort, dispatch, remaining)
        if abort:
            receipt = {"attempted": False, "failure": abort, "dispatch_s": dispatch,
                       "phase": "not_started", "prediction_sha256": None}
        else:
            receipt = run_case(PANEL / "input" / (sample["id"] + ".json"), OUTPUT / stem(row),
                               row["arm"], cpu, sample["sha256"], clock_origin=started,
                               dispatch=dispatch, remaining_bytes=remaining,
                               worker_args=("--reuse-open-witness",) if row["mode"] == "reuse" else ())
            if receipt["failure"] in INFRASTRUCTURE_FAILURES:
                abort = "infrastructure_failure"
        receipt.update(row, input_sha256=sample["sha256"])
        values = get_measures(receipt)
        receipt.update(values)
        sync_file(OUTPUT / (stem(row) + ".receipt"), encoded(receipt))
        rows.append(dict(row, **values, attempted=receipt["attempted"], failure=receipt["failure"]))
    elapsed = perf_counter() - started
    science, first_difference = audit_persisted(plan, rows)
    arms = reduce_pairs(rows, science)
    complete = all(arm["efficiency_evidence"] == "complete" for arm in arms.values())
    status = "complete" if complete else "incomplete"
    if first_difference is not None:
        status = "scientific_mismatch"
    summary = {"rows": rows, "arms": arms, "first_difference": first_difference, "efficiency_evidence": status,
               "abort": abort, "attempts_elapsed_s": elapsed, "load_end": list(os.getloadavg())}
    sync_file(OUTPUT / "summary.json", encoded(summary))
    sync_file(OUTPUT / "seal.json",
              encoded({path.name: sha_file(path) for path in sorted(OUTPUT.iterdir())}))
    directory = os.open(OUTPUT, os.O_DIRECTORY)
    try:
        os.fsync(directory)
    finally:
        os.close(directory)
    return complete


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("check-plan", "check-gate", "run"))
    args = parser.parse_args()
    try:
        plan = load_plan()
        if args.action == "check-plan":
            print(json.dumps({"planned_attempts": len(plan["order"]), "cpu": plan["cpu"], "threads": plan["threads"],
                              "plan_sha256": sha_file(PLAN)}, sort_keys=True))
        elif args.action == "check-gate":
            print(json.dumps({"correctness_sha256": check_correctness(plan)}, sort_keys=True))
        elif not run(plan):
            parser.exit(1, f"Incomplete timing evidence in {OUTPUT}\n")
    except Difference as error:
        parser.exit(1, f"Correctness gate rejected {error.record['field']}: "
                       f"{json.dumps(error.record, sort_keys=True)}\n")


if __name__ == "__main__":
    main()
