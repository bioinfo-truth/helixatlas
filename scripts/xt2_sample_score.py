"""Read-only independent #141 scoring. The only output is stdout."""

import argparse
import json
import re
import signal
from collections import Counter, defaultdict
from pathlib import Path
from random import Random
from statistics import median
from time import perf_counter

from scripts.xt2_sample_contract import (
    CASE_RSS_KIB, MAX_ERRORS, MIN_COVERAGE, PROTOTYPE, REFERENCE_SECONDS, REPEATS, RUN_BYTES, SCHEMA,
    decode_observation, digest, encoded,
)
from scripts.xt2_sample_reference import audit_prediction, reference
from scripts.xt2_sample_run import (
    ABORT_REASONS, CASE_FAILURES, INFRASTRUCTURE_FAILURES, INVALID_OUTPUT_ERRORS, OUTPUT_BYTES,
    RUN_SCHEMA, batch_abort, check_freeze, check_revision, exit_failure, locked_versions,
    nonnegative_number, parsed_failure, schedule, sha_file, watchdog_failure, worker_output,
)


RUN_FIELDS = {
    "schema", "commit", "base", "input_manifest_sha256", "freeze_sha256", "host", "cpu", "cpu_model",
    "load_start", "python", "dependencies", "threads", "cold_start", "rss_poll_s",
}
ATTEMPT_FIELDS = {
    "wall_s", "tree_peak_rss_kib", "returncode", "prediction_sha256", "ingress_read_hash_s",
    "durable_output_s", "stdout_sha256", "stderr_sha256", "metrics", "sampled_tree_peak_rss_kib",
    "decision_s", "output_started_s", "persisted_s",
}


def load_vector(values):
    return type(values) is list and len(values) == 3 and all(nonnegative_number(value) for value in values)


def check_run_metadata(metadata, panel, frozen, manifest):
    if (set(metadata) != RUN_FIELDS or metadata["schema"] != RUN_SCHEMA or metadata["base"] != PROTOTYPE
            or metadata["input_manifest_sha256"] != frozen["input_manifest_sha256"]
            or metadata["freeze_sha256"] != sha_file(panel / "freeze.json")):
        raise ValueError("run belongs to another freeze or schema")
    if (type(metadata["cpu"]) is not int or metadata["cpu"] < 0
            or type(metadata["threads"]) is not int or metadata["threads"] != 1
            or metadata["cold_start"] != "fresh process; shared OS page cache" or metadata["rss_poll_s"] != 0.01
            or not load_vector(metadata["load_start"]) or type(metadata["host"]) is not list
            or len(metadata["host"]) != 5 or not all(isinstance(value, str) for value in metadata["host"])
            or not isinstance(metadata["cpu_model"], str) or not isinstance(metadata["python"], str)
            or not metadata["python"].startswith("3.13.15 ") or metadata["dependencies"] != locked_versions()):
        raise ValueError("invalid sealed runtime metadata")
    check_revision(panel, frozen, manifest, metadata["commit"])


def check_attempt(name, row, read_artifact, elapsed, remaining_bytes):
    stdout, stderr = (read_artifact(name + ext, OUTPUT_BYTES) for ext in (".json", ".stderr"))
    if row["stdout_sha256"] != digest(stdout) or row["stderr_sha256"] != digest(stderr):
        raise ValueError("sealed worker output receipt mismatch")
    peak, sampled_peak = row["tree_peak_rss_kib"], row["sampled_tree_peak_rss_kib"]
    wall, code, failure, phase = (row[key] for key in ("wall_s", "returncode", "failure", "phase"))
    dispatch, decision, write_started, persisted = (row[key] for key in
                                                    ("dispatch_s", "decision_s", "output_started_s", "persisted_s"))
    ingress, durable = row["ingress_read_hash_s"], row["durable_output_s"]
    if (type(peak) is not int or type(sampled_peak) is not int or not 0 <= sampled_peak <= peak
            or any(not nonnegative_number(value) for value in (wall, ingress, durable, decision, write_started, persisted))
            or not dispatch <= write_started <= persisted <= elapsed
            or not 0 < wall == persisted - dispatch or durable != persisted - write_started
            or ingress > write_started - dispatch
            or not (dispatch <= decision <= elapsed)):
        raise ValueError("invalid sealed attempt measurement")
    if phase == "watchdog":
        if not ingress <= decision - dispatch <= write_started - dispatch:
            raise ValueError("watchdog decision is outside worker execution")
    elif decision < persisted or sampled_peak > CASE_RSS_KIB:
        raise ValueError("worker outcome conflicts with durable output or watchdog sampling")
    if phase == "start":
        if (failure != "worker_start_failure" or code is not None or stdout or peak
                or not re.fullmatch(rb"[A-Za-z_][A-Za-z_0-9]* \(errno (?:-?[0-9]+|None)\)\n", stderr)):
            raise ValueError("invalid worker-start failure record")
    elif type(code) is not int or not -signal.NSIG < code <= 255:
        raise ValueError("invalid worker return code")

    prediction = None
    output_bytes = len(stdout) + len(stderr)
    if phase == "parsed":
        if code != 0:
            raise ValueError("sealed prediction conflicts with return code")
        prediction, metrics = worker_output(stdout, row["arm"])
        if (encoded(metrics) != encoded(row["metrics"]) or peak != max(sampled_peak, metrics["worker_rss_kib"])
                or digest(encoded(prediction)) != row["prediction_sha256"]
                or failure != parsed_failure(peak, wall, decision)):
            raise ValueError("sealed worker metrics or prediction hash mismatch")
    elif row["prediction_sha256"] is not None or row["metrics"] != {} or peak != sampled_peak:
        raise ValueError("unexpected prediction or metrics outside parsed phase")
    elif phase == "watchdog":
        observed_bytes = row["watchdog_output_bytes"]
        if (type(observed_bytes) is not int or not 0 <= observed_bytes <= output_bytes
                or row["watchdog_signal"] not in ("sent", "process_gone")
                or failure is None
                or failure != watchdog_failure(sampled_peak, dispatch, decision, observed_bytes, remaining_bytes)):
            raise ValueError("invalid watchdog limit")
    elif phase == "exit":
        if not code or failure != exit_failure(code):
            raise ValueError("invalid worker-exit failure")
    elif phase == "parse":
        if code != 0 or failure != "invalid_worker_output":
            raise ValueError("invalid worker parse failure")
        try:
            candidate, _ = worker_output(stdout, row["arm"])
            encoded(candidate)
        except INVALID_OUTPUT_ERRORS:
            pass
        else:
            raise ValueError("worker output is valid despite the reported failure")
    elif phase != "start":
        raise ValueError("invalid worker phase")
    row["prediction"] = prediction if failure is None else None
    return output_bytes


def verified_artifacts(panel, run):
    frozen, manifest = check_freeze(panel)
    directory = {path.name: path for path in run.iterdir()}
    if any(path.is_symlink() or not path.is_file() for path in directory.values()):
        raise ValueError("invalid run artifact type")
    if sum(path.stat().st_size for path in directory.values()) > RUN_BYTES:
        raise ValueError("run storage exceeds the frozen limit")
    if "seal.json" not in directory:
        raise ValueError("missing run seal")
    seal_raw = directory["seal.json"].read_bytes()
    seal = decode_observation(seal_raw)
    planned = dict(schedule(manifest))
    if (not isinstance(seal, dict)
            or set(seal) != {"schema", "run", "execution_order", "elapsed_s", "load_end", "abort"}
            or seal["schema"] != RUN_SCHEMA or seal["execution_order"] != list(planned)
            or not nonnegative_number(seal["elapsed_s"]) or not load_vector(seal["load_end"])
            or (seal["abort"] is not None and (type(seal["abort"]) is not str or seal["abort"] not in ABORT_REASONS))):
        raise ValueError("invalid run seal or repetition order")
    files = seal["run"]
    if not isinstance(files, dict) or set(files) | {"seal.json"} != set(directory):
        raise ValueError("incomplete or unexpected run artifacts")
    required = {"run.json", *(name + ".receipt" for name in planned)}
    if not required <= files.keys():
        raise ValueError("incomplete planned attempt receipts")

    def read_artifact(name, limit=OUTPUT_BYTES):
        if name not in files or directory[name].stat().st_size > limit:
            raise ValueError(f"missing or oversized run artifact {name}")
        data = directory[name].read_bytes()
        if digest(data) != files[name]:
            raise ValueError(f"run artifact hash mismatch for {name}")
        return data

    run_raw = read_artifact("run.json")
    metadata = decode_observation(run_raw)
    check_run_metadata(metadata, panel, frozen, manifest)
    grouped = defaultdict(list)
    abort = None
    last_event = 0.0
    used_bytes = len(run_raw)
    for name, identity in planned.items():
        receipt_raw = read_artifact(name + ".receipt")
        row = decode_observation(receipt_raw)
        remaining_bytes = RUN_BYTES - used_bytes
        common = {*identity, "attempted", "failure", "phase", "dispatch_s"}
        if (not isinstance(row, dict) or any(encoded(row.get(key)) != encoded(value) for key, value in identity.items())
                or type(row.get("attempted")) is not bool or not common <= row.keys()
                or not nonnegative_number(row["dispatch_s"]) or not last_event <= row["dispatch_s"] <= seal["elapsed_s"]):
            raise ValueError("incorrect sealed attempt identity")
        last_event = row["dispatch_s"]
        abort = batch_abort(abort, last_event, remaining_bytes)
        if row["attempted"]:
            fields = ATTEMPT_FIELDS | (
                {"watchdog_output_bytes", "watchdog_signal"} if row["phase"] == "watchdog" else set()
            )
            if (abort or set(row) != common | fields
                    or (row["failure"] is not None
                        and (type(row["failure"]) is not str or row["failure"] not in CASE_FAILURES))):
                raise ValueError("invalid sealed attempted receipt")
            used_bytes += check_attempt(name, row, read_artifact, seal["elapsed_s"], remaining_bytes)
            last_event = max(row["decision_s"], row["persisted_s"])
            required.update({name + ".json", name + ".stderr"})
            if row["failure"] in INFRASTRUCTURE_FAILURES:
                abort = "infrastructure_failure"
        else:
            if set(row) != common or row["phase"] != "not_started" or abort is None or row["failure"] != abort:
                raise ValueError("invalid sealed unstarted receipt")
            row["prediction"] = None
        used_bytes += len(receipt_raw)
        grouped[row["sample"]].append(row)
    if set(files) != required or seal["abort"] != abort:
        raise ValueError("run artifact set or abort record does not match the scheduled attempts")
    return frozen, manifest, grouped, metadata, digest(seal_raw)


def require_reference_time(_signal, _frame):
    raise TimeoutError("reference_limit")


def score_case(observation, sample_rows):
    start = perf_counter()
    try:
        signal.setitimer(signal.ITIMER_REAL, REFERENCE_SECONDS)
        expected = reference(observation)
        for row in sample_rows:
            if row["prediction"] is None:
                row["audit"] = {"closed": False, "reason": row["failure"]}
            else:
                row["audit"] = audit_prediction(observation, row["prediction"], expected)
    except TimeoutError:
        expected = {"label": None, "reason": "reference_limit"}
        for row in sample_rows:
            row["audit"] = {"closed": False, "reason": "reference_limit"}
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
    return expected, perf_counter() - start


def arm_summary(cases, arm):
    statuses, reasons, strata = Counter(), Counter(), Counter()
    identifiable = correct = covered = false_single = false_multi = miscalls = unstable = 0
    equivalent = equivalent_safe = certificates = 0
    for case in cases:
        truth = case["metadata"]
        expected = case["reference"]["label"]
        item = case["arms"][arm]
        status = item["status"]
        statuses[status] += 1
        reasons[item["reason"]] += 1
        strata[truth["observability"]] += 1
        identifiable += expected in {"single", "multi"}
        covered += status in {"single", "multi"}
        correct += expected in {"single", "multi"} and expected == status and item["certified"]
        false_single += truth["truth"] == "multi" and status == "single"
        false_multi += truth["truth"] == "single" and status == "multi"
        miscalls += status in {"single", "multi"} and (status != expected or not item["certified"])
        unstable += item["unstable"]
        equivalent += truth["observability"] == "equivalent"
        equivalent_safe += truth["observability"] == "equivalent" and status == "unresolved" and item["certified"]
        certificates += item["certified"]
    return {
        "n": len(cases), "counts": {key: statuses[key] for key in
                                    ("single", "multi", "unresolved", "resource_unresolved")},
        "reasons": dict(reasons), "stratum_counts": dict(strata),
        "calls": covered, "coverage_all": covered / len(cases), "identifiable_n": identifiable,
        "correct_identifiable": correct, "coverage_identifiable": correct / identifiable if identifiable else None,
        "false_single": false_single, "hidden_multi_n": sum(c["metadata"]["truth"] == "multi" for c in cases),
        "false_multi": false_multi, "hidden_single_n": sum(c["metadata"]["truth"] == "single" for c in cases),
        "unsupported_calls": miscalls, "unstable": unstable, "equivalent_safe": equivalent_safe,
        "equivalent_n": equivalent, "certified_cases": certificates,
    }


def family_counts(cases, arm):
    summaries = {}
    for family in sorted({case["metadata"]["family"] for case in cases}):
        summaries[family] = arm_summary([case for case in cases if case["metadata"]["family"] == family], arm)
    return summaries


def study_passes(summary):
    return (
        summary["coverage_identifiable"] is not None
        and summary["coverage_identifiable"] >= MIN_COVERAGE
        and summary["false_single"] <= MAX_ERRORS and summary["false_multi"] <= MAX_ERRORS
        and summary["unsupported_calls"] == summary["unstable"] == 0
        and summary["equivalent_safe"] == summary["equivalent_n"]
        and summary["certified_cases"] == summary["n"]
    )


def statistic_pairs(cases):
    """Repeat ratios by case and equal-weight family medians in the small development panel."""
    readings = {
        "wall": lambda row: row["wall_s"],
        "rss": lambda row: row["tree_peak_rss_kib"],
        "verification": lambda row: row["prediction"]["verification_count"],
        "candidate_states": lambda row: row["prediction"]["candidate_states"],
    }
    for case in cases:
        point = {}
        for metric, measure in readings.items():
            ratios = []
            for repetition in range(REPEATS):
                control, shape = (measure(case["arms"][arm]["repeats"][repetition]) for arm in "CD")
                ratios.append(shape / control if control else None)
            available = [value for value in ratios if value is not None]
            point[metric] = {"D_over_C": ratios, "median": median(available) if available else None}
        case["efficiency"] = point
    return {
        family: {
            metric: median(values) if (values := [
                case["efficiency"][metric]["median"] for case in cases
                if case["metadata"]["family"] == family and case["efficiency"][metric]["median"] is not None
            ]) else None for metric in readings
        } for family in sorted({case["metadata"]["family"] for case in cases})
    }


def family_intervals(families):
    """Descriptive paired family bootstrap. Four families have limited resolution."""
    evidence = {}
    for metric in ("wall", "rss", "verification", "candidate_states"):
        values = [row[metric] for row in families.values() if row[metric] is not None]
        if not values:
            evidence[metric] = None
            continue
        rng = Random(141)
        replicates = sorted(median(rng.choices(values, k=len(values))) for _ in range(2000))
        evidence[metric] = {
            "families": len(values), "median_D_over_C": median(values),
            "bootstrap_95": [replicates[49], replicates[1949]],
            "families_below_equal_above_one": [sum(value < 1 for value in values),
                                                sum(value == 1 for value in values),
                                                sum(value > 1 for value in values)],
        }
    return evidence


def score(panel, run):
    frozen, manifest, grouped, metadata, seal_hash = verified_artifacts(panel, run)
    # Open the committed scoring content only after all planned receipts and files are verified.
    run_started = perf_counter()
    scoring = (panel / "scoring.json").read_bytes()
    if digest(scoring) != frozen["scoring_sha256"]:
        raise ValueError("scoring key changed")
    key = decode_observation(scoring)
    if (key["schema"] != SCHEMA or key["input_manifest_sha256"] != metadata["input_manifest_sha256"]
            or set(key["samples"]) != {row["id"] for row in manifest}):
        raise ValueError("scoring key belongs to another input")

    cases = []
    signal.signal(signal.SIGALRM, require_reference_time)
    for row in manifest:
        identity = row["id"]
        sample_rows = grouped[identity]
        observation = decode_observation((panel / "input" / (identity + ".json")).read_bytes())
        expected, elapsed = score_case(observation, sample_rows)
        truth = key["samples"][identity]
        observation_sha = digest(encoded(sorted(
            (item["r1"], item["r2"], item["q1"], item["q2"]) for item in observation["fragments"]
        )))
        if ((truth["observability"] == "closed" and expected["label"] != truth["truth"])
                or (truth["observability"] == "equivalent" and expected["label"] != "unresolved")):
            expected["label"] = None
            expected["reason"] = "reference_did_not_confirm_registered_observability"
        arms = {}
        for arm in "CD":
            repeats = sorted((item for item in sample_rows if item["arm"] == arm),
                             key=lambda item: item["repetition"])
            primary = repeats[0]["prediction"]
            signatures = {(item.get("prediction_sha256"), item["failure"]) for item in repeats}
            unstable = len(signatures) != 1
            arms[arm] = {
                "status": primary["status"] if primary else (
                    "resource_unresolved" if repeats[0]["failure"] not in {"worker_failure", "infrastructure_failure",
                                                                             "invalid_worker_output", "worker_start_failure"}
                    else "unresolved"
                ), "reason": primary["reason"] if primary else repeats[0]["failure"],
                "certified": not unstable and expected["label"] is not None
                and all(item["audit"]["closed"] for item in repeats),
                "unstable": unstable, "repeats": repeats,
            }
        cases.append({
            "id": identity, "metadata": truth, "reference": expected, "observation_sha256": observation_sha,
            "reference_and_stop_review_s": elapsed, "arms": arms,
        })
    equivalent = [case for case in cases if case["metadata"]["observability"] == "equivalent"]
    if (len(equivalent) != 2 or len({case["observation_sha256"] for case in equivalent}) != 1
            or {case["metadata"]["truth"] for case in equivalent} != {"single", "multi"}):
        raise ValueError("frozen equivalence pair mismatch")
    summaries = {arm: arm_summary(cases, arm) for arm in "CD"}
    gate = all(study_passes(summary) for summary in summaries.values())
    families = {arm: family_counts(cases, arm) for arm in "CD"}
    efficiencies = statistic_pairs(cases) if gate else None
    conditional = family_intervals(efficiencies) if efficiencies else None
    family_votes = {
        arm: dict(Counter(
            "|".join(key for key, count in summary["counts"].items() if count)
            for summary in families[arm].values()
        )) for arm in "CD"
    }
    for case in cases:
        for arm in "CD":
            for repeat in case["arms"][arm]["repeats"]:
                # Detailed evidence stays verifiable in the sealed prediction.
                repeat.pop("prediction")
    return {
        "run_seal_sha256": seal_hash, "freeze_sha256": metadata["freeze_sha256"],
        "prediction_commit": metadata["commit"], "score_source_sha256": sha_file(Path(__file__)),
        "reference_source_sha256": sha_file(Path(__file__).with_name("xt2_sample_reference.py")),
        "scoring_seconds": perf_counter() - run_started, "summaries": summaries,
        "families": families, "structure_family_n": len(families["C"]), "family_status_patterns": family_votes,
        "distinct_observations_n": len({case["observation_sha256"] for case in cases}),
        "transitions": dict(Counter(case["arms"]["C"]["status"] + "→" + case["arms"]["D"]["status"]
                                    for case in cases)),
        "quality_and_coverage_gate": gate, "paired_efficiency_by_family": efficiencies,
        "descriptive_family_intervals": conditional, "cases": cases,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    print(json.dumps(score(args.panel, args.run), sort_keys=True, indent=2))
