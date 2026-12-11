"""Materialize, verify, predict, seal and independently score the issue #172 panel."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import time

from scripts.m1_4_small_batch.protocol import (
    CASE_KEY, REPO, _sync_directory, digest, fresh_batch, git, read_json, review_receipt, tree, utc, write_json,
)

from .ledger import summarize
from .protocol import (
    CONDITIONS, CONTRACT, CONTRACT_PATH, FAMILIES, TARGET_CASES, code_identity, file_inventory, object_digest,
)
from .supervision import RAW_STREAMS, build, cgroup_parent, measure, probe

TOTAL_NS = CONTRACT["total_seconds"] * 10**9
SCORE_SECONDS = CONTRACT["score_seconds"]
PREDICTION_SECONDS = CONTRACT["prediction_seconds"]
JOB_FILES = (*RAW_STREAMS, "resource.json")
SEAL_SCHEMA = "helixatlas-172-seal-v2"


def freeze(batch, commit, anonymity=None):
    identity = code_identity(commit)
    key = None
    if anonymity is not None:
        original = read_json(anonymity)
        if original["domain"] != CONTRACT["structure_domain"]:
            raise ValueError("anonymity file does not use the frozen structure domain")
        key = bytes.fromhex(original["key_hex"])
        if len(key) != 32:
            raise ValueError("anonymous key must have 32 bytes")
    fresh_batch(batch)
    from .generation import generate
    generate(batch, key=key)
    environment = build(batch, commit)
    inventory = file_inventory(batch)
    for name in inventory:
        for path in (batch / name).rglob("*"):
            if path.is_file():
                path.chmod(path.stat().st_mode & ~0o222)
    write_json(batch / "freeze.json", dict(schema="helixatlas-172-freeze-v1", utc=utc(), source=identity,
                                         contract_sha256=identity["files"][CONTRACT_PATH],
                                         supervision=environment, inventory=inventory, planned_cases=TARGET_CASES))


def frozen(batch):
    manifest = read_json(batch / "freeze.json")
    if (manifest["schema"] != "helixatlas-172-freeze-v1" or
            manifest["source"] != code_identity(manifest["source"]["commit"]) or
            manifest["contract_sha256"] != digest(REPO / CONTRACT_PATH) or
            manifest["inventory"] != file_inventory(batch) or manifest["planned_cases"] != TARGET_CASES):
        raise ValueError("freeze digest or inventory does not match")
    dispatch = read_json(batch / "anonymous" / "dispatch.json")
    if (not isinstance(dispatch, list) or len(dispatch) > TARGET_CASES or
            dispatch != sorted(set(dispatch)) or any(not CASE_KEY.fullmatch(case) for case in dispatch)):
        raise ValueError("invalid anonymous case schedule")
    return manifest, dispatch


def sealed(batch):
    manifest, dispatch = frozen(batch)
    seal = read_json(batch / "seal.json")
    output = batch / "predictions"
    inventory = tree(output)
    schedule = _checked_schedule(output, dispatch, inventory)
    if (seal["schema"] != SEAL_SCHEMA or seal["freeze_sha256"] != digest(batch / "freeze.json")
            or seal["prediction_inventory"] != inventory or seal["prediction_jobs"] != schedule["prediction_jobs"]
            or seal["stop"] != schedule["stop"]):
        raise ValueError("prediction seal mismatch")
    review_receipt(batch / "predictions" / "admission.json", "freeze", seal["freeze_sha256"],
                   earliest=manifest["utc"])
    return manifest, dispatch, seal


def _stage_claim(batch, stage, receipt):
    freeze_sha = digest(batch / "freeze.json")
    root = Path(git("rev-parse", "--path-format=absolute", "--git-common-dir").decode().strip()) / "helixatlas-172"
    root.mkdir(mode=0o700, exist_ok=True)
    _sync_directory(root.parent)
    claim = root / f"{freeze_sha}.{stage}"
    claim.mkdir(mode=0o700)
    _sync_directory(root)
    write_json(claim / "start.json", {"stage": stage, "freeze_sha256": freeze_sha, "batch": str(batch),
                                      "review": receipt, "utc": utc()})
    with (claim / "start.json").open("rb") as stream:
        os.fsync(stream.fileno())
    _sync_directory(claim)
    return claim / "start.json"


def _probe(batch, manifest, out):
    try:
        parent = cgroup_parent()
    except (ValueError, OSError) as error:
        out.mkdir()
        write_json(out / "resource.json", {"status": "preflight_failure", "error": str(error), "utc": utc(),
                                           "memory_peak_bytes": None})
        raise
    check = probe(out, batch, manifest["supervision"], parent)
    if check["status"] != "completed" or not check["memory_peak_bytes"] or not read_json(out / "stdout")["isolated"]:
        raise RuntimeError(f"required cgroup/isolation preflight failed: {out}")
    return parent


def _case_bindings(batch, case):
    directory = batch / "anonymous" / case
    return {name: directory / name for name in ("panel.json", f"{case}.json", "1.fq", "2.fq")} | {
        "calibration.json": batch / "calibration" / f"{case}.json"
    }


def _predict_bindings(batch, case, inventory):
    expected = {name: inventory["anonymous"][f"{case}/{name}"]
                for name in ("panel.json", f"{case}.json", "1.fq", "2.fq")}
    expected["calibration.json"] = inventory["calibration"][f"{case}.json"]
    return _case_bindings(batch, case), expected


def _failure(output, reason, **details):
    row = dict(reason=reason, utc=utc(), **details)
    path = output / "first-counterexample.json"
    if not path.exists():
        write_json(path, row)
    return row


def _jobs_for_case(batch, case, round_number=1):
    return {arm: batch / "predictions" / str(round_number) / case / arm for arm in ("C", "D")}


def _verify_resource_receipt(job, hashes):
    path = job / "resource.json"
    data = path.read_bytes()
    if sha256(data).hexdigest() != hashes["resource.json"]:
        raise ValueError(f"prediction resource receipt mismatch: {path}")
    row = json.loads(data)
    _, case, arm = job.parts[-3:]
    if (row["mode"], row["case"], row["arm"]) != ("predict", case, arm):
        raise ValueError(f"prediction resource identity mismatch: {path}")
    if row["raw_sha256"] != {name: hashes[name] for name in RAW_STREAMS}:
        raise ValueError(f"prediction stream receipt mismatch: {job}")


def _finish_job(job, hashes):
    for name in JOB_FILES:
        path = job / name
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"missing or non-regular prediction artifact: {path}")
        if digest(path) != hashes[name]:
            raise ValueError(f"prediction completion digest mismatch: {path}")
    _verify_resource_receipt(job, hashes)


def _checked_schedule(output, dispatch, inventory):
    data = (output / "schedule.json").read_bytes()
    if sha256(data).hexdigest() != inventory.get("schedule.json"):
        raise ValueError("prediction schedule digest mismatch")
    schedule = json.loads(data)
    jobs = schedule["job_artifacts"]
    expected_order = [f"{number}/{case}/{arm}"
                      for number, order in enumerate(CONTRACT["prediction_orders"], 1)
                      for case in dispatch for arm in order]
    count = schedule["prediction_jobs"]
    if (type(count) is not int or not 0 <= count <= len(expected_order) or not isinstance(jobs, dict)
            or count != len(jobs) or set(jobs) != set(expected_order[:count])
            or (count < len(expected_order) and not schedule["stop"])):
        raise ValueError("prediction job schedule is incomplete or inconsistent")
    expected_files = {f"{job}/{name}" for job in jobs for name in (*JOB_FILES, "start.json")}
    actual_files = {name for name in inventory if name.split("/", 1)[0] in {"1", "2", "3"}}
    if actual_files != expected_files:
        raise ValueError(f"prediction job file inventory mismatch: {sorted(actual_files ^ expected_files)}")
    for job in expected_order[:count]:
        hashes = {name: inventory[f"{job}/{name}"] for name in JOB_FILES}
        if not isinstance(jobs[job], dict) or set(jobs[job]) != set(JOB_FILES):
            raise ValueError(f"invalid prediction completion entry: {job}")
        for name in JOB_FILES:
            if hashes[name] != jobs[job][name]:
                raise ValueError(f"prediction completion digest mismatch: {job}/{name}")
        _verify_resource_receipt(output / job, hashes)
    return schedule


def _decision_fingerprint(row):
    fields = ("decision", "hard_legal", "hard_unassessed", "soft_support", "soft_unassessed",
              "association", "sources", "calibration", "alpha")
    return {key: row[key] for key in fields} | {"common_sha256": object_digest(row["common"])}


def predict(batch, admission):
    manifest, dispatch = frozen(batch)
    freeze_sha = digest(batch / "freeze.json")
    receipt = review_receipt(admission, "freeze", freeze_sha, earliest=manifest["utc"])
    probe_path = batch / "preflight-predict"
    parent = _probe(batch, manifest, probe_path)
    claim = _stage_claim(batch, "predict", receipt)
    start = time.monotonic_ns()
    output = batch / "predictions"
    output.mkdir()
    shutil.copyfile(claim, output / "stage-start.json")
    shutil.copyfile(admission, output / "admission.json")
    shutil.copytree(probe_path, output / "preflight")
    jobs, stop, equivalent_quality = {}, None, []
    first = {}
    for round_number, order in enumerate(CONTRACT["prediction_orders"], 1):
        for case in dispatch:
            bindings, expected = _predict_bindings(batch, case, manifest["inventory"])
            paths = _jobs_for_case(batch, case, round_number)
            paths["C"].parent.mkdir(parents=True)
            reports, resources = {}, {}
            for arm in order:
                if time.monotonic_ns() - start + PREDICTION_SECONDS*10**9 > TOTAL_NS:
                    stop = {"reason": "total_wall_budget", "case": case, "round": round_number, "arm": arm}
                    break
                row, hashes = measure(paths[arm], batch / "runtime", batch / "predict-app", bindings,
                                      manifest["supervision"], parent, "predict", case, arm,
                                      PREDICTION_SECONDS, expected)
                job = paths[arm].relative_to(output).as_posix()
                try:
                    _finish_job(paths[arm], hashes)
                    jobs[job] = hashes
                except (ValueError, OSError, TypeError, KeyError) as error:
                    _failure(output, "prediction_artifact_mismatch", case=case, round=round_number,
                             arm=arm, error=str(error))
                    raise
                resources[arm] = row
                if row["status"] in {"preflight_failure", "malformed_receipt"}:
                    stop = _failure(output, row["status"], case=case, round=round_number, arm=arm,
                                    raw=paths[arm].relative_to(batch).as_posix())
                    break
                if row["status"] == "completed":
                    try:
                        data = (paths[arm] / "stdout").read_bytes()
                        if sha256(data).hexdigest() != jobs[job]["stdout"]:
                            raise ValueError("prediction stdout changed after completion")
                        report = json.loads(data)
                        if report["case"] != case or report["arm"] != arm:
                            raise ValueError("incorrect worker dispatch")
                        fingerprint = _decision_fingerprint(report)
                        reports[arm] = report
                        if round_number == 1:
                            first[case, arm] = fingerprint
                        elif (baseline := first.get((case, arm))) is not None and fingerprint != baseline:
                            stop = _failure(output, "repeat_functional_receipt_diverged", case=case,
                                            round=round_number, arm=arm, first_job=f"1/{case}/{arm}",
                                            repeat_job=job, differences={
                                                key: {"first": baseline[key], "repeat": value}
                                                for key, value in fingerprint.items() if value != baseline[key]
                                            })
                            break
                    except (ValueError, OSError, KeyError, TypeError) as error:
                        stop = _failure(output, "malformed_receipt", case=case, round=round_number,
                                        arm=arm, error=str(error))
                        break
            if stop:
                break
            if reports.keys() == {"C", "D"} and all(r["decision"]["status"] != "resource_unresolved"
                                                       for r in reports.values()):
                if reports["C"]["sources"].get("common_receipt_sha256") != reports["D"]["sources"].get(
                    "common_receipt_sha256"
                ) or reports["C"]["hard_legal"] != reports["D"]["hard_legal"]:
                    stop = _failure(output, "shared_hard_evidence_diverged", case=case, round=round_number)
                    break
                equivalent_quality.append(dict(case=case, round=round_number,
                    matched_functional_receipts=all((case, arm) in first for arm in reports),
                    wall_ns={a: r["wall_ns"] for a, r in resources.items()},
                    memory_peak_bytes={a: r["memory_peak_bytes"] for a, r in resources.items()}))
        if stop:
            break
    schedule = {"planned_first": CONTRACT["first_predictions"], "planned_total": CONTRACT["max_predictions"],
                "prediction_jobs": len(jobs), "job_artifacts": jobs, "stop": stop,
                "resource_pairs": equivalent_quality}
    write_json(output / "schedule.json", schedule)
    try:
        inventory = tree(output)
        if _checked_schedule(output, dispatch, inventory) != schedule:
            raise ValueError("prediction schedule changed before seal")
    except (ValueError, OSError, TypeError, KeyError) as error:
        _failure(output, "seal_mismatch", error=str(error))
        raise
    write_json(batch / "seal.json", dict(schema=SEAL_SCHEMA, utc=utc(), freeze_sha256=freeze_sha,
                                       prediction_inventory=inventory, prediction_jobs=len(jobs),
                                       prediction_stage_ns=time.monotonic_ns() - start, stop=stop))


def _empty_arms(truth, outcome, reason):
    catalog = sorted(truth["catalog"]) if truth else []
    return {arm: dict(outcome=outcome, reason=reason, hard_legal=[], hard_unassessed=catalog,
                      soft_support={}, soft_unassessed=[], decision=None) for arm in ("C", "D")}


def _scheduled_arms(output, case, batch):
    """Use absence markers for jobs that never started, without changing sealed raw outputs."""
    result = {}
    for arm, job in _jobs_for_case(batch, case).items():
        resource = job / "resource.json"
        if not resource.exists():
            absent = output / f"{case}-{arm}-absent.json"
            write_json(absent, {"status": "not_executed", "error": "prediction_not_started"})
            resource = absent
        result[f"{arm}.resource.json"] = resource
        if (job / "stdout").is_file():
            result[f"{arm}.stdout"] = job / "stdout"
    return result


def score(batch, admission):
    try:
        manifest, dispatch, seal = sealed(batch)
    except (ValueError, OSError, TypeError, KeyError) as error:
        failure = _failure(batch, "seal_mismatch", error=str(error))
        fallback = batch / "seal-mismatch-ledger.json"
        if not fallback.exists():
            rows = [dict(case=None, family=f"{grammar}-{replicate}", condition=condition,
                         arms=_empty_arms(None, "not_executed", "seal_mismatch"),
                         transition=["not_executed", "not_executed"])
                    for grammar, replicate in FAMILIES for condition in CONDITIONS]
            # The damaged seal cannot establish any execution count.
            report = summarize(rows, [], 0, 0, failure)
            report.update(conclusion="evidence_insufficient", prediction_jobs=None)
            write_json(fallback, report)
        raise
    seal_sha = digest(batch / "seal.json")
    receipt = review_receipt(admission, "seal", seal_sha, earliest=seal["utc"])
    # A protocol stop only needs ledger accounting, with no score workers to preflight.
    stop = seal["stop"] if seal["stop"] and seal["stop"]["reason"] != "total_wall_budget" else None
    preflight = batch / "preflight-score"
    parent = _probe(batch, manifest, preflight) if stop is None else None
    claim = _stage_claim(batch, "score", receipt)
    start = time.monotonic_ns()
    output = batch / "scores"
    output.mkdir()
    shutil.copyfile(claim, output / "stage-start.json")
    shutil.copyfile(admission, output / "admission.json")
    if parent is not None:
        shutil.copytree(preflight, output / "preflight")
    planned = read_json(batch / "private" / "generation.json")
    rows, jobs = [], 0
    for family in planned["families"]:
        for condition in CONDITIONS:
            case = family["cases"][condition]
            row = dict(case=case, family=family["family"], condition=condition)
            truth_path = batch / "private" / "cases" / f"{case}.json"
            truth = read_json(truth_path) if case else None
            if case and case not in dispatch:
                raise ValueError("named private case not in anonymous dispatch")
            if case and not stop and (seal["prediction_stage_ns"] + time.monotonic_ns() - start
                                      + SCORE_SECONDS*10**9 > TOTAL_NS):
                stop = {"reason": "total_wall_budget", "case": case}
            if not case or stop:
                row["arms"] = _empty_arms(truth, "not_executed", stop["reason"] if stop else family["status"])
            else:
                bindings, expected = _predict_bindings(batch, case, manifest["inventory"])
                bindings |= _scheduled_arms(output, case, batch)
                bindings |= {"truth.json": truth_path, "rates.json": batch / "private" / "rates.json",
                             "controls": batch / "private" / "controls" / family["family"]}
                expected["truth.json"] = manifest["inventory"]["private"][f"cases/{case}.json"]
                expected["rates.json"] = manifest["inventory"]["private"]["rates.json"]
                for name, path in bindings.items():
                    if path.is_relative_to(batch / "predictions"):
                        expected[name] = seal["prediction_inventory"][
                            path.relative_to(batch / "predictions").as_posix()]
                resources, _ = measure(output / case, batch / "runtime", batch / "score-app", bindings,
                                       manifest["supervision"], parent, "score", case, "", SCORE_SECONDS, expected)
                jobs += 1
                row["score_resource"] = (output / case / "resource.json").relative_to(batch).as_posix()
                if resources["status"] == "completed":
                    result = read_json(output / case / "stdout")
                    if "audit_failure" in result:
                        row["arms"] = _empty_arms(truth, "evidence_insufficient", result["audit_failure"])
                        stop = _failure(output, "independent_case_audit_failure", case=case, detail=result["audit_failure"])
                    else:
                        row.update(result)
                        failures = {arm: info["failures"] for arm, info in result["arms"].items() if info["failures"]}
                        if failures:
                            stop = _failure(output, "independent_receipt_mismatch", case=case, failures=failures)
                else:
                    reason = resources["limit"] or resources["error"] or resources["status"]
                    row["arms"] = _empty_arms(truth, resources["status"], reason)
                    if resources["status"] in {"preflight_failure", "malformed_receipt"}:
                        stop = _failure(output, resources["status"], case=case, detail=reason)
            row["transition"] = [row["arms"][arm]["outcome"] for arm in ("C", "D")]
            rows.append(row)
    schedule = read_json(batch / "predictions" / "schedule.json")
    report = summarize(rows, schedule["resource_pairs"], seal["prediction_jobs"], jobs, stop or seal["stop"])
    report.update(prediction_stage_ns=seal["prediction_stage_ns"], score_stage_ns=time.monotonic_ns() - start,
                  freeze_sha256=seal["freeze_sha256"], seal_sha256=seal_sha)
    write_json(output / "ledger.json", report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("freeze", "verify", "probe", "predict", "score"):
        command = commands.add_parser(name)
        command.add_argument("batch", type=Path)
        if name == "freeze":
            command.add_argument("commit")
            command.add_argument("--reuse-anonymity", type=Path)
        elif name == "verify":
            command.add_argument("stage", choices=("freeze", "seal"))
        elif name in {"predict", "score"}:
            command.add_argument("admission", type=Path)
        else:
            command.add_argument("output", type=Path)
    args = parser.parse_args()
    batch = args.batch.resolve()
    if args.command == "freeze":
        freeze(batch, args.commit, args.reuse_anonymity)
    elif args.command == "verify":
        if args.stage == "freeze":
            frozen(batch)
        else:
            sealed(batch)
        print(digest(batch / f"{args.stage}.json"))
    elif args.command == "probe":
        manifest, _ = frozen(batch)
        _probe(batch, manifest, args.output)
    elif args.command == "predict":
        predict(batch, args.admission)
    else:
        score(batch, args.admission)


if __name__ == "__main__":
    main()
