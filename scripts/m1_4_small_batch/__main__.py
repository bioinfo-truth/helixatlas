"""Stage, verify, execute and score the registered #163 small batch."""

import argparse
import json
from pathlib import Path
import subprocess

from . import execution, generation, scoring
from .protocol import (BATCH_NS, BOUNDS, CASE_KEY, CONDITIONS, GRAMMARS, K, MAX_CANDIDATES, MAX_FRAGMENTS, READ, TASK,
                       PREDICTIONS, PREDICTION_SECONDS, REFERENCES, REFERENCE_SECONDS, claim_stage, code_identity,
                       digest, fresh_batch, read_json, review_receipt, timestamp, tree, utc, write_json)

BUDGET = {"predictions": PREDICTIONS, "references": REFERENCES, "prediction_seconds": PREDICTION_SECONDS,
          "reference_seconds": REFERENCE_SECONDS, "batch_process_ns": BATCH_NS,
          "candidates_per_case": MAX_CANDIDATES, "physical_fragments_per_case": MAX_FRAGMENTS}
DIRECTORIES = ("anonymous", "private", "runtime", "predictor", "reference")
CAPACITIES = {"one-per-slot", "unlimited"}


def request_rules(output):
    write_json(output, {"stage": "rules", "utc": utc(), "code": code_identity(require_task_branch=True),
                        "budget": BUDGET, "supervision": execution.SUPERVISION})
    return output


def _dispatch(batch):
    dispatch = read_json(batch / "dispatch.json")
    if (len(dispatch) > REFERENCES or any(not CASE_KEY.fullmatch(key) or mode not in CAPACITIES
                                         for key, mode in dispatch.items())):
        raise ValueError("invalid anonymous case dispatch")
    private = read_json(batch / "private/generation.json")
    ledger = private["ledger"]
    if ([row["family"] for row in ledger] != list(GRAMMARS) or private["planned_cases"] != REFERENCES
            or any(row["planned_cases"] != list(CONDITIONS) for row in ledger)):
        raise ValueError("invalid family or condition denominator")
    expected = {}
    for row in ledger:
        cases = row["materialized"]
        if cases and set(cases) != set(CONDITIONS):
            raise ValueError("admitted families require all four conditions")
        for condition, case in cases.items():
            label = read_json(batch / "private" / f"{case}.json")
            if label["family"] != row["family"] or label["condition"] != condition or case in expected:
                raise ValueError("inconsistent private dispatch mapping")
            expected[case] = "one-per-slot" if condition == "K" else "unlimited"
        if cases:
            for name in ("1.fq", "2.fq", "spec"):
                k, r = cases["K"], cases["R"]
                a = batch / "anonymous" / k / (f"{k}.json" if name == "spec" else name)
                b = batch / "anonymous" / r / (f"{r}.json" if name == "spec" else name)
                if digest(a) != digest(b):
                    raise ValueError("K/R anonymous inputs differ")
    if expected != dispatch:
        raise ValueError("anonymous allowlist and private dispatch disagree")
    return dispatch, ledger


def _anonymous_whitelist(batch, dispatch):
    expected = {f"{case}/{name}" for case in dispatch for name in ("panel.json", f"{case}.json", "1.fq", "2.fq")}
    files = tree(batch / "anonymous")
    if files.keys() != expected:
        raise ValueError("anonymous projection contains missing or unapproved files")
    for case in dispatch:
        folder = batch / "anonymous" / case
        if any(not path.is_file() for path in folder.iterdir()):
            raise ValueError(f"unexpected anonymous input subdirectory for {case}")
        panel = read_json(folder / "panel.json")
        obs = read_json(folder / f"{case}.json")
        if (panel != {"k": K, "mate_length": READ, "max_candidates": MAX_CANDIDATES, "cases": [case]}
                or set(obs) != {"r1", "r2", "seed_fragment_id", "fragments", "forks", "assay_starts"}
                or (obs["r1"], obs["r2"]) != ("1.fq", "2.fq")
                or not 1 <= len(obs["fragments"]) <= MAX_FRAGMENTS
                or any(value != {"orientation": "FR", "library_span_bp": list(BOUNDS), "observed_span_bp": None}
                       for value in obs["fragments"].values())
                or set(obs["forks"]) != {"prefix", "middle", "suffix", "branches", "marginal_copies"}
                or not 1 <= obs["forks"]["marginal_copies"] < MAX_CANDIDATES):
            raise ValueError("anonymous observation or size is outside the registered contract")
    return files


def prepare(batch, request, admission):
    rules = read_json(request)
    identity = code_identity(require_task_branch=True)
    if (rules["stage"] != "rules" or rules["code"] != identity or rules["budget"] != BUDGET
            or rules["supervision"] != execution.SUPERVISION):
        raise ValueError("rules request differs from the live committed rules")
    receipt = review_receipt(admission, "rules", digest(request), earliest=rules["utc"])
    fresh_batch(batch)
    # Keep the byte-exact request and native review receipt in the evidence chain.
    (batch / "rules.json").write_bytes(request.read_bytes())
    (batch / "rules-receipt.json").write_bytes(admission.read_bytes())
    (batch / "anonymous").mkdir()
    (batch / "private").mkdir(mode=0o700)
    dispatch = generation.generate(batch / "anonymous", batch / "private")
    write_json(batch / "dispatch.json", dispatch)
    _dispatch(batch)
    versions = execution.prepare_runtime(batch / "runtime")
    for name in ("predictor", "reference"):
        execution.prepare_app(batch / name, identity["commit"], reference=name == "reference")
    artifacts = {name: tree(batch / name) for name in DIRECTORIES if name != "anonymous"}
    artifacts["anonymous"] = _anonymous_whitelist(batch, dispatch)
    files = {name: digest(batch / name) for name in ("dispatch.json", "rules.json", "rules-receipt.json")}
    write_json(batch / "freeze.json", {"stage": "freeze", "utc": utc(), "code": identity, "budget": BUDGET,
                                      "environment": execution.host_environment(versions), "artifacts": artifacts,
                                      "files": files, "anonymity_commitment_sha256":
                                          artifacts["private"][generation.ANONYMITY_FILE],
                                      "rules_native_result_ref": receipt["native_result_ref"],
                                      "entry_points": {"C": [], "D": ["--morphology"],
                                                       "predictor": "helixatlas_sphere.local_path_shape",
                                                       "reference": "scripts.m1_4_small_batch.reference:evaluate"},
                                      "arm_and_case_order": "anonymous key ascending, then C and D"})
    return batch / "freeze.json"


def _frozen(batch):
    manifest = read_json(batch / "freeze.json")
    rules = read_json(batch / "rules.json")
    r = review_receipt(batch / "rules-receipt.json", "rules", digest(batch / "rules.json"), earliest=rules["utc"])
    if (manifest["stage"] != "freeze" or manifest["code"] != code_identity(manifest["code"]["commit"])
            or manifest["code"] != rules["code"] or manifest["budget"] != BUDGET
            or manifest["rules_native_result_ref"] != r["native_result_ref"]
            or not timestamp(r["utc"]) <= timestamp(manifest["utc"]) <= timestamp(utc())):
        raise ValueError("invalid frozen code, rules or freeze chronology")
    if manifest["files"] != {name: digest(batch / name) for name in ("dispatch.json", "rules.json", "rules-receipt.json")}:
        raise ValueError("frozen dispatch or rules files have changed")
    dispatch, ledger = _dispatch(batch)
    hashes = {name: tree(batch / name) for name in DIRECTORIES if name != "anonymous"}
    hashes["anonymous"] = _anonymous_whitelist(batch, dispatch)
    if (manifest["artifacts"] != hashes or
            manifest["anonymity_commitment_sha256"] != hashes["private"][generation.ANONYMITY_FILE]):
        raise ValueError("frozen artifact contents have changed")
    return manifest, dispatch, ledger


def _current_environment(manifest):
    expected = manifest["environment"]
    if expected != execution.host_environment(expected["dependencies"]):
        raise ValueError("execution host or supervision differs from the freeze")
    return expected


def _evaluate_one(batch, output, manifest, case, capacity, mode, seconds, *, arm=None):
    row = execution.measure(output, batch / "runtime", batch / ("predictor" if mode == "predict" else "reference"),
                            batch / "anonymous" / case, manifest["environment"], mode, case, capacity, seconds,
                            extra=("--morphology",) if arm == "D" else ())
    row = row | {"version": manifest["code"]["commit"], "arm": arm, "freeze_sha256": digest(batch / "freeze.json"),
                 "input_sha256": {key.split("/", 1)[1]: value for key, value in
                                  manifest["artifacts"]["anonymous"].items() if key.startswith(case + "/")}}
    if row["status"] == "completed":
        try:
            result = read_json(output / "stdout")
            if result["case"] != case:
                raise ValueError("worker case mismatch")
            if mode == "predict":
                scoring.prediction_fields(result)
                if result["status"] in scoring.INCOMPLETE - {"resource_unresolved"}:
                    raise ValueError("worker reported a supervisor-only state")
                if result["status"] == "resource_unresolved":
                    row.update(status="resource_unresolved", limit=result["limit"])
            row["worker_status"] = result.get("status", "exhaustive_complete")
            row["work"] = result["work"]
        except (ValueError, KeyError, TypeError) as error:
            state = "malformed_prediction_receipt" if mode == "predict" else "worker_failed"
            row.update(status=state, error=f"invalid worker receipt: {error}")
    write_json(output / "receipt.json", row)
    return row


def _not_started(stage, case, seconds, reason, arm=None):
    return {"mode": stage, "case": case, "arm": arm, "status": "not_started", "reason": reason, "wall_ns": 0,
            "peak_rss_kib": None, "exit_status": None, "limit": None, "wall_limit_seconds": seconds,
            "memory_limit_bytes": execution.MEMORY_BYTES}


def predict(batch, admission):
    manifest, dispatch, _ = _frozen(batch)
    _current_environment(manifest)
    subject = digest(batch / "freeze.json")
    receipt = review_receipt(admission, "freeze", subject, earliest=manifest["utc"])
    output = batch / "predictions"
    launch = claim_stage(batch, output, "predict", subject, subject, receipt)
    output.mkdir()
    (output / "stage-start.json").write_bytes(launch.read_bytes())
    (output / "freeze-receipt.json").write_bytes(admission.read_bytes())
    total_ns, rows = 0, []
    for case, capacity in dispatch.items():
        for arm in ("C", "D"):
            worker = output / f"{case}-{arm}"
            if len(dispatch) != REFERENCES or BATCH_NS - total_ns < PREDICTION_SECONDS * 10**9:
                reason = "family_shortfall" if len(dispatch) != REFERENCES else "batch_process_budget"
                row = _not_started("predict", case, PREDICTION_SECONDS, reason, arm)
                worker.mkdir()
                write_json(worker / "receipt.json", row)
            else:
                row = _evaluate_one(batch, worker, manifest, case, capacity, "predict", PREDICTION_SECONDS, arm=arm)
            total_ns += row["wall_ns"]
            rows.append(row)
    write_json(output / "resources.json", {"rows": rows, "wall_ns": total_ns, "planned_predictions": PREDICTIONS,
                                           "unmaterialized_predictions": PREDICTIONS - len(rows)})
    _frozen(batch)  # Refuse to seal if a staged input or runtime changed during execution.
    write_json(batch / "prediction-seal.json", {"stage": "seal", "utc": utc(), "freeze_sha256": subject,
               "freeze_native_result_ref": receipt["native_result_ref"], "files": tree(output)})
    return batch / "prediction-seal.json"


def _sealed(batch, manifest, dispatch):
    seal = read_json(batch / "prediction-seal.json")
    output = batch / "predictions"
    subject = digest(batch / "freeze.json")
    receipt = review_receipt(output / "freeze-receipt.json", "freeze", subject, earliest=manifest["utc"])
    if (seal["stage"] != "seal" or seal["freeze_sha256"] != subject or seal["files"] != tree(output)
            or seal["freeze_native_result_ref"] != receipt["native_result_ref"]
            or not timestamp(receipt["utc"]) <= timestamp(seal["utc"]) <= timestamp(utc())):
        raise ValueError("invalid prediction seal or changed sealed output")
    start = read_json(output / "stage-start.json")
    if (start["stage"], start["freeze_sha256"], start["admitted_sha256"], start["task"],
            start["native_result_ref"]) != ("predict", subject, subject, TASK, receipt["native_result_ref"]) or not (
                timestamp(receipt["utc"]) <= timestamp(start["utc"]) <= timestamp(seal["utc"])
            ):
        raise ValueError("invalid sealed prediction stage start")
    resources = read_json(output / "resources.json")
    total_ns = 0
    rows = []
    for case, capacity in dispatch.items():
        for arm in ("C", "D"):
            folder = output / f"{case}-{arm}"
            row = read_json(folder / "receipt.json")
            rows.append(row)
            total_ns += row["wall_ns"]
            if not (row["case"] == case and row["arm"] == arm and row["mode"] == "predict"):
                raise ValueError("misattributed prediction receipt")
            if "utc_started" in row and (
                row["capacity"] != capacity or row["freeze_sha256"] != subject or
                row["version"] != manifest["code"]["commit"] or row["extra"] != (["--morphology"] if arm == "D" else []) or
                row["input_sha256"] != {key.split("/", 1)[1]: value for key, value in
                                        manifest["artifacts"]["anonymous"].items() if key.startswith(case + "/")} or
                not timestamp(start["utc"]) <= timestamp(row["utc_started"]) <=
                    timestamp(row["utc_finished"]) <= timestamp(seal["utc"]) or
                any(digest(folder / name) != row[f"{name}_sha256"] for name in ("stdout", "stderr"))
            ):
                raise ValueError("prediction receipt failed chronology, input or byte verification")
    if (rows != resources["rows"] or total_ns != resources["wall_ns"] or total_ns > BATCH_NS
            or resources["planned_predictions"] != PREDICTIONS
            or resources["unmaterialized_predictions"] != PREDICTIONS - len(rows)):
        raise ValueError("inconsistent sealed resource ledger")
    return seal, resources


def _predictions(batch, case):
    pair = {}
    for arm in ("C", "D"):
        directory = batch / "predictions" / f"{case}-{arm}"
        receipt = read_json(directory / "receipt.json")
        if receipt["status"] == "completed":
            try:
                pair[arm] = read_json(directory / "stdout")
            except (OSError, ValueError) as error:
                pair[arm] = {"status": "malformed_prediction_receipt", "error": str(error)}
        else:
            pair[arm] = {"status": receipt["status"], "limit": receipt.get("limit"), "retained": [],
                         "error": receipt.get("error")}
    return pair


def _counterexample(destination, row, reference):
    primary = (row["counterexamples"] or row["evidence_errors"])[0]
    key = primary.get("candidate") or next(iter(primary.get("candidate_ids", ())), None)
    item = reference["candidates"].get(key, {})
    fragments = ([primary["fragment"]] if "fragment" in primary else primary.get("missing_fragment_ids") or
                 primary.get("reference_fragment_ids") or
                 item.get("slot_conflicts", {}).get("joint", {}).get("fragment_ids") or
                 item.get("missing_pair_fragment_ids") or [])
    write_json(destination, {"case": row["case"], "family": row["family"], "condition": row["condition"],
                             "reason": primary, "candidate": key, "fragment_ids": fragments,
                             "pair_evidence": {f: item["pair_evidence"][f] for f in fragments
                                               if f in item.get("pair_evidence", {})},
                             "required_cross_region_slots": {f: slots for f, slots in
                                 item.get("required_cross_region_slots", {}).items() if f in fragments},
                             "slot_conflicts": item.get("slot_conflicts"), "joint_witness": item.get("joint_witness"),
                             "legal": reference["legal"], "grade_states": {arm: grade["outcome"]
                                                                          for arm, grade in row["grades"].items()},
                             "full_reference": f"{row['case']}/stdout",
                             "sealed_prediction": {
                                 arm: {name: f"../predictions/{row['case']}-{arm}/{name}"
                                       for name in ("stdout", "stderr", "receipt.json")}
                                 for arm in row["grades"]}})


def score(batch, admission):
    manifest, dispatch, ledger = _frozen(batch)
    seal, resources = _sealed(batch, manifest, dispatch)
    _current_environment(manifest)
    seal_subject = digest(batch / "prediction-seal.json")
    receipt = review_receipt(admission, "seal", seal_subject, earliest=seal["utc"])
    output = batch / "scores"
    launch = claim_stage(batch, output, "score", digest(batch / "freeze.json"), seal_subject, receipt)
    output.mkdir()
    (output / "stage-start.json").write_bytes(launch.read_bytes())
    (output / "seal-receipt.json").write_bytes(admission.read_bytes())
    rows, total_ns = [], resources["wall_ns"]
    prediction_rows = {(item["case"], item["arm"]): item for item in resources["rows"]}
    stopped = None if len(dispatch) == REFERENCES else "family_shortfall"
    for family in ledger:
        pairs = {}
        for condition in CONDITIONS:
            case = family["materialized"].get(condition)
            row = {"family": family["family"], "condition": condition, "case": case}
            rows.append(row)
            if case is not None:
                row["prediction_resources"] = {arm: prediction_rows[case, arm] for arm in ("C", "D")}
            if case is None or stopped or BATCH_NS - total_ns < REFERENCE_SECONDS * 10**9:
                reason = (family["status"] if case is None else stopped) or "batch_process_budget"
                row.update(status="not_started", reference=_not_started("reference", case, REFERENCE_SECONDS, reason),
                           candidate_ids=None if case is None else list(_candidate_ids(batch, case)),
                           legal=None, unassessed="all", reason=reason)
                continue
            folder = output / case
            receipt = _evaluate_one(batch, folder, manifest, case, dispatch[case], "reference", REFERENCE_SECONDS)
            total_ns += receipt["wall_ns"]
            row["reference"] = receipt
            if receipt["status"] != "completed":
                row.update(status="reference_evidence_insufficient", candidate_ids=list(_candidate_ids(batch, case)),
                           legal=None, unassessed="all")
                stopped = "reference_evidence_insufficient"
            else:
                reference = read_json(folder / "stdout")
                paired = _predictions(batch, case)
                pairs[condition] = paired
                private = read_json(batch / "private" / f"{case}.json")
                row.update(scoring.compare(batch / "anonymous" / case, condition, private, paired, reference))
                if row["status"] == "scored" and condition == "R" and "K" in pairs:
                    row["counterexamples"] += scoring.capacity_pair_failures(pairs["K"], paired)
                if row["counterexamples"]:
                    row["status"] = stopped = "counterexample"
                    _counterexample(output / "first-counterexample.json", row, reference)
                elif row["status"] == "evidence_insufficient":
                    if row["evidence_errors"]:
                        stopped = "malformed_prediction_receipt"
                        _counterexample(output / "first-counterexample.json", row, reference)
                    else:
                        stopped = "prediction_evidence_insufficient"
                if stopped:
                    row["reason"] = stopped
            write_json(folder / "score.json", row)
    write_json(output / "ledger.json", {"cases": rows, "counts": scoring.summarize(rows), "planned_cases": REFERENCES,
                                        "stop_reason": stopped, "budget": BUDGET, "prediction_seal_sha256": digest(batch / "prediction-seal.json"),
                                        "total_worker_wall_ns": total_ns, "final_utc": utc()})
    return output / "ledger.json"


def _candidate_ids(batch, case):
    from .reference import candidate_matrix

    return sorted(candidate_matrix(read_json(batch / "anonymous" / case / f"{case}.json"))[1])


def verify(batch, stage):
    manifest, dispatch, _ = _frozen(batch)
    if stage == "freeze":
        return batch / "freeze.json"
    _sealed(batch, manifest, dispatch)
    return batch / "prediction-seal.json"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    stages = parser.add_subparsers(dest="command", required=True)
    rules = stages.add_parser("rules", help="write a rules review request from the committed task head")
    rules.add_argument("output", type=Path)
    materialize = stages.add_parser("materialize", help="create the registered batch after native rules admission")
    materialize.add_argument("batch", type=Path)
    materialize.add_argument("rules", type=Path)
    materialize.add_argument("admission", type=Path)
    check = stages.add_parser("verify", help="read-only artifact verification for the independent reviewer")
    check.add_argument("batch", type=Path)
    check.add_argument("stage", choices=("freeze", "seal"))
    for command in ("predict", "score"):
        sub = stages.add_parser(command, help=f"start the admitted {command} stage once")
        sub.add_argument("batch", type=Path)
        sub.add_argument("admission", type=Path)
    args = parser.parse_args()
    try:
        if args.command == "rules":
            emitted = request_rules(args.output.resolve())
        elif args.command == "materialize":
            emitted = prepare(args.batch.resolve(), args.rules, args.admission)
        elif args.command == "verify":
            emitted = verify(args.batch.resolve(), args.stage)
        else:
            emitted = (predict if args.command == "predict" else score)(args.batch.resolve(), args.admission)
    except (OSError, RuntimeError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        parser.error(str(error))
    print(json.dumps({"path": str(emitted), "sha256": digest(emitted), "utc": utc()}))


if __name__ == "__main__":
    main()
