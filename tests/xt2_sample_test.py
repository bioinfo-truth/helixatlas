"""Non-panel fixtures for Issue #141. The frozen seed and inputs stay untouched."""

import json
import os
import shutil
import signal
import sys
import subprocess
from collections import Counter
from copy import deepcopy
from pathlib import Path
from time import perf_counter

import pytest

from helixatlas_path import xt2_sample
from helixatlas_path.xt2_sample import predict
from scripts import xt2_sample_run
from scripts.xt2_sample_contract import (
    CASE_RSS_KIB, CASE_SECONDS, GAP, PROTOTYPE, SCHEMA, TOTAL_SECONDS, decode_observation, digest, encoded, validate,
)
from scripts.xt2_sample_generate import freeze, panel
from scripts.xt2_sample_reference import audit_prediction, placement_scan, reference
from scripts.xt2_sample_run import (
    OUTPUT_RESERVE, RUN_SCHEMA, check_freeze, locked_versions, run_case, sandbox, schedule, source_hashes,
)
from scripts.xt2_sample_score import check_attempt, score

FIXTURE_SEED = 150137


@pytest.fixture(scope="module")
def samples():
    return panel(FIXTURE_SEED)


@pytest.mark.parametrize("arm", ["C", "D"])
def test_visible_and_open_explanations(samples, arm):
    complexity, depth = [], []
    equiv = []
    for _, payload, truth in samples:
        prediction, _ = predict(payload, arm)
        expected = reference(payload)
        label = truth["truth"] if truth["observability"] == "closed" else "unresolved"
        assert expected["label"] == label
        assert prediction["status"] == label
        assert audit_prediction(payload, json.loads(encoded(prediction)), expected)["closed"]
        assert prediction["possible_label_changing_unprocessed"] == []
        assert ("shape" in prediction) == (arm == "D")
        if truth["axis"] == "complexity":
            complexity.append((truth["stratum"], prediction["molecule_count"],
                               prediction["sphere"]["branch_vertices"], prediction["sphere"]["join_vertices"]))
        if truth["axis"] == "depth":
            depth.append((truth["stratum"], prediction))
        if truth["observability"] == "equivalent":
            equiv.append((payload, prediction))
        if truth["family"] == "low-frequency":
            assert sorted(len(starts) for starts in prediction["bracketed_start_support"].values())[0] == 3

    ordered = sorted(complexity)
    assert {item[1] for item in ordered} == {48}
    assert ordered[0][2] < ordered[1][2] < ordered[2][2]
    assert ordered[0][3] < ordered[1][3] < ordered[2][3]
    lookup = dict(depth)
    assert lookup["4x"]["molecule_count"] == lookup["4x_recurrent_starts"]["molecule_count"] == 20
    assert lookup["1x"]["skeleton_count"] == lookup["4x_recurrent_starts"]["skeleton_count"] == 5
    assert lookup["8x"]["skeleton_count"] == 40
    assert lookup["1x"]["hypotheses"] == lookup["8x"]["hypotheses"]
    assert all(next(iter(pred["paths"].values()))["observed_repeat_copies"] for pred in lookup.values())
    assert len({(pred["sphere"]["branch_vertices"], pred["sphere"]["join_vertices"])
                for pred in lookup.values()}) == 1
    assert len(equiv) == 2
    assert len({frozenset(Counter((row["r1"], row["r2"]) for row in payload["fragments"]).items())
                for payload, _ in equiv}) == 1
    for _, pred in equiv:
        assert any(len(choices) >= 3 for choices in pred["domains"].values())
        assert pred["reason"] == "both_compositions_feasible"


def test_replay_relabel_and_budget(samples):
    _, payload, _ = next(row for row in samples if row[2]["stratum"] == "1x")
    baseline, _ = predict(payload, "C")
    rows = payload["fragments"]
    replay, _ = predict(dict(payload, fragments=list(reversed(rows)) + [rows[0]]), "C")
    assert baseline == replay
    relabel, _ = predict(dict(payload, fragments=[
        dict(row, fragment_id=f"{index:032x}") for index, row in enumerate(rows)
    ]), "C")
    renamed = {row["fragment_id"]: f"{index:032x}" for index, row in enumerate(rows)}
    for segment in baseline["sphere"]["observed_segments"]:
        segment["molecules"] = sorted(renamed[identity] for identity in segment["molecules"])
    for key in ("status", "domains", "hypotheses", "sphere", "region_order"):
        assert baseline[key] == relabel[key]
    limited, _ = predict(payload, "C", max_checks=1)
    assert limited["status"] == "resource_unresolved"
    assert limited["reason"] == "verification_limit"
    assert limited["possible_label_changing_unprocessed"]
    with pytest.raises(ValueError, match="conflicting fragment replay"):
        validate(dict(payload, fragments=[*rows, dict(rows[0], r1="A" * 150)]))
    with pytest.raises(ValueError, match="duplicate observation field"):
        decode_observation(b'{"schema":"unknown","schema":"xt2-sample-m1b-v1"}')
    with pytest.raises(ValueError, match="unexpected input fields"):
        validate(dict(payload, strain_count=1))
    with pytest.raises(ValueError, match="unexpected fragment fields"):
        validate(dict(payload, fragments=[dict(rows[0], source_label="hidden")]))
    with pytest.raises(ValueError, match="overlap conflict"):
        predict(dict(payload, fragments=[dict(rows[0], r2="A" * 150)]), "C")


def test_open_explanations_survive_reversed_schedule_and_renamed_molecules(samples, monkeypatch):
    equivalent = [payload for _, payload, truth in samples if truth["observability"] == "equivalent"]
    control, _ = predict(equivalent[0], "C")

    def reversed_schedule(_fragments, regions, positions):
        assert set(positions) == set(regions)
        order = sorted(regions, reverse=True)
        return order, {key: {"priority": len(order) - index} for index, key in enumerate(order)}, {}

    monkeypatch.setattr("helixatlas_path.xt2_sample.shape_order", reversed_schedule)
    shape, _ = predict(equivalent[0], "D")
    remapped, _ = predict(equivalent[1], "D")
    assert shape["region_order"] == control["region_order"][::-1]
    assert shape["checks"] != control["checks"]
    assert sorted(shape["checks"], key=encoded) == sorted(control["checks"], key=encoded)
    for key in ("paths", "hypotheses", "domains", "start_support", "expansions", "structure_checks", "skipped"):
        assert control[key] == shape[key] == remapped[key]
    assert not shape["paths"]["one_with_repeat"]["observed_repeat_copies"]
    assert shape["paths"]["one_with_repeat"]["hypothetical_copy"]
    assert shape["paths"]["one_with_repeat"]["hypothetical_bridges"]
    assert all(len(choices) >= 2 for choices in shape["domains"].values())
    assert any(len(choices) == 3 for choices in shape["domains"].values())
    assert control["work"]["budget_used"] == shape["work"]["budget_used"]
    assert shape["candidate_states"] > len(shape["paths"])
    assert audit_prediction(equivalent[0], control, reference(equivalent[0]))["closed"]
    for payload, pred in ((equivalent[0], shape), (equivalent[1], remapped)):
        assert not audit_prediction(payload, pred, reference(payload))["closed"]

    capped, _ = predict(equivalent[0], "D", max_checks=shape["work"]["budget_used"] - 1)
    assert capped["status"] == "resource_unresolved"
    assert capped["work"]["budget_used"] == shape["work"]["budget_used"] - 1
    assert capped["checks"] == shape["checks"] and not capped["skipped"]
    assert capped["possible_label_changing_unprocessed"][0]["unfinished_witnesses_or_exclusions"]


def test_open_coordinates_are_charged_once_and_reused_for_shape(samples, monkeypatch):
    payload = next(payload for _, payload, truth in samples if truth["observability"] == "equivalent")
    original_verify = xt2_sample.verify_placements
    original_shape = xt2_sample.shape_order
    calls = []

    def counted_verify(track, fragment, *args, **kwargs):
        calls.append((track, fragment.fragment_id))
        return original_verify(track, fragment, *args, **kwargs)

    def billed_shape(fragments, regions, positions):
        before = list(calls)
        for key, groups in regions.items():
            for group in groups:
                assert positions[key][group.sequence]
                assert any(identity == group.fragments[0].fragment_id for _, identity in before)
        result = original_shape(fragments, regions, positions)
        assert calls == before
        return result

    monkeypatch.setattr(xt2_sample, "verify_placements", counted_verify)
    monkeypatch.setattr(xt2_sample, "shape_order", billed_shape)
    control, _ = predict(payload, "C")
    control_calls = Counter(calls)
    calls.clear()
    shaped, _ = predict(payload, "D")
    assert Counter(calls) == control_calls
    common_checks = [row for row in shaped["checks"] if row.get("purpose") == "island_coordinates"]
    assert common_checks == [row for row in control["checks"] if row.get("purpose") == "island_coordinates"]
    assert len(calls) == shaped["work"]["prototype_calls"] == 2 * len(common_checks)
    assert any(len(row["placements"]) > 1 for row in shaped["checks"] if row["path"] == "one_with_repeat")
    assert audit_prediction(payload, shaped, reference(payload))["closed"]
    for arm in "CD":
        calls.clear()
        limited, _ = predict(payload, arm, max_checks=1)
        assert limited["status"] == "resource_unresolved"
        assert limited["work"]["budget_used"] == 1
        assert "shape" not in limited and not calls

    fragment = xt2_sample.Fragment(**validate(payload)[0])
    (group,) = xt2_sample.skeletons([fragment])
    track = group.sequence + "N" * GAP + group.sequence
    # Supply a repeated track to exercise ambiguity in the coordinate cache itself.
    monkeypatch.setattr(xt2_sample, "joined_blocks", lambda *_: track)
    report = {"checks": [], "structure_checks": [], "expansions": [], "paths": {}}
    ledger = xt2_sample.CheckLedger(report, 1)
    calls.clear()
    _, cached = xt2_sample.prepare_open({group.sequence: [group]}, ledger, report)
    placements = cached[group.sequence][group.sequence]
    assert placements == list(placement_scan(track, *group.pair)) and len(placements) == 2
    assert report["checks"][0]["placements"] == placements
    assert report["checks"][0]["purpose"] == "island_coordinates"
    assert calls == [(track, fragment.fragment_id)]


@pytest.mark.parametrize("defect", [
    "missing-shape", "missing-region", "extra-region", "bad-order", "missing-priority", "extra-feature",
    "trajectory", "density_change", "paired_vector", "nan", "infinite", "not-numeric", "boolean",
    "wrong-sum", "rebalanced", "foreign-cloud",
])
def test_d_shape_requires_complete_features_derived_from_this_cloud(samples, defect):
    _, payload, _ = next(row for row in samples if row[2]["stratum"] == "2_carriers")
    pred, _ = predict(payload, "D")
    expected = reference(payload)
    assert audit_prediction(payload, pred, expected)["closed"]
    region, other = pred["region_order"]
    row = pred["shape"][region]
    if defect == "missing-shape":
        del pred["shape"]
    elif defect == "missing-region":
        del pred["shape"][region]
    elif defect == "extra-region":
        pred["shape"]["extra"] = row
    elif defect == "bad-order":
        pred["region_order"].reverse()
    elif defect == "extra-feature":
        row["extra"] = 0
    elif defect in {"trajectory", "density_change", "paired_vector", "missing-priority"}:
        del row["priority" if defect == "missing-priority" else defect]
    elif defect in {"nan", "infinite", "not-numeric", "boolean"}:
        row["trajectory"] = {"nan": float("nan"), "infinite": float("inf"),
                             "not-numeric": "1", "boolean": True}[defect]
    elif defect == "wrong-sum":
        row["priority"] += 1
    elif defect == "foreign-cloud":
        pred["shape"][region], pred["shape"][other] = pred["shape"][other], row
        pred["region_order"].reverse()
    else:
        row["trajectory"] += 0.125
        row["paired_vector"] -= 0.125
        row["priority"] = row["trajectory"] + row["density_change"] + row["paired_vector"]
    assert not audit_prediction(payload, pred, expected)["closed"]


def test_closed_slice_checks_spend_the_same_budget(samples):
    _, payload, _ = next(row for row in samples if row[2]["stratum"] == "4x_recurrent_starts")
    pred, _ = predict(payload, "C")
    assert pred["work"]["prototype_calls"] == 2
    assert pred["work"]["exact_pair_slices"] == len(pred["domains"]) - 2
    assert pred["work"]["reused_molecule_checks"] == 15
    assert not pred["skipped"]
    last_slice = pred["work"]["budget_used"] - 2
    limited, _ = predict(payload, "C", max_checks=last_slice)
    assert limited["status"] == "resource_unresolved"
    assert limited["work"]["budget_used"] == last_slice
    pending = limited["possible_label_changing_unprocessed"][0]["remaining_pair_obligations"]
    assert pending == [[pred["checks"][-1]["skeleton"], pred["checks"][-1]["path"]]]


@pytest.mark.parametrize("case", ["2_carriers", "same_observation"])
def test_independent_reference_rejects_incomplete_and_forged_certificates(samples, case):
    _, payload, _ = next(row for row in samples if row[2]["stratum"] == case)
    pred, _ = predict(payload, "C")
    expected = reference(payload)
    assert audit_prediction(payload, pred, expected)["closed"]
    mutations = [
        lambda p: p["checks"].clear(),
        lambda p: p["checks"].pop(1),
        lambda p: p["checks"].append(deepcopy(p["checks"][0])),
        lambda p: p["checks"][0].update(path="unexpected"),
        lambda p: p["checks"][0].update(witness_molecules=[]),
        lambda p: p["checks"][0]["placements"].append([9_000, 9_130, 280]),
        lambda p: p["checks"].append(dict(p["checks"][0], placements=[])),
        lambda p: p["structure_checks"].pop(),
        lambda p: p["expansions"].pop(),
        lambda p: p["work"].update(budget_used=0),
        lambda p: p.update(status="single"),
        lambda p: p["sphere"].update(expanded_seed_windows=0),
        lambda p: p["domains"].clear(),
        lambda p: next(iter(p["paths"].values())).update(observed_repeat_copies={"A" * 31: 2}),
    ]
    if pred["status"] == "unresolved":
        mutations.extend([
            lambda p: p.update(checks=[], skipped=[]),
            lambda p: p["skipped"].clear(),
            lambda p: p["skipped"].pop(0),
            lambda p: p["skipped"].append(deepcopy(p["skipped"][0])),
            lambda p: p["skipped"][0].update(path=p["checks"][0]["path"]),
            lambda p: p["skipped"][0].update(possible_label_effect=["single"]),
            lambda p: p["skipped"][-1]["requires"].pop(),
            lambda p: p["skipped"][-1].update(labels_retained=["single"]),
        ])
    else:
        mutations.extend([
            lambda p: p["skipped"].clear(),
            lambda p: p["skipped"].pop(),
            lambda p: p["skipped"][0]["skeletons"].pop(),
            lambda p: p["skipped"][0]["excluded_paths"].pop(),
            lambda p: p["skipped"][0]["excluded_paths"].append(p["skipped"][0]["source_path"]),
            lambda p: p["skipped"][0].update(skeletons=p["skipped"][1]["skeletons"]),
            lambda p: p["skipped"][0].update(reason="unobserved"),
            lambda p: p["skipped"][0].update(possible_label_effect=["single"]),
            lambda p: p["skipped"][0].update(pair_count=0),
            lambda p: p["skipped"].append(dict(p["checks"].pop(), possible_label_effect=[])),
        ])
        checked = {(row["skeleton"], row["path"]) for row in pred["checks"]}
        excluded = {(key, path) for row in pred["skipped"] for key in row["skeletons"]
                    for path in row["excluded_paths"]}
        assert not checked & excluded and checked | excluded == {
            (key, path) for key in pred["source_ledger"] for path in pred["paths"]
        }
        assert len(excluded) == pred["work"]["unverified_pair_obligations"]
    for mutate in mutations:
        fabricated = deepcopy(pred)
        mutate(fabricated)
        assert not audit_prediction(payload, fabricated, expected)["closed"]


def test_sandbox_has_anonymous_fds_and_no_score_mount(tmp_path):
    fixture = tmp_path / "scoring.json"
    fixture.write_text('{"secret": "fixture"}')
    command = sandbox("C", min(os.sched_getaffinity(0)))
    command[-2:] = [
        "import os, sys; from pathlib import Path; "
        "assert not Path(sys.argv[1]).exists(); "
        "assert not Path('/method/scripts/xt2_sample_generate.py').exists(); "
        "assert not Path('/method/scripts/xt2_sample_score.py').exists(); "
        "assert not Path('/method/.git').exists(); "
        "assert not Path('/home').exists()",
        str(fixture),
    ]
    subprocess.run(command, check=True)


def make_seal(output, planned, *, abort=None, elapsed=180.0):
    hashes = {path.name: digest(path.read_bytes()) for path in output.iterdir() if path.name != "seal.json"}
    data = {"schema": RUN_SCHEMA, "run": hashes, "execution_order": list(planned), "elapsed_s": elapsed,
            "abort": abort, "load_end": [0, 0, 0]}
    (output / "seal.json").write_bytes(encoded(data))


@pytest.fixture(scope="module")
def sealed_fixture(samples, tmp_path_factory):
    root = tmp_path_factory.mktemp("xt2_non_panel")
    source = root / "panel"
    freeze(source, FIXTURE_SEED)
    frozen = {
        "schema": SCHEMA, "base": PROTOTYPE, "input_manifest_sha256": digest((source / "manifest.json").read_bytes()),
        "scoring_sha256": digest((source / "scoring.json").read_bytes()), "sources": source_hashes(),
    }
    (source / "freeze.json").write_bytes(encoded(frozen))
    frozen, manifest = check_freeze(source)
    output = root / "run"
    output.mkdir()
    planned = dict(schedule(manifest))
    assert len(planned) == 66
    metadata = {
        "schema": RUN_SCHEMA, "commit": "0" * 40, "base": PROTOTYPE,
        "input_manifest_sha256": frozen["input_manifest_sha256"],
        "freeze_sha256": digest((source / "freeze.json").read_bytes()), "host": list(os.uname()),
        "cpu": min(os.sched_getaffinity(0)), "cpu_model": "fixture", "load_start": [0, 0, 0],
        "python": sys.version, "dependencies": locked_versions(), "threads": 1,
        "cold_start": "fresh process; shared OS page cache", "rss_poll_s": 0.01,
    }
    (output / "run.json").write_bytes(encoded(metadata))
    payloads = {identity: payload for identity, payload, _ in samples}
    cached = {}
    origin = perf_counter()
    dispatch = 0.0
    for index, (name, identity) in enumerate(planned.items()):
        out = output / name
        arm = identity["arm"]
        if index < 2:
            dispatch = perf_counter() - origin
            receipt = run_case(source / "input" / (identity["sample"] + ".json"), out, arm,
                               metadata["cpu"], identity["input_sha256"],
                               clock_origin=origin, dispatch=dispatch, remaining_bytes=3 * OUTPUT_RESERVE)
            assert receipt["failure"] is None, out.with_suffix(".stderr").read_text()
            assert receipt["tree_peak_rss_kib"] > 0 and receipt["wall_s"] > 0
            dispatch = float(int(receipt["decision_s"]) + 1)
        else:
            key = (identity["sample"], arm)
            if key not in cached:
                cached[key] = predict(payloads[key[0]], arm)
            prediction, costs = cached[key]
            metrics = dict(costs, import_s=0.1, read_decode_s=0.1, worker_rss_kib=400,
                           user_cpu_s=0.1, system_cpu_s=0.1)
            result = encoded({"prediction": prediction, "worker_metrics": metrics})
            out.with_suffix(".json").write_bytes(result)
            out.with_suffix(".stderr").write_bytes(b"")
            receipt = {
                "attempted": True, "failure": None, "prediction_sha256": digest(encoded(prediction)),
                "stdout_sha256": digest(result), "stderr_sha256": digest(b""), "wall_s": 1.0,
                "tree_peak_rss_kib": 500, "sampled_tree_peak_rss_kib": 500, "returncode": 0,
                "ingress_read_hash_s": 0.125, "durable_output_s": 0.125, "metrics": metrics,
                "phase": "parsed", "dispatch_s": dispatch, "output_started_s": dispatch + 0.875,
                "persisted_s": dispatch + 1.0, "decision_s": dispatch + 1.125,
            }
            dispatch += 2.0
        (output / (name + ".receipt")).write_bytes(encoded(receipt | identity))
    make_seal(output, planned)
    return source, output, planned


@pytest.fixture
def run_fixture(sealed_fixture, tmp_path, monkeypatch):
    source, original, planned = sealed_fixture
    output = tmp_path / "run"
    shutil.copytree(original, output)

    def fixture_revision(panel, frozen, manifest, commit):
        assert panel == source and frozen["base"] == PROTOTYPE and len(manifest) == 11
        if commit != "0" * 40:
            raise ValueError("invalid fixture run commit")

    monkeypatch.setattr("scripts.xt2_sample_score.check_revision", fixture_revision)
    return source, output, planned


def test_seal_read_only_scoring_on_fixture(run_fixture):
    source, output, _ = run_fixture
    before = {path: digest(path.read_bytes()) for path in output.iterdir()}
    result = score(source, output)
    assert result["quality_and_coverage_gate"]
    assert result["structure_family_n"] == 4
    assert result["summaries"]["C"]["counts"]["unresolved"] == 2
    assert result["paired_efficiency_by_family"]
    assert before == {path: digest(path.read_bytes()) for path in output.iterdir()}


@pytest.mark.parametrize("defect", [
    "missing-receipt", "missing-prediction", "missing-stderr", "extra-file", "forged-attempt", "fake-output",
    "wrong-input", "wrong-order", "wrong-repetition", "wrong-freeze", "wrong-commit", "wrong-metrics",
    "invalid-abort", "duplicate-field", "wrong-failure", "hash-mismatch", "case-wall-empty",
    "rss-without-watchdog", "wrong-phase", "success-after-deadline", "overlapping-dispatch",
])
def test_incomplete_or_forged_seal_cannot_open_scoring(run_fixture, defect, monkeypatch):
    source, output, planned = run_fixture
    first = next(reversed(planned)) if defect == "case-wall-empty" else next(iter(planned))
    receipt_path = output / (first + ".receipt")
    row = json.loads(receipt_path.read_bytes())
    if defect == "missing-receipt":
        receipt_path.unlink()
    elif defect == "missing-prediction":
        (output / (first + ".json")).unlink()
    elif defect == "missing-stderr":
        (output / (first + ".stderr")).unlink()
    elif defect == "extra-file":
        (output / "extra.json").write_bytes(b"{}")
    elif defect == "wrong-order":
        planned = list(reversed(planned))
    elif defect in {"wrong-freeze", "wrong-commit"}:
        path = output / "run.json"
        metadata = json.loads(path.read_bytes())
        metadata["freeze_sha256" if defect == "wrong-freeze" else "commit"] = "1" * 40
        path.write_bytes(encoded(metadata))
    else:
        if defect == "forged-attempt":
            row.pop("metrics")
        elif defect == "fake-output":
            fabricated = {"arm": row["arm"], "status": "single", "reason": "fake"}
            data = encoded({"worker_metrics": row["metrics"], "prediction": fabricated})
            row.update(stdout_sha256=digest(data), prediction_sha256=digest(encoded(fabricated)))
            (output / (first + ".json")).write_bytes(data)
        elif defect == "wrong-input":
            row["input_sha256"] = "0" * 64
        elif defect == "wrong-repetition":
            row["repetition"] = 1
        elif defect == "wrong-metrics":
            row["metrics"]["import_s"] += 1
        elif defect == "invalid-abort":
            row = planned[first] | {"attempted": False, "failure": "infrastructure_failure",
                                    "phase": "not_started", "dispatch_s": row["dispatch_s"]}
        elif defect == "wrong-failure":
            row["failure"] = "case_cpu_limit"
        elif defect == "case-wall-empty":
            dispatch = row["dispatch_s"]
            row.update(failure="case_wall_limit", wall_s=31, output_started_s=dispatch + 30.875,
                       persisted_s=dispatch + 31, decision_s=dispatch + 31.125,
                       stdout_sha256=digest(b""), prediction_sha256=None, metrics={})
            (output / (first + ".json")).write_bytes(b"")
        elif defect == "rss-without-watchdog":
            row.update(failure="case_rss_limit", sampled_tree_peak_rss_kib=CASE_RSS_KIB + 1,
                       tree_peak_rss_kib=CASE_RSS_KIB + 1)
        elif defect == "wrong-phase":
            row.update(phase="exit", failure="worker_failure", returncode=1)
        elif defect == "success-after-deadline":
            row["decision_s"] = TOTAL_SECONDS + 1
        elif defect == "overlapping-dispatch":
            row["decision_s"] = 100
        receipt_path.write_bytes(encoded(row))
        if defect == "duplicate-field":
            receipt_path.write_bytes(receipt_path.read_bytes().replace(b'{"arm":', b'{"arm":"C","arm":', 1))
    make_seal(output, planned, elapsed=TOTAL_SECONDS + 100 if defect == "success-after-deadline" else 180)
    if defect == "hash-mismatch":
        receipt_path.write_bytes(b"tampered")

    open_file = Path.open

    def guard(path, *args, **kwargs):
        if path == source / "scoring.json":
            pytest.fail("scoring content opened before rejecting the invalid seal")
        return open_file(path, *args, **kwargs)

    monkeypatch.setattr(Path, "open", guard)
    with pytest.raises(ValueError, match="invalid worker output envelope|Expecting value"
                       if defect == "case-wall-empty" else None):
        score(source, output)


def test_complete_infrastructure_failure_and_abort_stays_in_denominator(run_fixture):
    source, output, planned = run_fixture
    for index, (name, identity) in enumerate(planned.items()):
        receipt = output / (name + ".receipt")
        prediction, stderr = (output / (name + ext) for ext in (".json", ".stderr"))
        if index == 0:
            prediction.write_bytes(b"")
            stderr.write_bytes(b"fixture worker failure")
            row = json.loads(receipt.read_bytes())
            row.update(returncode=1, stdout_sha256=digest(b""), stderr_sha256=digest(stderr.read_bytes()),
                       phase="exit", tree_peak_rss_kib=row["sampled_tree_peak_rss_kib"],
                       failure="worker_failure", prediction_sha256=None, metrics={})
            dispatch = row["decision_s"] + 1
        else:
            prediction.unlink()
            stderr.unlink()
            row = identity | {"attempted": False, "failure": "infrastructure_failure",
                              "phase": "not_started", "dispatch_s": dispatch}
        receipt.write_bytes(encoded(row))
    make_seal(output, planned, abort="infrastructure_failure")
    result = score(source, output)
    assert not result["quality_and_coverage_gate"]
    assert result["paired_efficiency_by_family"] is None
    assert sum(len(case["arms"][arm]["repeats"]) for case in result["cases"] for arm in "CD") == 66
    assert all(result["summaries"][arm]["certified_cases"] == 0 for arm in "CD")


@pytest.mark.parametrize(("scenario", "phase", "failure"), [
    ("success", "parsed", None),
    ("spawn-error", "start", "worker_start_failure"),
    ("exit-partial", "exit", "worker_failure"),
    ("exit-cpu", "exit", "case_cpu_limit"),
    ("exit-file", "exit", "case_file_limit"),
    ("parse-invalid", "parse", "invalid_worker_output"),
    ("parsed-rss", "parsed", "case_rss_limit"),
    ("parsed-case-wall", "parsed", "case_wall_limit"),
    ("parsed-total-wall", "parsed", "total_wall_limit"),
    ("watchdog-rss", "watchdog", "case_rss_limit"),
    ("watchdog-case-first", "watchdog", "case_wall_limit"),
    ("watchdog-total-first", "watchdog", "total_wall_limit"),
    ("watchdog-storage", "watchdog", "total_storage_limit"),
])
def test_runner_phases_match_sealed_receipt_contract(sealed_fixture, tmp_path, monkeypatch, scenario, phase, failure):
    panel_path, run_path, planned = sealed_fixture
    name, identity = next(iter(planned.items()))
    arm = identity["arm"]
    sample = panel_path / "input" / (identity["sample"] + ".json")
    result = json.loads((run_path / (name + ".json")).read_bytes())
    if scenario == "parsed-rss":
        result["worker_metrics"]["worker_rss_kib"] = CASE_RSS_KIB + 1
    stdout, stderr = encoded(result), b""
    if scenario == "watchdog-storage":
        stdout = stderr = b"x" * (OUTPUT_RESERVE // 2 + 1)
    elif scenario == "exit-partial":
        stdout, stderr = b'{"predic', b"worker stopped"
    elif scenario == "parse-invalid" or scenario == "watchdog-case-first":
        stdout = b""

    dispatch = {
        "parsed-total-wall": TOTAL_SECONDS - 3,
        "watchdog-case-first": TOTAL_SECONDS - CASE_SECONDS - 1,
        "watchdog-total-first": TOTAL_SECONDS - 1,
    }.get(scenario, 10)
    now = dispatch
    sampled_peak = CASE_RSS_KIB + 1 if scenario == "watchdog-rss" else 400
    returncode = {"exit-partial": 1, "exit-cpu": -signal.SIGXCPU, "exit-file": 128 + signal.SIGXFSZ}.get(scenario, 0)
    signals = []
    saved_sync = xt2_sample_run.sync_file
    saved_output = xt2_sample_run.worker_output

    class FixtureProcess:
        pid = 1234

        def __init__(self, _command, *, stdin, stdout, stderr, start_new_session):
            assert start_new_session
            if scenario == "spawn-error":
                raise OSError(2, "fixture launch failure")
            os.write(stdout.fileno(), worker_stdout)
            os.write(stderr.fileno(), worker_stderr)
            self.returncode = returncode

        def poll(self):
            nonlocal now
            now = {
                "watchdog-case-first": TOTAL_SECONDS + 1,
                "watchdog-total-first": dispatch + CASE_SECONDS + 1,
            }.get(scenario, dispatch + 1)
            return None if phase == "watchdog" else self.returncode

        def wait(self):
            if scenario != "watchdog-case-first":
                self.returncode = -signal.SIGKILL
            return self.returncode

    def kill(pid, sent_signal):
        signals.append((pid, sent_signal))
        if scenario == "watchdog-case-first":
            raise ProcessLookupError

    def sync(path, data):
        nonlocal now
        saved_sync(path, data)
        now += 15 if scenario == "parsed-case-wall" else 0.5

    def parse(data, arm):
        nonlocal now
        if scenario == "parsed-total-wall":
            now += 2
        return saved_output(data, arm)

    worker_stdout, worker_stderr = stdout, stderr
    monkeypatch.setattr(xt2_sample_run, "perf_counter", lambda: now)
    monkeypatch.setattr(xt2_sample_run.subprocess, "Popen", FixtureProcess)
    monkeypatch.setattr(xt2_sample_run, "sync_file", sync)
    monkeypatch.setattr(xt2_sample_run, "worker_output", parse)
    monkeypatch.setattr(xt2_sample_run, "tree_rss", lambda _: sampled_peak)
    monkeypatch.setattr(xt2_sample_run.os, "killpg", kill)

    out = tmp_path / name
    remaining = 2 * OUTPUT_RESERVE
    row = run_case(sample, out, arm, 0, identity["input_sha256"],
                   clock_origin=0, dispatch=dispatch, remaining_bytes=remaining)
    assert (row["phase"], row["failure"]) == (phase, failure)
    assert (row["prediction_sha256"] is not None) == (phase == "parsed")
    assert (row["metrics"] != {}) == (phase == "parsed")
    assert signals == ([(FixtureProcess.pid, signal.SIGKILL)] if phase == "watchdog" else [])
    if scenario == "watchdog-case-first":
        assert row["returncode"] == 0 and row["watchdog_signal"] == "process_gone"
    if phase == "watchdog" and scenario != "watchdog-case-first":
        assert row["returncode"] == -signal.SIGKILL and row["watchdog_signal"] == "sent"

    def artifact(name, limit):
        data = (tmp_path / name).read_bytes()
        assert len(data) <= limit
        return data

    check_attempt(name, row, artifact, now, remaining)
    assert (row["prediction"] is not None) == (failure is None)
    if scenario == "watchdog-storage":
        with pytest.raises(ValueError, match="watchdog limit"):
            check_attempt(name, row | {"watchdog_output_bytes": 0}, artifact, now, remaining)
    if scenario == "watchdog-total-first":
        with pytest.raises(ValueError, match="watchdog limit"):
            check_attempt(name, row | {"failure": "case_wall_limit"}, artifact, now, remaining)
    if scenario == "watchdog-case-first":
        with pytest.raises(ValueError, match="watchdog limit"):
            check_attempt(name, row | {"failure": "total_wall_limit"}, artifact, now, remaining)
    if scenario == "parsed-rss":
        with pytest.raises(ValueError, match="watchdog sampling"):
            check_attempt(name, row | {"sampled_tree_peak_rss_kib": CASE_RSS_KIB + 1}, artifact, now, remaining)


def test_real_watchdog_kill_preserves_failed_artifacts(sealed_fixture, tmp_path, monkeypatch):
    panel_path, _, planned = sealed_fixture
    name, identity = next(iter(planned.items()))
    monkeypatch.setattr(xt2_sample_run, "sandbox", lambda *_: [
        sys.executable, "-B", "-c", "import time; time.sleep(5)",
    ])
    sample = panel_path / "input" / (identity["sample"] + ".json")
    dispatch = TOTAL_SECONDS - 0.001
    origin = perf_counter() - dispatch
    remaining = 2 * OUTPUT_RESERVE
    row = run_case(sample, tmp_path / name, identity["arm"], 0, identity["input_sha256"],
                   clock_origin=origin, dispatch=dispatch, remaining_bytes=remaining)
    assert (row["phase"], row["failure"], row["returncode"], row["watchdog_signal"]) == (
        "watchdog", "total_wall_limit", -signal.SIGKILL, "sent",
    )
    check_attempt(name, row, lambda name, _: (tmp_path / name).read_bytes(), perf_counter() - origin, remaining)
    assert row["prediction"] is None


@pytest.mark.parametrize("storage_exhausted", [False, True])
def test_unstarted_batch_limit_matches_dispatch_and_prior_artifacts(run_fixture, monkeypatch, storage_exhausted):
    source, output, planned = run_fixture
    reason = "total_storage_limit" if storage_exhausted else "total_wall_limit"
    dispatch = 1 if storage_exhausted else TOTAL_SECONDS
    for name, identity in planned.items():
        for extension in (".json", ".stderr"):
            (output / (name + extension)).unlink()
        (output / (name + ".receipt")).write_bytes(encoded(identity | {
            "attempted": False, "failure": reason, "phase": "not_started", "dispatch_s": dispatch,
        }))
    if storage_exhausted:
        monkeypatch.setattr("scripts.xt2_sample_score.RUN_BYTES", 2 * OUTPUT_RESERVE)
    make_seal(output, planned, abort=reason, elapsed=dispatch + 1)
    result = score(source, output)
    assert not result["quality_and_coverage_gate"]
    assert sum(len(case["arms"][arm]["repeats"]) for case in result["cases"] for arm in "CD") == 66
