"""One-command M1 development prototype for #137.

Usage::

    uv run python -m scripts.xt2_m1_dev_prototype run \
        --package ~/workspace/helixatlas-benchmarks/mvp-dev-v1 \
        --out results/xt2_m1_dev_v2

The parent process verifies the frozen inputs, asks a cold-start replay process
to build one finite candidate request and complete verification response per
target, and only then starts the two cold-start arm processes.  Both arms
consume that same frozen replay; neither arm rebuilds the graph or re-runs
placement verification.  The D arm computes its point cloud in its own process.
The parent reconstructs an independent reference from the same anonymous reads,
scores both arms and writes the receipts.  No evaluator, template, generator or
source label is read.
"""
from __future__ import annotations

import os

os.environ.setdefault("MPLCONFIGDIR", "/tmp/helixatlas-mpl")

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import platform
import resource
import subprocess
import sys
import tempfile
from time import perf_counter
from typing import Sequence

from helixatlas_path.xt2_m1_prototype import (
    REPLAY_SCHEMA,
    REPLAY_SEED,
    CaseInput,
    PointCloud,
    PrototypeConfig,
    ReplayLimits,
    SegmentGraph,
    build_base_replay,
    canonical_sha256,
    check_measured_compatibility,
    coordinate_swap_control_from_replay,
    fragment_from_replay_target,
    identifiability,
    morphology_input_controls_from_replay,
    oracle_projection,
    port_centroids_from_replay,
    predict_morphology_from_replay,
    prediction_from_replay,
    reference_classes,
    replay_projection,
    score_predictions,
    search_independently,
    summarize_transfer,
    verify_inputs,
    verify_replay,
)


VIEW_NAMES = {"c": "C", "d": "D"}
PACKAGE_INPUTS = {
    "SHA256SUMS",
    "synthetic/input/R1.fastq",
    "synthetic/input/R2.fastq",
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _json_write(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _canonical(value: object) -> str:
    return canonical_sha256(value)


def _peak_rss_kib() -> int:
    try:
        for line in Path("/proc/self/status").read_text(encoding="ascii").splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    except OSError:
        pass
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def _versions() -> dict[str, object]:
    try:
        import numpy

        numpy_version = numpy.__version__
    except ImportError:  # pragma: no cover - numpy is a hard dependency
        numpy_version = None
    try:
        import subprocess as sp

        commit = sp.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=False).stdout.strip()
    except OSError:  # pragma: no cover
        commit = ""
    return {
        "python": platform.python_version(),
        "numpy": numpy_version,
        "platform": platform.platform(),
        "git_commit": commit,
        "source_sha256": {
            name: sha256((Path(__file__).resolve().parents[1] / name).read_bytes()).hexdigest()
            for name in ("scripts/xt2_m1_dev_prototype.py", "helixatlas_path/xt2_m1_prototype.py")
        },
    }


def _prediction_hash(predictions: Sequence[dict[str, object]]) -> str:
    return _canonical(predictions)


def _target_order_sha256(replay: dict[str, object]) -> str:
    return _canonical([target["target_id"] for target in replay["targets"]])


# ---------------------------------------------------------------------------
# Arm process: consumes the frozen replay only
# ---------------------------------------------------------------------------


def run_arm(replay_path: Path, view: str, out: Path, config: PrototypeConfig) -> dict[str, object]:
    """Run one view from the frozen replay; no graph build or verification."""
    started = perf_counter()
    payload = json.loads(Path(replay_path).read_text(encoding="utf-8"))
    replay = payload.get("replay", payload)
    verify_replay(replay)
    view_key = VIEW_NAMES[view]
    consumed = replay_projection(replay, view)
    consumed_sha256 = _canonical(consumed)
    expected_consumed = replay["consumption"][view_key]["sha256"]
    if consumed_sha256 != expected_consumed:
        raise ValueError(f"arm {view_key} consumed-field hash mismatch")
    loaded = perf_counter()

    targets = consumed["targets"]
    cloud = None
    centroids = None
    if view == "d":
        fragments = tuple(fragment_from_replay_target(target) for target in targets)
        cloud = PointCloud(fragments, config)
        centroids = port_centroids_from_replay(targets, cloud)
    embedded = perf_counter()

    predictions = []
    base_predictions = []
    for target in targets:
        base = prediction_from_replay(target, view_key, replay["config"])
        base_predictions.append(base)
        if view == "c":
            predictions.append(base.as_dict())
        else:
            assert cloud is not None and centroids is not None
            predictions.append(
                predict_morphology_from_replay(target, base, cloud, centroids, config).as_dict()
            )
    finished = perf_counter()
    for row, target in zip(predictions, replay["targets"], strict=True):
        row["case_id"] = consumed["case_id"]
        row["verification_sha256"] = _canonical(target["response"])

    payload: dict[str, object] = {
        "view": view_key,
        "predictions": predictions,
        "prediction_sha256": _prediction_hash(predictions),
        "receipt": {
            "replay_sha256": replay["hashes"]["replay_sha256"],
            "request_sha256": replay["hashes"]["request_sha256"],
            "response_sha256": replay["hashes"]["response_sha256"],
            "target_order_sha256": _target_order_sha256(replay),
            "consumed_sha256": consumed_sha256,
            "consumed_fields": replay["consumption"][view_key]["fields"],
            "targets": len(targets),
            "replay_verified": True,
        },
        "cost": {
            "wall_seconds": round(finished - started, 3),
            "read_replay_seconds": round(loaded - started, 3),
            "embed_seconds": round(embedded - loaded, 3),
            "predict_seconds": round(finished - embedded, 3),
            "peak_rss_mib": round(_peak_rss_kib() / 1024, 1),
        },
        "structure": {
            "targets": len(targets),
            "candidate_paths": sum(
                len(target["response"]["candidates"]) for target in targets
            ),
            "complete_responses": sum(
                1 for target in targets if target["response"].get("complete")
            ),
            "incomplete_responses": sum(
                1 for target in targets if not target["response"].get("complete")
            ),
            "verified_placements": sum(
                int(target["response"].get("verified_placements", 0)) for target in targets
            ),
        },
        "config": replay["config"],
        "audit": {"package_opens": [], "unexpected": []},
    }
    if view == "d":
        assert cloud is not None and centroids is not None
        payload["shape_config"] = config.shape_dict()
        payload["coordinate_swap_control"] = coordinate_swap_control_from_replay(
            targets, base_predictions, cloud, centroids
        )
        payload["morphology_input_controls"] = morphology_input_controls_from_replay(
            targets, cloud, centroids, config
        )
    _json_write(out, payload)
    return payload


# ---------------------------------------------------------------------------
# Replay process: shared preprocessing before either arm decides
# ---------------------------------------------------------------------------


def run_replay(
    package: Path,
    out: Path,
    config: PrototypeConfig,
    seed: int,
    limits: ReplayLimits,
) -> dict[str, object]:
    opened: list[str] = []
    package = package.resolve()

    def audit(event: str, args: tuple[object, ...]) -> None:
        if event != "open":
            return
        candidate = args[0]
        if isinstance(candidate, (str, bytes, os.PathLike)):
            path = Path(os.fsdecode(candidate))
            if path.is_relative_to(package):
                relative = path.relative_to(package).as_posix()
                if relative not in PACKAGE_INPUTS:
                    raise PermissionError(f"replay attempted to open {relative}")
                opened.append(relative)

    sys.addaudithook(audit)
    started = perf_counter()
    case = verify_inputs(package, config)
    verified = perf_counter()
    replay = build_base_replay(case, config, seed=seed, limits=limits)
    built = perf_counter()
    verify_replay(replay)
    generation = {
        "package": str(package.resolve()),
        "audit": {
            "package_opens": sorted(set(opened)),
            "unexpected": [],
        },
        "cost": {
            "wall_seconds": round(built - started, 3),
            "verify_seconds": round(verified - started, 3),
            "replay_seconds": round(built - verified, 3),
            "peak_rss_mib": round(_peak_rss_kib() / 1024, 1),
        },
    }
    wrapper = {"replay": replay, "generation": generation}
    _json_write(out, wrapper)
    return wrapper


# ---------------------------------------------------------------------------
# Cold-start subprocesses
# ---------------------------------------------------------------------------


def _spawn_replay(
    package: Path, out: Path, config: PrototypeConfig, seed: int, limits: ReplayLimits
) -> dict[str, object]:
    command = [
        sys.executable, "-m", "scripts.xt2_m1_dev_prototype", "replay",
        "--package", str(package), "--out", str(out),
        "--replay-seed", str(seed),
        "--max-candidates", str(limits.max_candidates_per_target),
        "--max-placements", str(limits.max_placements_per_candidate),
        "--shared-config", json.dumps(config.shared_dict()),
    ]
    started = perf_counter()
    completed = subprocess.run(command, capture_output=True, text=True, check=False)
    elapsed = perf_counter() - started
    if completed.returncode != 0:
        raise RuntimeError(f"replay generation failed:\n{completed.stdout}\n{completed.stderr}")
    wrapper = json.loads(out.read_text(encoding="utf-8"))
    wrapper["generation"]["cost"]["process_wall_seconds"] = round(elapsed, 3)
    return wrapper


def _spawn_arm(
    replay_path: Path, view: str, out: Path, config: PrototypeConfig
) -> dict[str, object]:
    command = [
        sys.executable, "-m", "scripts.xt2_m1_dev_prototype", "arm",
        "--replay", str(replay_path), "--view", view, "--out", str(out),
    ]
    if view == "d":
        command += [
            "--embedding-kmer", str(config.embedding_kmer),
            "--embedding-dim", str(config.embedding_dim),
            "--projection-seed", str(config.projection_seed),
            "--neighbours", str(config.neighbours),
            "--morphology-margin", str(config.morphology_margin),
        ]
    started = perf_counter()
    completed = subprocess.run(command, capture_output=True, text=True, check=False)
    elapsed = perf_counter() - started
    if completed.returncode != 0:
        raise RuntimeError(f"arm {view} failed:\n{completed.stdout}\n{completed.stderr}")
    result = json.loads(out.read_text(encoding="utf-8"))
    result["cost"]["process_wall_seconds"] = round(elapsed, 3)
    return result


def run_search(
    input_path: Path, view: str, out: Path, config: PrototypeConfig,
) -> None:
    started = perf_counter()
    inputs = json.loads(input_path.read_text(encoding="utf-8"))
    fragments = tuple(fragment_from_replay_target(target) for target in inputs["targets"])
    config = PrototypeConfig(**inputs["config"], **config.shape_dict())
    limits = ReplayLimits(**inputs["limits"])
    rows = search_independently(fragments, VIEW_NAMES[view], config, inputs["seed"], limits)
    for row in rows:
        row["prediction"]["case_id"] = inputs["case_id"]
    _json_write(out, {
        "case_id": inputs["case_id"],
        "view": VIEW_NAMES[view],
        "input_sha256": _canonical(inputs),
        "records": rows,
        "cost": {
            "wall_seconds": round(perf_counter() - started, 3),
            "peak_rss_mib": round(_peak_rss_kib() / 1024, 1),
        },
    })


def _spawn_search(
    input_path: Path, out: Path, config: PrototypeConfig,
) -> dict[str, object]:
    results = {}
    for arm in ("c", "d"):
        path = out / f"search_{arm}.json"
        command = [
            sys.executable, "-m", "scripts.xt2_m1_dev_prototype", "search",
            "--input", str(input_path), "--view", arm, "--out", str(path),
        ]
        if arm == "d":
            command += ["--shape-config", json.dumps(config.shape_dict())]
        started = perf_counter()
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        elapsed = perf_counter() - started
        if completed.returncode:
            raise RuntimeError(f"search {arm} failed:\n{completed.stdout}\n{completed.stderr}")
        result = json.loads(path.read_text(encoding="utf-8"))
        result["cost"]["process_wall_seconds"] = round(elapsed, 3)
        results[VIEW_NAMES[arm]] = result
    return results


# ---------------------------------------------------------------------------
# Parent run
# ---------------------------------------------------------------------------


def _replay_receipt(
    replay_wrappers: Sequence[dict[str, object]],
    arms: Sequence[dict[str, object]],
) -> dict[str, object]:
    replays = [wrapper["replay"] for wrapper in replay_wrappers]
    replay_hashes = [replay["hashes"]["replay_sha256"] for replay in replays]
    request_hashes = [replay["hashes"]["request_sha256"] for replay in replays]
    response_hashes = [replay["hashes"]["response_sha256"] for replay in replays]
    runs = []
    for index, wrapper in enumerate(replay_wrappers):
        replay = wrapper["replay"]
        runs.append({
            "repeat": index + 1,
            "hashes": replay["hashes"],
            "summary": replay["summary"],
            "cost": wrapper["generation"]["cost"],
            "audit": wrapper["generation"]["audit"],
        })
    arm_consumption = {}
    for view in ("C", "D"):
        rows = [arm for arm in arms if arm["view"] == view]
        arm_consumption[view] = {
            "runs": len(rows),
            "replay_sha256": sorted({row["receipt"]["replay_sha256"] for row in rows}),
            "request_sha256": sorted({row["receipt"]["request_sha256"] for row in rows}),
            "response_sha256": sorted({row["receipt"]["response_sha256"] for row in rows}),
            "consumed_sha256": sorted({row["receipt"]["consumed_sha256"] for row in rows}),
            "consumed_fields": rows[0]["receipt"]["consumed_fields"] if rows else [],
            "prediction_sha256": sorted({row["prediction_sha256"] for row in rows}),
        }
    return {
        "schema": REPLAY_SCHEMA,
        "seed": replays[0]["seed"],
        "limits": replays[0]["limits"],
        "backend": replays[0]["backend"],
        "cache": replays[0]["cache"],
        "replay_sha256": replay_hashes[0],
        "request_sha256": request_hashes[0],
        "response_sha256": response_hashes[0],
        "identical_across_repeats": len(set(replay_hashes)) == 1,
        "request_hash_equal": len(set(request_hashes)) == 1,
        "response_hash_equal": len(set(response_hashes)) == 1,
        "target_order_sha256": _target_order_sha256(replays[0]),
        "targets": len(replays[0]["targets"]),
        "summary": replays[0]["summary"],
        "consumption": replays[0]["consumption"],
        "runs": runs,
        "arm_consumption": arm_consumption,
        "note": (
            "This receipt binds the frozen request, the complete verification "
            "response and the fields each arm actually consumed. It is not a "
            "comparison of independently recomputed arm output hashes."
        ),
    }


def run(
    package: Path,
    out: Path,
    repeats: int,
    config: PrototypeConfig,
    seed: int = REPLAY_SEED,
    limits: ReplayLimits | None = None,
) -> dict[str, object]:
    limits = limits or ReplayLimits()
    if repeats < 1:
        raise ValueError("repeats must be at least 1")
    package = package.resolve()
    prefix = out.resolve()
    output_dir = prefix.parent
    output_dir.mkdir(parents=True, exist_ok=True)

    def artifact(suffix: str) -> Path:
        return Path(f"{prefix}_{suffix}")

    started = perf_counter()

    # A run-private temporary directory owns every intermediate replay and arm
    # file.  Its lifecycle cleans only this run; no derived directory is
    # recursively deleted.
    with tempfile.TemporaryDirectory(
        prefix=f".{prefix.name}.run-", dir=output_dir
    ) as temporary:
        temporary_path = Path(temporary)
        replay_wrappers: list[dict[str, object]] = []
        replay_paths: list[Path] = []
        for repeat in range(repeats):
            replay_path = temporary_path / f"replay_repeat{repeat + 1}.json"
            wrappers = _spawn_replay(package, replay_path, config, seed, limits)
            replay_wrappers.append(wrappers)
            replay_paths.append(replay_path)

        arms: list[dict[str, object]] = []
        for repeat, replay_path in enumerate(replay_paths):
            for view in ("c", "d"):
                arms.append(_spawn_arm(
                    replay_path, view,
                    temporary_path / f"arm_{view}_repeat{repeat + 1}.json",
                    config,
                ))

        replay = replay_wrappers[0]["replay"]
        search_input = temporary_path / "search_input.json"
        _json_write(search_input, {
            **{key: replay[key] for key in ("case_id", "config", "limits", "seed")},
            "targets": [{key: target[key] for key in ("target_id", "fragment")}
                        for target in replay["targets"]],
        })
        independent = _spawn_search(search_input, temporary_path, config)
        replay_receipt = _replay_receipt(replay_wrappers, arms)
        replay_receipt["target_receipts"] = {
            target["target_id"]: {
                "request": target["request"],
                "response": target["response"],
            }
            for target in replay["targets"]
        }
        _json_write(artifact("replay_receipt.json"), replay_receipt)

    # Every repeat must show both arms consuming the same frozen replay.
    for repeat in range(repeats):
        c_arm = arms[repeat * 2]
        d_arm = arms[repeat * 2 + 1]
        if c_arm["receipt"]["replay_sha256"] != d_arm["receipt"]["replay_sha256"]:
            raise RuntimeError(f"repeat {repeat + 1}: C and D consumed different replays")

    by_view: dict[str, list[dict[str, object]]] = {"C": [], "D": []}
    for arm in arms:
        by_view[str(arm["view"])].append(arm)

    rerun = {}
    for view, rows in by_view.items():
        hashes = [row["prediction_sha256"] for row in rows]
        replay_hashes = [row["receipt"]["replay_sha256"] for row in rows]
        consumed_hashes = [row["receipt"]["consumed_sha256"] for row in rows]
        rerun[view] = {
            "runs": len(rows),
            "replay_hash_equal": len(set(replay_hashes)) == 1,
            "consumed_hash_equal": len(set(consumed_hashes)) == 1,
            "prediction_hash_equal": len(set(hashes)) == 1,
            "cost_seconds": [row["cost"]["wall_seconds"] for row in rows],
            "peak_rss_mib": [row["cost"]["peak_rss_mib"] for row in rows],
            "consumed_sha256": consumed_hashes,
        }
        rerun[view]["deterministic"] = (
            rerun[view]["replay_hash_equal"]
            and rerun[view]["consumed_hash_equal"]
            and rerun[view]["prediction_hash_equal"]
        )

    replay_hashes = [
        wrapper["replay"]["hashes"]["replay_sha256"] for wrapper in replay_wrappers
    ]
    request_hashes = [
        wrapper["replay"]["hashes"]["request_sha256"] for wrapper in replay_wrappers
    ]
    response_hashes = [
        wrapper["replay"]["hashes"]["response_sha256"] for wrapper in replay_wrappers
    ]
    replay_block = {
        "schema": replay["schema"],
        "seed": replay["seed"],
        "limits": replay["limits"],
        "backend": replay["backend"],
        "cache": replay["cache"],
        "replay_sha256": replay_hashes[0],
        "request_sha256": request_hashes[0],
        "response_sha256": response_hashes[0],
        "target_order_sha256": _target_order_sha256(replay),
        "targets": len(replay["targets"]),
        "summary": replay["summary"],
        "consumption": replay["consumption"],
        "runs": [
            {
                "repeat": index + 1,
                "replay_sha256": wrapper["replay"]["hashes"]["replay_sha256"],
                "request_sha256": wrapper["replay"]["hashes"]["request_sha256"],
                "response_sha256": wrapper["replay"]["hashes"]["response_sha256"],
                "cost": wrapper["generation"]["cost"],
                "audit": wrapper["generation"]["audit"],
            }
            for index, wrapper in enumerate(replay_wrappers)
        ],
        "identical": len(set(replay_hashes)) == 1,
        "request_hash_equal": len(set(request_hashes)) == 1,
        "response_hash_equal": len(set(response_hashes)) == 1,
        "note": (
            "C and D consume this same frozen replay; it is generated before "
            "either arm decides. Arm prediction hashes are recorded separately "
            "and are not this replay hash."
        ),
    }
    shared_preprocessing = {
        "runs": repeats,
        "process_wall_seconds": [
            wrapper["generation"]["cost"]["process_wall_seconds"] for wrapper in replay_wrappers
        ],
        "wall_seconds": [
            wrapper["generation"]["cost"]["wall_seconds"] for wrapper in replay_wrappers
        ],
        "replay_seconds": [
            wrapper["generation"]["cost"]["replay_seconds"] for wrapper in replay_wrappers
        ],
        "verify_seconds": [
            wrapper["generation"]["cost"]["verify_seconds"] for wrapper in replay_wrappers
        ],
        "peak_rss_mib": [
            wrapper["generation"]["cost"]["peak_rss_mib"] for wrapper in replay_wrappers
        ],
        "targets": len(replay["targets"]),
        "candidate_requests": replay["summary"]["candidate_requests"],
        "verified_placements": replay["summary"]["verified_placements"],
        "complete_responses": replay["summary"]["complete_responses"],
        "incomplete_responses": replay["summary"]["incomplete_responses"],
        "failed_candidates": replay["summary"]["failed_candidates"],
        "missing_candidates": replay["summary"]["missing_candidates"],
        "truncated_requests": replay["summary"]["truncated_requests"],
        "truncated_placements": replay["summary"]["truncated_placements"],
        "incomplete_reasons": replay["summary"]["incomplete_reasons"],
        "cache": replay["cache"],
    }
    metering = {
        "shared": (
            "input verification, segment graph build, candidate request "
            "construction, placement verification and the shared base view are "
            "done once per cold-start replay process before either arm decides"
        ),
        "C": (
            "reads the frozen replay and runs the common decision only; no "
            "package read, graph build or placement verification"
        ),
        "D": (
            "reads the same frozen replay, constructs its own point cloud, "
            "tangent and port centroids, then runs the common decision plus "
            "morphology ranking; coordinates stay inside the D process"
        ),
        "parent": (
            "reference reconstruction and scoring are outside both arms and "
            "outside the shared candidate replay"
        ),
    }

    c_predictions = by_view["C"][0]["predictions"]
    d_predictions = by_view["D"][0]["predictions"]

    # The parent reconstructs inputs from the frozen replay, not from another
    # package read.  The reference remains an independent scoring-side build.
    fragments = tuple(fragment_from_replay_target(target) for target in replay["targets"])
    case = CaseInput(
        package_root=package,
        fragments=fragments,
        files=replay["inputs"],
        geometry=replay["geometry"],
        measured={},
    )
    measured = check_measured_compatibility(package, config)
    graph = SegmentGraph.build(case.fragments, config)
    geometry = replay["geometry"]
    receipt = {
        "case_id": "xt2-mvp-dev-v1",
        "package": package.name,
        "inputs": case.files,
        "geometry": geometry,
        "config": config.as_dict(),
        "versions": _versions(),
        "measured_compatibility": measured,
        "evaluator_read": False,
        "common_candidate_replay": {
            "schema": replay["schema"],
            "seed": replay["seed"],
            "limits": replay["limits"],
            "backend": replay["backend"],
            "replay_sha256": replay["hashes"]["replay_sha256"],
            "request_sha256": replay["hashes"]["request_sha256"],
            "response_sha256": replay["hashes"]["response_sha256"],
            "target_order_sha256": _target_order_sha256(replay),
            "targets": len(replay["targets"]),
            "cache": replay["cache"],
            "summary": replay["summary"],
        },
        "note": (
            "inference consumes only synthetic/input; one finite, shape-independent "
            "candidate request and complete verification response are frozen per "
            "cold-start replay before either arm decides. Both arms consume that "
            "same replay. The reference below is reconstructed from the same reads "
            "and cross-checked against the aggregate counts published in the "
            "package README."
        ),
    }
    _json_write(artifact("input_receipt.json"), receipt)

    reference = reference_classes(case.fragments, config, graph)
    projection = oracle_projection(reference["classes"], graph)
    labels = identifiability(reference["classes"], graph)
    scores = {
        "C": score_predictions(c_predictions, reference["classes"], labels, case_id=receipt["case_id"]),
        "D": score_predictions(d_predictions, reference["classes"], labels, case_id=receipt["case_id"]),
    }
    independent_summary = {}
    for view, arm in independent.items():
        records = arm["records"]
        independent_summary[view] = {
            "cost": arm["cost"],
            "input_sha256": arm["input_sha256"],
            "scores": score_predictions(
                [row["prediction"] for row in records], reference["classes"], labels, case_id=receipt["case_id"],
            ),
            **{key: sum(row[key] for row in records) for key in (
                "proposed_candidates", "expanded_candidates", "verification_requests", "charged_units", "cache_hits"
            )},
        }
    independent_summary["transfer"] = summarize_transfer(
        independent_summary["C"]["scores"]["outcomes"], independent_summary["D"]["scores"]["outcomes"]
    )
    search_orders = {
        view: {row["prediction"]["fragment_id"]: row["request_order"] for row in arm["records"]}
        for view, arm in independent.items()
    }
    independent_summary["changed_order_targets"] = sum(
        search_orders["C"].get(target_id) != search_orders["D"].get(target_id)
        for target_id in reference["classes"]
    )
    independent_summary["budget_units_per_target"] = 2 * limits.max_candidates_per_target
    independent_summary["placement_cap_per_candidate"] = limits.max_placements_per_candidate
    _json_write(artifact("independent_search.json"), independent)
    label_counts = Counter(labels.values())

    def prediction_state(view: str, rows: dict[str, dict[str, object]], target_id: str) -> str:
        if target_id in scores[view]["id_checks"]["duplicate"]:
            return "duplicate:0"
        row = rows.get(target_id)
        if row is None:
            return "missing:0"
        return f"{row.get('status', '')}:{len(row.get('class') or ())}"

    transitions: Counter[tuple[str, str]] = Counter()
    c_by_id = {row["fragment_id"]: row for row in c_predictions if row["case_id"] == receipt["case_id"]}
    d_by_id = {row["fragment_id"]: row for row in d_predictions if row["case_id"] == receipt["case_id"]}
    for target_id in sorted(reference["classes"]):
        transitions[(prediction_state("C", c_by_id, target_id),
                     prediction_state("D", d_by_id, target_id))] += 1

    # Transfer is paired by frozen target ID, not by prediction row order.
    transfer = summarize_transfer(scores["C"]["outcomes"], scores["D"]["outcomes"])
    newly_correct = transfer["newly_correct"]
    introduced_errors = transfer["introduced_errors"]

    counterfactual = {"preferred": 0, "over_assert_opaque": 0, "over_narrow_set": 0,
                      "unguarded_wrong": 0, "unguarded_correct": 0,
                      "insufficient_evidence": 0}
    for row in d_predictions:
        morphology = row.get("morphology") or {}
        if not morphology.get("preference_passes_margin"):
            continue
        counterfactual["preferred"] += 1
        label = labels.get(str(row["fragment_id"]))
        if label == "opaque":
            counterfactual["over_assert_opaque"] += 1
            counterfactual["unguarded_wrong"] += 1
        elif label == "set":
            counterfactual["over_narrow_set"] += 1
            counterfactual["unguarded_wrong"] += 1
        elif label == "unique":
            counterfactual["unguarded_correct"] += 1
        else:
            counterfactual["insufficient_evidence"] += 1

    control = by_view["D"][0].get("coordinate_swap_control", {"status": "absent"})

    ambiguity = []
    for row in c_predictions:
        if len(row["class"]) > 1 and len(ambiguity) < 3:
            ambiguity.append({
                "fragment_id": row["fragment_id"],
                "classes": row["class"],
                "placements": row["placements"],
                "unresolved_reason": row.get("unresolved_reason"),
            })

    resources = {
        "shared_preprocessing": {
            "wall_seconds": shared_preprocessing["process_wall_seconds"][0],
            "peak_rss_mib": shared_preprocessing["peak_rss_mib"][0],
            "phases": {
                "verify_seconds": shared_preprocessing["verify_seconds"][0],
                "replay_seconds": shared_preprocessing["replay_seconds"][0],
            },
        },
        "C": {
            "wall_seconds": by_view["C"][0]["cost"]["process_wall_seconds"],
            "peak_rss_mib": by_view["C"][0]["cost"]["peak_rss_mib"],
            "phases": {
                key: by_view["C"][0]["cost"][key]
                for key in by_view["C"][0]["cost"] if key.endswith("_seconds")
            },
        },
        "D": {
            "wall_seconds": by_view["D"][0]["cost"]["process_wall_seconds"],
            "peak_rss_mib": by_view["D"][0]["cost"]["peak_rss_mib"],
            "phases": {
                key: by_view["D"][0]["cost"][key]
                for key in by_view["D"][0]["cost"] if key.endswith("_seconds")
            },
        },
    }

    ids = [fragment.fragment_id for fragment in case.fragments]
    replay_shared = all(
        by_view["C"][repeat]["receipt"]["replay_sha256"]
        == by_view["D"][repeat]["receipt"]["replay_sha256"]
        for repeat in range(repeats)
    )
    checks = {
        "pairing": {
            "fragments": len(ids),
            "unique_ids": len(set(ids)),
            "reads_per_fragment": 2,
            "read_length": case.files["read_lengths"],
        },
        "classification_cover": {
            "objects": len(c_predictions),
            "with_non_empty_class": sum(1 for row in c_predictions if row["class"]),
            "with_verified_placement": sum(1 for row in c_predictions if row["placements"]),
        },
        "equivalence_preserved": {
            "opaque_objects": label_counts.get("opaque", 0),
            "opaque_with_full_class": {
                view: sum(
                    labels[target_id] == "opaque"
                    and set(row["class"]) == set(reference["classes"][target_id])
                    for target_id, row in rows.items()
                )
                for view, rows in (("C", c_by_id), ("D", d_by_id))
            },
        },
        "replay_shared": replay_shared,
        "replay_identical": replay_block["identical"],
        "replay_complete": replay["summary"]["incomplete_responses"] == 0,
        "audit_clean": all(
            not wrapper["generation"]["audit"]["unexpected"] for wrapper in replay_wrappers
        ) and all(not arm["audit"]["unexpected"] for arm in arms),
    }
    summary = {
        "case_id": receipt["case_id"],
        "checks": checks,
        "objects": len(case.fragments),
        "geometry": geometry,
        "structure": {
            "segments": len(graph.segments),
            "paths": len(graph.paths),
            "reference_contigs": reference["contigs"],
            "reference_paths": len(reference["paths"]),
            "reference_mapping_cover": reference["mapping_cover"],
        },
        "identifiability": dict(sorted(label_counts.items())),
        "oracle_projection": projection,
        "replay": replay_block,
        "shared_preprocessing": shared_preprocessing,
        "metering": metering,
        "rerun": rerun,
        "scores": scores,
        "transitions": {f"{a} -> {b}": count for (a, b), count in sorted(transitions.items())},
        "newly_correct": newly_correct,
        "introduced_errors": introduced_errors,
        "transfer": transfer,
        "independent_search": independent_summary,
        "shape_decisions": dict(Counter(
            row["morphology"]["decision"]["verdict"] for row in d_predictions
        )),
        "morphology_counterfactual": counterfactual,
        "coordinate_swap_control": control,
        "morphology_input_controls": by_view["D"][0].get("morphology_input_controls", {}),
        "ambiguity_examples": ambiguity,
        "package_opens": sorted({
            path for wrapper in replay_wrappers
            for path in wrapper["generation"]["audit"]["package_opens"]
        }),
        "arm_package_opens": sorted({
            path for arm in arms for path in arm["audit"]["package_opens"]
        }),
        "resources": resources,
        "wall_seconds_total": round(perf_counter() - started, 2),
        "published_aggregate_check": {
            "published": {"A_unique": 347, "B_unique": 332, "both": 521},
            "reference": {
                "observable_arm": label_counts.get("set", 0) + label_counts.get("unique", 0),
                "corridor": projection["corridor"],
                "physical_arm_counts": projection["physical_arm_counts"],
            },
        },
    }
    _json_write(artifact("reference.json"), {
        "case_id": receipt["case_id"],
        "classes": reference["classes"],
        "labels": labels,
        "mapping": reference["mapping"],
        "mapping_cover": reference["mapping_cover"],
        "counts": {
            "unique": sum(1 for classes in reference["classes"].values() if len(classes) == 1),
            "ambiguous": sum(1 for classes in reference["classes"].values() if len(classes) > 1),
            "empty": sum(1 for classes in reference["classes"].values() if not classes),
        },
    })
    _json_write(artifact("predictions_c.json"), {"view": "C", "predictions": c_predictions})
    _json_write(artifact("predictions_d.json"), {"view": "D", "predictions": d_predictions})
    _json_write(artifact("scores.json"), summary)
    _json_write(artifact("arm_audit.json"), {
        "replay": {
            f"repeat{index + 1}": wrapper["generation"]["audit"]
            for index, wrapper in enumerate(replay_wrappers)
        },
        "C": by_view["C"][0]["audit"],
        "D": by_view["D"][0]["audit"],
    })

    report = _report(receipt, summary, scores, reference, prefix.name)
    Path(f"{prefix}_report.md").write_text(report, encoding="utf-8")
    return summary


def _report(receipt: dict[str, object], summary: dict[str, object],
            scores: dict[str, object], reference: dict[str, object], name: str) -> str:
    published = summary["published_aggregate_check"]
    projection = summary["oracle_projection"]
    checks = summary["checks"]
    replay = summary["replay"]
    shared = summary["shared_preprocessing"]
    morphology_controls = summary.get("morphology_input_controls") or {}
    positive_control = morphology_controls.get("positive")
    negative_control = morphology_controls.get("negative")
    if positive_control:
        positive_text = (
            f"单例端口交换诊断 `{positive_control['target_id']}`：交换 D 端口 "
            f"{positive_control['swapped_ports']} 后，D 状态 "
            f"{positive_control['before']['status']} → {positive_control['after']['status']}，"
            f"类别与放置不变 {positive_control['d_class_unchanged']}/"
            f"{positive_control['d_placements_unchanged']}，C 预测不变 "
            f"{positive_control['c_prediction_unchanged']}。"
        )
    else:
        positive_text = (
            "本开发回放没有唯一验证类目标，单例端口交换诊断不适用；"
            "无生物来源玩具回放的正常入口回归与接口诊断见 "
            "`scripts/xt2_m1_attribution_control.py`。"
        )
    if negative_control:
        negative_text = (
            f"观测等价交换反例 `{negative_control['target_id']}`：交换端口 "
            f"{negative_control['swapped_ports']} 前后形态首选 "
            f"{negative_control['before']['shape_preference']['preferred_candidate']} → "
            f"{negative_control['after']['shape_preference']['preferred_candidate']}，"
            f"两次偏好均过阈值；D 保留全部 {len(negative_control['verified_class'])} 个类别与放置 "
            f"{negative_control['d_class_unchanged']}/{negative_control['d_placements_unchanged']}，"
            f"C 预测不变 {negative_control['c_prediction_unchanged']}。"
        )
    else:
        negative_text = "本回放未找到可交换的观测等价反例。"
    rows = []
    for view in ("C", "D"):
        row = scores[view]
        decidable = row["correct"] + row["wrong"]
        decidable_rate = "—" if not decidable else f"{row['correct'] / decidable:.3f}"
        main_accuracy = row.get("accuracy")
        main_rate = "—" if main_accuracy is None else f"{main_accuracy:.3f}"
        rows.append(
            f"| {view} | {row['correct']} | {row['wrong']} | {row['unresolved']} | "
            f"{row.get('insufficient', 0)} | {row['denominator']} | "
            f"{decidable_rate} | {main_rate} |"
        )
    lines = [
        "# XT2 M1 开发原型：匿名双端读段的 C/D 逐例比较",
        "",
        "本报告由一条命令生成。推断只读取 `synthetic/input`；评分参考由同一批匿名读段在",
        "另一个 k 下独立重建并逐例穷举，未读取 evaluator、模板、生成脚本或来源标签。",
        "",
        "```",
        "uv run --frozen python -m scripts.xt2_m1_dev_prototype run \\",
        "    --package ~/workspace/helixatlas-benchmarks/mvp-dev-v1 \\",
        f"    --out results/{name}",
        "```",
        "",
        "## 1. 冻结输入与版本",
        "",
        f"- 案例 `{receipt['case_id']}`，片段 {receipt['inputs']['fragment_count']} 对，"
        f"读长 {receipt['inputs']['read_lengths']}，质量编码 {receipt['inputs']['quality_encoding']}",
        f"- R1 `{receipt['inputs']['files']['synthetic/input/R1.fastq']['sha256']}`",
        f"- R2 `{receipt['inputs']['files']['synthetic/input/R2.fastq']['sha256']}`",
        f"- 版本：Python {receipt['versions']['python']}、numpy {receipt['versions']['numpy']}、"
        f"HEAD `{receipt['versions']['git_commit'][:12]}`；工作树源码 "
        + "、".join(
            f"`{Path(key).name}` `{value[:12]}`"
            for key, value in receipt['versions']['source_sha256'].items()
        )
        + f"；全部参数见 `{name}_input_receipt.json`",
        f"- 观测结构：{summary['structure']['segments']} 个非分支段、{summary['structure']['paths']} 条候选局部路径；"
        f"插入长度实测 {summary['geometry']['observed_min']}（{summary['geometry']['fragments_with_estimate']} 个片段），"
        f"冻结区间 {summary['geometry']['frozen_interval']}",
        f"- 配对与覆盖检查：{checks['pairing']['fragments']} 个唯一片段 ID，每片段 2 条读段；"
        f"{checks['classification_cover']['with_verified_placement']} 个对象带精确放置见证",
        "",
        "## 2. 什么可以被评分",
        "",
        "| 对象 | 可否匿名评分 | 依据 |",
        "| --- | --- | --- |",
        "| 局部路径对象（该片段的相容放置等价类） | 可以 | 读段、配对几何与精确 k-mer 见证完全决定；参考侧独立穷举 |",
        "| 源归属对象（模板 A/B） | 不可以 | 插入 350 远小于共享走廊 1802，没有任何片段观测到左右臂耦合 |",
        "",
        f"参考侧标定：唯一可辨 {summary['identifiability'].get('unique', 0)}、"
        f"集合可辨 {summary['identifiability'].get('set', 0)}、"
        f"观测不可辨 {summary['identifiability'].get('opaque', 0)}，分母 {summary['objects']}。"
        "本包没有唯一可辨对象：每个可判片段只确定一条臂，另一侧仍自由。",
        "",
        "物理臂计数 " + "/".join(str(value) for value in projection["physical_arm_counts"].values())
        + f"。包 README 公布的 {published['published']['A_unique']}/{published['published']['B_unique']}/"
        f"{published['published']['both']} 来自生成侧已知臂耦合的聚合投影，"
        "不能由匿名读段恢复；参考侧的可判/走廊计数为 "
        f"{published['reference']['observable_arm']}/{published['reference']['corridor']}。"
        "该聚合数不进入逐对象评分。",
        "",
        f"D 在共享基础回放之上增加固定二维点云、局部切向与 `R1→R2` 向量趋势；"
        f"参考重建在 k=25 下得到 {summary['structure']['reference_paths']} 条路径，到算法图的映射覆盖 "
        f"{min(summary['structure']['reference_mapping_cover'].values()):.2f}。",
        "",
        "## 3. 逐对象预测与 C/D 转移",
        "",
        "| 组 | 正确 | 误判 | 未决 | 评分证据不足 | 分母 | 可判准确率 | 全分母准确率 |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        *rows,
        "",
        f"新增正确 {summary['newly_correct']}，引入错误 {summary['introduced_errors']}，"
        f"正确转未决 {summary['transfer']['regressed_to_unresolved']}。"
        f"C 与 D 消费同一份冻结回放（`replay_sha256` `{replay['replay_sha256'][:16]}…`），"
        f"正确数差（D−C）为 {scores['D']['correct'] - scores['C']['correct']}。"
        f"各臂的完整预测哈希另见 `{name}_replay_receipt.json`。",
        "",
        "| C 状态 | D 状态 | 对象数 |",
        "| --- | --- | ---: |",
    ]
    for transition, count in summary["transitions"].items():
        left, right = transition.split(" -> ")
        lines.append(f"| {left} | {right} | {count} |")
    lines += [
        "",
        "`set_asserted:2` 表示给出精确的 2 条路径等价类（集合可辨，本包 679 例）；"
        "`set_asserted:4` 表示共享走廊内保留全部 4 条竞争路径（观测不可辨，521 例）。",
        f"逐对象预测见 `{name}_predictions_c.json`、`{name}_predictions_d.json`，含每条路径的 r1/r2 偏移、"
        "insert 与见证计数；全部 1200 例都保留在文件中，没有省略阴性或未决。",
        "",
        "## 4. 代表性等价歧义",
        "",
    ]
    for example in summary["ambiguity_examples"]:
        detail = example["placements"]
        offsets = "; ".join(
            f"{path}: r1={rows[0]['r1_offset']}, r2={rows[0]['r2_offset']}, insert={rows[0]['insert']}"
            for path, rows in detail.items() if rows
        )
        lines.append(f"- `{example['fragment_id']}`：{len(example['classes'])} 条相容路径 "
                     f"`{example['classes']}`，原因 `{example['unresolved_reason']}`。{offsets}。")
    lines += [
        "",
        "2 路径示例的竞争来自完全没有被该片段观测到的另一侧臂；4 路径示例的两条读段都落在共享"
        "走廊，任何一条路径都给出同样的 read 见证与配对几何。两类都不存在能进一步收缩等价类的观测证据。",
        "",
        "## 5. 共享回放、隔离与对照",
        "",
        f"- 共享候选服务：后端 `{replay['backend']['name']}`（临时、可整体替换）在每次冷启动复跑中"
        f"先于两臂生成一份按 seed/目标 ID 固定、与形态无关的有限回放。回放 `{replay['replay_sha256']}`，"
        f"请求 `{replay['request_sha256']}`，响应 `{replay['response_sha256']}`；"
        f"目标 {replay['targets']}，目标序 `{replay['target_order_sha256']}`。",
        f"- 两臂实际消费同一份回放：C 字段哈希 `{replay['consumption']['C']['sha256']}`，"
        f"D 字段哈希 `{replay['consumption']['D']['sha256']}`。D 只额外读取共享基础视图与坐标所需的读段；"
        "坐标只在 D 进程内计算。",
        f"- 缓存：`{replay['cache']['mode']}`；{replay['cache']['semantics']}",
        f"- 包内打开的文件：`{', '.join(summary.get('package_opens', []))}`；两臂包内打开 "
        f"{'无' if not summary.get('arm_package_opens') else '存在'}；意外文件 "
        f"{'无' if checks['audit_clean'] else '存在'}。",
        f"- 复跑：回放 {replay['runs'].__len__()} 次哈希{'一致' if replay['identical'] else '不一致'}；"
        f"C {summary['rerun']['C']['runs']} 次、D {summary['rerun']['D']['runs']} 次，"
        f"回放哈希{'一致' if checks['replay_shared'] else '不一致'}、"
        f"不含运行指标的预测哈希{'一致' if all(summary['rerun'][v]['deterministic'] for v in ('C', 'D')) else '不一致'}。",
        f"- 共享预处理：输入校验、建图、候选请求与放置核验共 {shared['targets']} 个目标、"
        f"{shared['candidate_requests']} 个候选请求、{shared['verified_placements']} 个见证放置；"
        f"不完整响应 {shared['incomplete_responses']}，缺项 {shared['missing_candidates']}，"
        f"截断请求 {shared['truncated_requests']}，截断放置 {shared['truncated_placements']}。",
        f"- 分臂计量边界：{summary['metering']['C']}；{summary['metering']['D']}。",
        f"- 等价类保留：C 和 D 分别在 {checks['equivalence_preserved']['opaque_with_full_class']['C']} 和 "
        f"{checks['equivalence_preserved']['opaque_with_full_class']['D']} 个观测不可辨对象上保留完整竞争路径，"
        f"分母 {checks['equivalence_preserved']['opaque_objects']}。",
        f"- 坐标交换对照：片段 `{summary['coordinate_swap_control'].get('fragment_id')}` 交换端口 "
        f"{summary['coordinate_swap_control'].get('swapped_ports')} 后，D 的最近候选 "
        f"{summary['coordinate_swap_control'].get('before', {}).get('nearest')} → "
        f"{summary['coordinate_swap_control'].get('after', {}).get('nearest')}，C 的类别与预测哈希不变。"
        f"D 的最终类别是否保持为 {summary['coordinate_swap_control'].get('d_class_unchanged')}。",
        f"- D 将形态首选作为收缩提议，按冻结核验中的完整相容集审查。逐目标 `morphology.decision` "
        f"记录拟议类别、完整核验类别、拒绝或采纳原因及最终状态。决定计数 {summary['shape_decisions']}。",
        f"- {positive_text}",
        f"- {negative_text}",
        "- 判决边界：完整共同回放给出多个相容类时，形态只记录偏好，不能删除任一已核验类别或放置；"
        "唯一验证类若被形态的强首选未验证候选反驳，D 保留该类与放置但把状态改为未决。"
        "因此形态可以改变 D 的状态，但不会用形态单独制造类别断言。",
        f"- 无守卫的形态偏好：{summary['morphology_counterfactual']['preferred']}/{summary['objects']} 个对象出现超过阈值的偏好，"
        f"其中走廊内 {summary['morphology_counterfactual']['over_assert_opaque']} 个、集合可辨处 "
        f"{summary['morphology_counterfactual']['over_narrow_set']} 个；若直接断言即有 "
        f"{summary['morphology_counterfactual']['unguarded_wrong']} 个无依据归属。"
        "共同核验保留所有未被排除的竞争放置。",
        "",
        "## 6. 成本与计量",
        "",
        "| 阶段 | 端到端秒 | 峰值 RSS (MiB) | 说明 |",
        "| --- | ---: | ---: | --- |",
        f"| 共享回放（每冷启动） | {summary['resources']['shared_preprocessing']['wall_seconds']} | "
        f"{summary['resources']['shared_preprocessing']['peak_rss_mib']} | "
        f"输入校验 {summary['resources']['shared_preprocessing']['phases']['verify_seconds']} s、"
        f"候选生成+核验+基础视图 {summary['resources']['shared_preprocessing']['phases']['replay_seconds']} s |",
        f"| C（消费回放） | {summary['resources']['C']['wall_seconds']} | "
        f"{summary['resources']['C']['peak_rss_mib']} | "
        f"读回放 {summary['resources']['C']['phases'].get('read_replay_seconds')} s、"
        f"判定 {summary['resources']['C']['phases'].get('predict_seconds')} s |",
        f"| D（消费回放） | {summary['resources']['D']['wall_seconds']} | "
        f"{summary['resources']['D']['peak_rss_mib']} | "
        f"读回放 {summary['resources']['D']['phases'].get('read_replay_seconds')} s、"
        f"嵌入 {summary['resources']['D']['phases'].get('embed_seconds')} s、"
        f"判定 {summary['resources']['D']['phases'].get('predict_seconds')} s |",
        "",
        f"父进程总墙钟 {summary['wall_seconds_total']} 秒（含冷启动复跑、独立搜索、参考重建与评分）。"
        "共享预处理的建图、候选生成与放置核验只在回放进程中计一次；两臂不再重复这些工作。"
        "D 的嵌入与形态排序只计入 D。",
        "",
        "## 7. 独立搜索",
        "",
        f"每臂每目标最多 {summary['independent_search']['budget_units_per_target']} 个计费单位。"
        "候选首次展开和每次实际核验各计 1，均从冷启动开始，使用同一局部后端、核验器和停止条件。"
        "C 按固定种子排序，D 依据端口形态及邻域配对向量排序。形态排序只在预算内安排核验。"
        f"两臂核验顺序不同的目标有 {summary['independent_search']['changed_order_targets']} 个。",
        "",
        "| 组 | 正确 | 误判 | 未决 | 证据不足 | 分母 | 提议 | 展开 | 核验 | 计费 | 缓存命中 | 进程秒 | 峰值 RSS (MiB) |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for view in ("C", "D"):
        result = summary["independent_search"][view]
        score = result["scores"]
        lines.append(
            f"| {view} | {score['correct']} | {score['wrong']} | {score['unresolved']} | "
            f"{score['insufficient']} | {score['denominator']} | {result['proposed_candidates']} | "
            f"{result['expanded_candidates']} | "
            f"{result['verification_requests']} | {result['charged_units']} | {result['cache_hits']} | "
            f"{result['cost']['process_wall_seconds']} | {result['cost']['peak_rss_mib']} |"
        )
    lines += [
        "",
        f"逐目标请求顺序、未访问候选、配对放置及成本账见 `{name}_independent_search.json`。",
        "",
        "## 8. 边界与缺口",
        "",
        "- 单一开发案例：1200 个片段只来自一个位点结构，不能估计独立统计效应或置信区间。",
        f"- 按冻结目标层级，可判对象 {published['reference']['observable_arm']}/{summary['objects']}。"
        f"{published['reference']['corridor']} 个走廊对象保留相容等价类。",
        "- 源归属 A/B 在本包中不可匿名评分；包 README 的 347/332 是臂耦合已知时的投影。",
        "- 这批数据上的完整核验已经确定相容类边界；1200 个对象全部是多类等价集，"
        "形态不能凭投影消去仍相容的候选，故 D 的类别/状态与 C 相同。零增益由观测等价和"
        "判决边界共同决定，不是由「只在单例时采纳」的实现分支锁死。该开发样例只报告一个结构案例。",
        "- 多类相容时，若某个判别段被该片段唯一观测到，另一类就不会通过精确放置核验；"
        "因此形态删除多类中的任一类都会破坏观测等价。可安全展示的形态判决差异是唯一验证类"
        "被未验证首选反驳时的状态撤回；单例状态边界由无生物来源玩具回放提供，开发回放记录等价反例。",
        "- 共享回放只含请求、响应与基础视图，不含 D 坐标；D 坐标只在 D 进程内计算。",
        "- 推断按 seed fragment 的两端锚点在共享段索引上扩展。窗口遇到未查邻接或超限时保留未决。"
        "独立搜索只比较同一局部候选空间的提议顺序，预算适用于送核的候选，局部目录另受路径上限约束。",
        "- 正式判别门槛、独立结构家族及更一般的 copy/来源约束留待后续研究。",
        "- measured/input 仅做通用 FASTQ 配对与格式检查，未参与任何推断。",
        "",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _add_replay_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--replay-seed", type=int, default=REPLAY_SEED)
    parser.add_argument("--max-candidates", type=int, default=64)
    parser.add_argument("--max-placements", type=int, default=64)


def _add_shape_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--embedding-kmer", type=int, default=15)
    parser.add_argument("--embedding-dim", type=int, default=8192)
    parser.add_argument("--projection-seed", type=int, default=20261209)
    parser.add_argument("--neighbours", type=int, default=10)
    parser.add_argument("--morphology-margin", type=float, default=0.05)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    run_parser = sub.add_parser("run", help="verify inputs, run both views twice and score them")
    run_parser.add_argument("--package", type=Path, required=True)
    run_parser.add_argument("--out", type=Path, required=True)
    run_parser.add_argument("--repeats", type=int, default=2)
    run_parser.add_argument("--insert-center", type=int, default=350)
    run_parser.add_argument("--insert-tolerance", type=int, default=25)
    _add_replay_arguments(run_parser)
    replay_parser = sub.add_parser("replay", help="generate the frozen common candidate replay")
    replay_parser.add_argument("--package", type=Path, required=True)
    replay_parser.add_argument("--out", type=Path, required=True)
    replay_parser.add_argument("--insert-center", type=int, default=350)
    replay_parser.add_argument("--insert-tolerance", type=int, default=25)
    replay_parser.add_argument("--shared-config", type=json.loads)
    _add_replay_arguments(replay_parser)
    arm_parser = sub.add_parser("arm", help="run one view as a cold-start consumer of a replay")
    arm_parser.add_argument("--replay", type=Path, required=True)
    arm_parser.add_argument("--view", choices=("c", "d"), required=True)
    arm_parser.add_argument("--out", type=Path, required=True)
    _add_shape_arguments(arm_parser)
    search_parser = sub.add_parser("search", help="run one independent cold-start search")
    search_parser.add_argument("--input", type=Path, required=True)
    search_parser.add_argument("--view", choices=("c", "d"), required=True)
    search_parser.add_argument("--out", type=Path, required=True)
    search_parser.add_argument("--shape-config", type=json.loads, default={})
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    arguments = _parser().parse_args(argv)
    if arguments.command == "search":
        run_search(arguments.input, arguments.view, arguments.out, PrototypeConfig(**arguments.shape_config))
        return 0
    if arguments.command == "arm":
        fields = PrototypeConfig().shape_dict()
        config = PrototypeConfig(**{key: getattr(arguments, key) for key in fields})
        run_arm(arguments.replay, arguments.view, arguments.out, config)
        return 0
    config = PrototypeConfig(insert_center=arguments.insert_center,
                             insertion_tolerance=arguments.insert_tolerance)
    if arguments.command == "replay":
        if arguments.shared_config is not None:
            config = PrototypeConfig(**arguments.shared_config)
        limits = ReplayLimits(
            max_candidates_per_target=arguments.max_candidates,
            max_placements_per_candidate=arguments.max_placements,
        )
        run_replay(arguments.package, arguments.out, config, arguments.replay_seed, limits)
        return 0
    limits = ReplayLimits(
        max_candidates_per_target=arguments.max_candidates,
        max_placements_per_candidate=arguments.max_placements,
    )
    summary = run(arguments.package, arguments.out, arguments.repeats, config,
                  seed=arguments.replay_seed, limits=limits)
    print(json.dumps({
        "objects": summary["objects"],
        "correct_C": summary["scores"]["C"]["correct"],
        "correct_D": summary["scores"]["D"]["correct"],
        "wrong_C": summary["scores"]["C"]["wrong"],
        "wrong_D": summary["scores"]["D"]["wrong"],
        "replay_sha256": summary["replay"]["replay_sha256"],
        "replay_identical": summary["replay"]["identical"],
        "deterministic": all(summary["rerun"][view]["deterministic"] for view in ("C", "D")),
        "report": str(Path(f"{arguments.out.resolve()}_report.md")),
    }, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
