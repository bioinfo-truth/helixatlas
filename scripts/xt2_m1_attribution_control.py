"""D-only shape-input attribution controls for the XT2 M1 prototype.

This runner builds a small, deterministic, non-biological toy package from a
fixed seed, freezes one common candidate replay for it, and then changes only
D's port coordinates before re-entering the same D decision.  It reports two
swap controls:

* a positive singleton case where the common replay verifies one class, and a
  D-only coordinate swap makes shape prefer an unverified candidate.  D
  withholds its assertion (status changes) while C's prediction is byte-for-byte
  unchanged;
* an observationally equivalent two-class case where shape has a clear
  preference before and after the swap, but D keeps both verified classes and
  both placement sets.

The same toy also provides a normal-entry regression on the original
coordinates: the frozen replay is written to disk, both arms consume it through
``scripts.xt2_m1_dev_prototype.run_arm``, and one target is scored from the
read-level reference.  That case is a natural C-to-D downgrade, not a positive
discrimination gain.

No evaluator, measured read, template, generator or source label is read.  The
toy reads are deterministic random ACGT with no biological source.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import platform
import random
import tempfile
from typing import Mapping, Sequence

import numpy as np

from helixatlas_path.xt2_m1_prototype import (
    CaseInput,
    LocalSegmentBackend,
    PointCloud,
    PrototypeConfig,
    build_base_replay,
    canonical_sha256,
    fragment_from_replay_target,
    morphology_input_controls_from_replay,
    port_centroids_from_replay,
    predict_morphology_from_replay,
    prediction_from_replay,
    replay_projection,
    reverse_complement,
    score_predictions,
    summarize_transfer,
    verify_inputs,
    verify_replay,
)


TOY_CASE_ID = "xt2-m1-attribution-toy-v1"
TOY_SCHEMA = TOY_CASE_ID
CONTROL_SCHEMA = "xt2-m1-attribution-control-v1"
NORMAL_ENTRY_SCHEMA = "xt2-m1-attribution-normal-entry-v1"
REGRESSION_TARGET = "pair00002"
EXPECTED_BATCH_TRANSITIONS = {
    "asserted:1->unresolved:1": 18,
    "asserted:1->asserted:1": 46,
    "set_asserted:2->set_asserted:2": 96,
}
EXPECTED_EXAMPLE_PLACEMENTS = {
    "P0.2": [{"r1_offset": 211, "r2_offset": 411, "insert": 350}]
}
EXPECTED_REFERENCE_PLACEMENTS = {"P0.2": [[211, 411, 350]]}


def _random_sequence(generator: random.Random, length: int) -> str:
    return "".join(generator.choice("ACGT") for _ in range(length))


def _write_fastq(path: Path, records: Sequence[tuple[str, str, str]]) -> None:
    with path.open("w", encoding="ascii", newline="") as handle:
        for name, sequence, quality in records:
            handle.write(f"@{name}\n{sequence}\n+\n{quality}\n")


def build_toy_package(
    directory: Path,
    *,
    seed: int = 11,
    fragments_per_template: int = 80,
) -> Path:
    """Two templates share a corridor and differ only in one left arm.

    Fragments wholly inside the corridor verify on both paths; fragments that
    start in a left arm verify on one path while the other path remains a local
    candidate.  This yields both the positive singleton and the negative
    equivalence-set controls without labels or a test switch.
    """
    generator = random.Random(seed)
    corridor = _random_sequence(generator, 600)
    left = {
        "A": _random_sequence(generator, 320),
        "B": _random_sequence(generator, 320),
    }
    right = _random_sequence(generator, 320)
    templates = {key: left[key] + corridor + right for key in ("A", "B")}
    read_length, insert = 150, 350
    quality = "I" * read_length
    first_records: list[tuple[str, str, str]] = []
    second_records: list[tuple[str, str, str]] = []
    number = 0
    for template in templates.values():
        for _ in range(fragments_per_template):
            start = generator.randrange(0, len(template) - insert + 1)
            first = template[start:start + read_length]
            second = reverse_complement(template[start + insert - read_length:start + insert])
            name = f"pair{number:05d}"
            first_records.append((f"{name}/1", first, quality))
            second_records.append((f"{name}/2", second, quality))
            number += 1
    package = directory / "package"
    (package / "synthetic" / "input").mkdir(parents=True)
    _write_fastq(package / "synthetic" / "input/R1.fastq", first_records)
    _write_fastq(package / "synthetic" / "input/R2.fastq", second_records)
    manifest = []
    for relative in ("synthetic/input/R1.fastq", "synthetic/input/R2.fastq"):
        digest = hashlib.sha256((package / relative).read_bytes()).hexdigest()
        manifest.append(f"{digest}  {relative}")
    (package / "SHA256SUMS").write_text("\n".join(manifest) + "\n", encoding="ascii")
    return package


def _versions() -> dict[str, object]:
    root = Path(__file__).resolve().parents[1]
    try:
        import subprocess

        commit = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True, check=False
        ).stdout.strip()
    except OSError:  # pragma: no cover
        commit = ""
    return {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "platform": platform.platform(),
        "git_commit": commit,
        "source_sha256": {
            name: hashlib.sha256((root / name).read_bytes()).hexdigest()
            for name in (
                "scripts/xt2_m1_attribution_control.py",
                "helixatlas_path/xt2_m1_prototype.py",
            )
        },
    }


def _prediction_counts(rows: Sequence[dict[str, object]]) -> dict[str, object]:
    status = Counter(str(row["status"]) for row in rows)
    sizes = Counter(len(row.get("class") or ()) for row in rows)
    return {
        "targets": len(rows),
        "status": dict(sorted(status.items())),
        "class_sizes": {str(key): value for key, value in sorted(sizes.items())},
    }


def _run_once(package: Path, config: PrototypeConfig) -> dict[str, object]:
    case = verify_inputs(package, config)
    replay = build_base_replay(case, config, case_id=TOY_CASE_ID)
    verify_replay(replay)
    targets = replay_projection(replay, "D")["targets"]
    fragments = tuple(fragment_from_replay_target(target) for target in targets)
    cloud = PointCloud(fragments, config)
    centroids = port_centroids_from_replay(targets, cloud)
    c_predictions = [prediction_from_replay(target, "C", config).as_dict() for target in targets]
    d_predictions = []
    for target in targets:
        base = prediction_from_replay(target, "D", config)
        d_predictions.append(
            predict_morphology_from_replay(target, base, cloud, centroids, config).as_dict()
        )
    controls = morphology_input_controls_from_replay(targets, cloud, centroids, config)
    return {
        "replay": replay,
        "targets": targets,
        "c_predictions": c_predictions,
        "d_predictions": d_predictions,
        "controls": controls,
    }


def _exact_offsets(sequence: str, read: str, window: Sequence[int]) -> list[int]:
    """Exact read occurrences inside the frozen request window.

    This deliberately mirrors ``str.find`` semantics rather than reusing the
    placement verifier, so the scoring reference is enumerated from reads.
    """
    low, high = int(window[0]), int(window[1])
    found: list[int] = []
    index = sequence.find(read, low, high)
    while index >= 0:
        found.append(index)
        index = sequence.find(read, index + 1, high)
    return found


def _independent_read_reference(
    target: Mapping[str, object], case: CaseInput, config: PrototypeConfig
) -> dict[str, object]:
    """Enumerate one target's legal classes and placements from reads only.

    Candidate path sequences are rebuilt from the anonymous fragments.  The
    frozen response and its classes are not consulted.  A legal placement is an
    exact R1 occurrence upstream of an exact R2 reverse-complement occurrence,
    with the implied insert inside the frozen library interval.
    """
    fragment = fragment_from_replay_target(target)
    first, second = fragment.oriented()
    base = target.get("base") or {}
    path_segments = base.get("path_segments") or {}
    request = {
        str(entry["path"]): entry for entry in (target.get("request") or {}).get("candidates", [])
    }
    backend = LocalSegmentBackend()
    state = backend.build(case.fragments, config)
    candidates: dict[str, object] = {}
    legal: dict[str, list[list[int]]] = {}
    for path in sorted(path_segments):
        sequence = backend.path_sequence(state, path)
        entry = request[path]
        if len(sequence) != int(entry["sequence_length"]):
            raise ValueError(f"candidate {path} length does not match its request receipt")
        if hashlib.sha256(sequence.encode("ascii")).hexdigest() != entry["sequence_sha256"]:
            raise ValueError(f"candidate {path} sequence does not match its request hash")
        window = entry.get("window") or (0, len(sequence))
        r1_offsets = _exact_offsets(sequence, first, window)
        r2_offsets = _exact_offsets(sequence, second, window)
        placements = [
            [r1, r2, r2 - r1 + len(first)]
            for r1 in r1_offsets
            for r2 in r2_offsets
            if abs((r2 - r1 + len(first)) - config.insert_center) <= config.insertion_tolerance
        ]
        candidates[path] = {
            "r1_offsets": r1_offsets,
            "r2rc_offsets": r2_offsets,
            "legal_placements": placements,
        }
        if placements:
            legal[path] = placements
    return {
        "target_id": str(target["target_id"]),
        "read_length": len(first),
        "candidates": candidates,
        "class": sorted(legal),
        "placements": legal,
        "policy": (
            "exact substring search inside the frozen request window; R1 upstream "
            "of the R2 reverse complement; insert inside the frozen interval"
        ),
    }


def run_normal_entry_regression(
    case: CaseInput,
    replay: Mapping[str, object],
    config: PrototypeConfig,
    *,
    expected_counts: Mapping[str, object] | None = None,
) -> dict[str, object]:
    """Run both arms through the normal entry on original coordinates.

    The replay is written to disk and read back, each arm consumes it via
    ``run_arm`` and writes its own file, and the parent verifies case IDs,
    target order, replay/consumption/verification hashes, the complete class and
    placement set, and the one-target score.  No coordinate swap or mock is
    used.
    """
    from scripts.xt2_m1_dev_prototype import run_arm

    with tempfile.TemporaryDirectory(prefix="xt2-m1-normal-entry-") as directory:
        work = Path(directory)
        replay_path = work / "replay.json"
        replay_path.write_text(
            json.dumps({"replay": replay}, ensure_ascii=False, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        arms: dict[str, dict[str, object]] = {}
        for view in ("c", "d"):
            output = work / f"predictions_{view}.json"
            run_arm(replay_path, view, output, config)
            arms[view] = json.loads(output.read_text(encoding="utf-8"))
        stored = json.loads(replay_path.read_text(encoding="utf-8"))["replay"]

    verify_replay(stored)
    if stored.get("case_id") != TOY_CASE_ID:
        raise ValueError(f"normal-entry replay case_id is {stored.get('case_id')!r}")
    target_order = [str(target["target_id"]) for target in stored["targets"]]
    targets = {str(target["target_id"]): target for target in stored["targets"]}
    if len(targets) != len(target_order) or len(targets) != 160:
        raise ValueError("normal-entry replay does not contain 160 unique targets")

    for view, payload in arms.items():
        view_key = view.upper()
        receipt = payload["receipt"]
        if receipt["replay_sha256"] != stored["hashes"]["replay_sha256"]:
            raise ValueError(f"{view_key} arm replay hash mismatch")
        if receipt["request_sha256"] != stored["hashes"]["request_sha256"]:
            raise ValueError(f"{view_key} arm request hash mismatch")
        if receipt["response_sha256"] != stored["hashes"]["response_sha256"]:
            raise ValueError(f"{view_key} arm response hash mismatch")
        if receipt["consumed_sha256"] != stored["consumption"][view_key]["sha256"]:
            raise ValueError(f"{view_key} arm consumed-field hash mismatch")
        predictions = payload["predictions"]
        if [str(row["fragment_id"]) for row in predictions] != target_order:
            raise ValueError(f"{view_key} arm target order does not match the replay")
        for row in predictions:
            target = targets[str(row["fragment_id"])]
            if row.get("case_id") != TOY_CASE_ID:
                raise ValueError(f"{view_key} arm row carries a foreign case_id")
            if row.get("verification_sha256") != canonical_sha256(target["response"]):
                raise ValueError(f"{view_key} arm row does not bind its verification response")
            response = target["response"]
            if response.get("complete"):
                expected_class = [str(value) for value in response.get("classes") or []]
                if list(row.get("class") or []) != expected_class:
                    raise ValueError(
                        f"{view_key} arm row {row['fragment_id']} class does not match the response"
                    )
                expected_placements = {
                    str(candidate["path"]): [
                        {
                            "r1_offset": int(placement["r1_offset"]),
                            "r2_offset": int(placement["r2_offset"]),
                            "insert": int(placement["insert"]),
                        }
                        for placement in candidate.get("placements") or []
                    ]
                    for candidate in response.get("candidates", [])
                    if candidate.get("placements")
                }
                if row.get("placements") != expected_placements:
                    raise ValueError(
                        f"{view_key} arm row {row['fragment_id']} placements do not match the response"
                    )

    c_by_id = {str(row["fragment_id"]): row for row in arms["c"]["predictions"]}
    d_by_id = {str(row["fragment_id"]): row for row in arms["d"]["predictions"]}
    counts = {
        "C": _prediction_counts(arms["c"]["predictions"]),
        "D": _prediction_counts(arms["d"]["predictions"]),
    }
    if expected_counts is not None:
        for view in ("C", "D"):
            if counts[view] != expected_counts[view]:
                raise ValueError(f"normal-entry {view} batch counts differ from the frozen replay")

    def state(row: Mapping[str, object]) -> str:
        return f"{row.get('status')}:{len(row.get('class') or ())}"

    transitions = Counter(
        (state(c_by_id[target_id]), state(d_by_id[target_id]))
        for target_id in sorted(targets)
    )
    observed_transitions = {
        f"{first}->{second}": count for (first, second), count in sorted(transitions.items())
    }
    if observed_transitions != EXPECTED_BATCH_TRANSITIONS:
        raise ValueError(
            f"normal-entry C/D transitions differ from the frozen expectation: "
            f"{observed_transitions}"
        )

    example_target = targets[REGRESSION_TARGET]
    if example_target["request"].get("truncated"):
        raise ValueError("the regression target request is truncated")
    if not example_target["response"].get("complete"):
        raise ValueError("the regression target response is incomplete")
    reference = _independent_read_reference(example_target, case, config)
    if reference["class"] != ["P0.2"]:
        raise ValueError(f"read-level reference class is {reference['class']!r}")
    if reference["placements"] != EXPECTED_REFERENCE_PLACEMENTS:
        raise ValueError(f"read-level placements are {reference['placements']!r}")
    if reference["candidates"]["P0.2"]["r1_offsets"] != [211]:
        raise ValueError("P0.2 read-level R1 offset is not 211")
    if reference["candidates"]["P0.2"]["r2rc_offsets"] != [411]:
        raise ValueError("P0.2 read-level R2rc offset is not 411")
    if reference["candidates"]["P1.2"]["r1_offsets"] != []:
        raise ValueError("P1.2 unexpectedly has an R1 hit")
    if reference["candidates"]["P1.2"]["r2rc_offsets"] != [411]:
        raise ValueError("P1.2 read-level R2rc offset is not 411")

    c_row = c_by_id[REGRESSION_TARGET]
    d_row = d_by_id[REGRESSION_TARGET]
    if (c_row.get("status"), c_row.get("class"), c_row.get("placements")) != (
        "asserted", ["P0.2"], EXPECTED_EXAMPLE_PLACEMENTS
    ):
        raise ValueError("C did not assert the unique verified class and placement")
    if (d_row.get("status"), d_row.get("class"), d_row.get("placements")) != (
        "unresolved", ["P0.2"], EXPECTED_EXAMPLE_PLACEMENTS
    ):
        raise ValueError("D did not keep the verified class and placement while withholding")
    decision = (d_row.get("morphology") or {}).get("decision") or {}
    if decision.get("shape_preferred_candidate") != "P1.2":
        raise ValueError("D's shape preference is not the unverified candidate P1.2")
    if decision.get("verdict") != "shape_preference_outside_verified_class":
        raise ValueError("D's verdict is not a shape conflict outside the verified class")
    if decision.get("asserted_on_morphology_alone") is not False:
        raise ValueError("D asserted on morphology alone")

    reference_ledger = {REGRESSION_TARGET: tuple(reference["class"])}
    labels = {REGRESSION_TARGET: "unique"}
    scores = {
        "C": score_predictions([c_row], reference_ledger, labels, case_id=TOY_CASE_ID),
        "D": score_predictions([d_row], reference_ledger, labels, case_id=TOY_CASE_ID),
    }
    transfer = summarize_transfer(scores["C"]["outcomes"], scores["D"]["outcomes"])
    if (scores["C"]["correct"], scores["C"]["wrong"], scores["C"]["unresolved"]) != (1, 0, 0):
        raise ValueError("C is not scored correct on the regression target")
    if (scores["D"]["correct"], scores["D"]["wrong"], scores["D"]["unresolved"]) != (0, 0, 1):
        raise ValueError("D is not scored unresolved on the regression target")
    if scores["C"]["denominator"] != 1 or scores["D"]["denominator"] != 1:
        raise ValueError("the regression scoring denominator is not 1")
    if not scores["C"]["id_checks"]["ok"] or not scores["D"]["id_checks"]["ok"]:
        raise ValueError("the regression scoring ledger is not clean")
    expected_transfer = {
        "lost_correct": 1,
        "regressed_to_unresolved": 1,
        "newly_correct": 0,
        "introduced_errors": 0,
    }
    for key, value in expected_transfer.items():
        if transfer[key] != value:
            raise ValueError(f"transfer {key} is {transfer[key]}, expected {value}")

    return {
        "schema": NORMAL_ENTRY_SCHEMA,
        "case_id": TOY_CASE_ID,
        "entry": (
            "scripts.xt2_m1_dev_prototype.run_arm for both C and D; replay "
            "written to disk and read back"
        ),
        "coordinates": "original coordinates; no swap, no mock, no threshold change",
        "diagnostics_excluded_from_scoring": (
            "run_arm also emits its standard coordinate-swap controls as diagnostics; "
            "they are not used to build, select or modify the scored predictions"
        ),
        "batch": {
            "targets": len(targets),
            "C": counts["C"],
            "D": counts["D"],
            "transitions": observed_transitions,
            "expected_transitions": dict(sorted(EXPECTED_BATCH_TRANSITIONS.items())),
            "transitions_match": True,
        },
        "example": {
            "target_id": REGRESSION_TARGET,
            "reference": {
                "case_id": TOY_CASE_ID,
                "class": reference["class"],
                "placements": reference["placements"],
                "label": "unique",
                "read_enumeration": reference["candidates"],
                "policy": reference["policy"],
                "request_truncated": bool(example_target["request"].get("truncated")),
                "response_complete": bool(example_target["response"].get("complete")),
            },
            "C": {
                "status": c_row["status"],
                "class": c_row["class"],
                "placements": c_row["placements"],
                "outcome": scores["C"]["outcomes"][REGRESSION_TARGET],
            },
            "D": {
                "status": d_row["status"],
                "class": d_row["class"],
                "placements": d_row["placements"],
                "outcome": scores["D"]["outcomes"][REGRESSION_TARGET],
                "verdict": decision.get("verdict"),
                "shape_preferred_candidate": decision.get("shape_preferred_candidate"),
                "asserted_on_morphology_alone": decision.get("asserted_on_morphology_alone"),
            },
            "scores": scores,
            "transfer": transfer,
            "denominators": {
                "C": scores["C"]["denominator"],
                "D": scores["D"]["denominator"],
            },
        },
        "checks": {
            "replay_sha256": stored["hashes"]["replay_sha256"],
            "request_sha256": stored["hashes"]["request_sha256"],
            "response_sha256": stored["hashes"]["response_sha256"],
            "C_consumed_sha256": arms["c"]["receipt"]["consumed_sha256"],
            "D_consumed_sha256": arms["d"]["receipt"]["consumed_sha256"],
            "C_prediction_sha256": arms["c"]["prediction_sha256"],
            "D_prediction_sha256": arms["d"]["prediction_sha256"],
            "example_verification_sha256": c_row["verification_sha256"],
            "targets_aligned": True,
            "case_id_aligned": True,
            "verification_hashes_match": True,
            "batch_class_and_placements_match": True,
            "class_and_placements_match": True,
        },
    }


def run(
    out: Path,
    *,
    seed: int = 11,
    fragments_per_template: int = 80,
    repeats: int = 2,
) -> dict[str, object]:
    if repeats < 2:
        raise ValueError("at least two cold starts are required to show determinism")
    config = PrototypeConfig()
    with tempfile.TemporaryDirectory(prefix="xt2-m1-attribution-") as directory:
        package = build_toy_package(
            Path(directory), seed=seed, fragments_per_template=fragments_per_template
        )
        runs = [_run_once(package, config) for _ in range(repeats)]
        case = verify_inputs(package, config)

    replay_hashes = [run["replay"]["hashes"]["replay_sha256"] for run in runs]
    prediction_hashes = [
        {
            "C": canonical_sha256(run["c_predictions"]),
            "D": canonical_sha256(run["d_predictions"]),
        }
        for run in runs
    ]
    control_hashes = [canonical_sha256(run["controls"]) for run in runs]
    first = runs[0]
    c_groups = {
        "C": _prediction_counts(first["c_predictions"]),
        "D": _prediction_counts(first["d_predictions"]),
    }
    normal_entries = [
        run_normal_entry_regression(case, run["replay"], config, expected_counts=c_groups)
        for run in runs
    ]
    normal_entry = normal_entries[0]
    normal_entry["determinism"] = {
        "replays": len(normal_entries),
        "batch_hash_equal": len({canonical_sha256(entry["batch"]) for entry in normal_entries}) == 1,
        "example_hash_equal": len({canonical_sha256(entry["example"]) for entry in normal_entries}) == 1,
        "batch_sha256_values": [canonical_sha256(entry["batch"]) for entry in normal_entries],
        "example_sha256_values": [canonical_sha256(entry["example"]) for entry in normal_entries],
    }
    status_differences = [
        {
            "target_id": c["fragment_id"],
            "C": {"status": c["status"], "class": c["class"]},
            "D": {"status": d["status"], "class": d["class"]},
        }
        for c, d in zip(first["c_predictions"], first["d_predictions"], strict=True)
        if (c["status"], c["class"]) != (d["status"], d["class"])
    ]
    controls = first["controls"]
    payload = {
        "schema": CONTROL_SCHEMA,
        "case_id": TOY_SCHEMA,
        "scope": (
            "deterministic non-biological toy package; inference reads only "
            "synthetic/input and SHA256SUMS; no evaluator, measured read, "
            "template, generator or source label is opened"
        ),
        "toy": {
            "seed": seed,
            "fragments_per_template": fragments_per_template,
            "templates": 2,
            "shared_corridor_bp": 600,
            "left_arm_bp": 320,
            "right_arm_bp": 320,
            "read_length": config.read_length,
            "insert_bp": config.insert_center,
            "fragments": len(case.fragments),
            "inputs": case.files,
        },
        "config": config.as_dict(),
        "versions": _versions(),
        "replay": {
            "schema": first["replay"]["schema"],
            "seed": first["replay"]["seed"],
            "replay_sha256": replay_hashes[0],
            "request_sha256": first["replay"]["hashes"]["request_sha256"],
            "response_sha256": first["replay"]["hashes"]["response_sha256"],
            "targets": len(first["replay"]["targets"]),
            "summary": first["replay"]["summary"],
            "consumption": first["replay"]["consumption"],
        },
        "determinism": {
            "cold_starts": repeats,
            "replay_hash_equal": len(set(replay_hashes)) == 1,
            "C_prediction_hash_equal": len({row["C"] for row in prediction_hashes}) == 1,
            "D_prediction_hash_equal": len({row["D"] for row in prediction_hashes}) == 1,
            "control_hash_equal": len(set(control_hashes)) == 1,
            "replay_sha256_values": replay_hashes,
            "prediction_sha256_values": prediction_hashes,
            "control_sha256_values": control_hashes,
        },
        "counts": c_groups,
        "C_D_status_or_class_differences": status_differences,
        "controls": controls,
        "control_summary": {
            "positive_present": controls.get("positive") is not None,
            "negative_present": controls.get("negative") is not None,
            "positive": (
                {
                    "target_id": controls["positive"]["target_id"],
                    "verified_class": controls["positive"]["verified_class"],
                    "after_status": controls["positive"]["after"]["status"],
                    "d_status_changed": controls["positive"]["d_status_changed"],
                    "d_class_unchanged": controls["positive"]["d_class_unchanged"],
                    "d_placements_unchanged": controls["positive"]["d_placements_unchanged"],
                    "c_prediction_unchanged": controls["positive"]["c_prediction_unchanged"],
                }
                if controls.get("positive")
                else None
            ),
            "negative": (
                {
                    "target_id": controls["negative"]["target_id"],
                    "verified_class": controls["negative"]["verified_class"],
                    "before_preference": controls["negative"]["before"]["shape_preference"],
                    "after_preference": controls["negative"]["after"]["shape_preference"],
                    "d_status_unchanged": controls["negative"]["d_status_unchanged"],
                    "d_class_unchanged": controls["negative"]["d_class_unchanged"],
                    "d_placements_unchanged": controls["negative"]["d_placements_unchanged"],
                    "c_prediction_unchanged": controls["negative"]["c_prediction_unchanged"],
                }
                if controls.get("negative")
                else None
            ),
        },
        "normal_entry": normal_entry,
    }
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=11)
    parser.add_argument("--fragments-per-template", type=int, default=80)
    parser.add_argument("--repeats", type=int, default=2)
    arguments = parser.parse_args(argv)
    payload = run(
        arguments.out,
        seed=arguments.seed,
        fragments_per_template=arguments.fragments_per_template,
        repeats=arguments.repeats,
    )
    print(json.dumps(payload["control_summary"], ensure_ascii=False, indent=2))
    print(json.dumps(payload["determinism"], ensure_ascii=False, indent=2))
    print(json.dumps({
        "normal_entry_batch_transitions": payload["normal_entry"]["batch"]["transitions"],
        "normal_entry_example": {
            "target_id": payload["normal_entry"]["example"]["target_id"],
            "C": payload["normal_entry"]["example"]["C"]["outcome"],
            "D": payload["normal_entry"]["example"]["D"]["outcome"],
            "transfer": payload["normal_entry"]["example"]["transfer"],
        },
    }, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
