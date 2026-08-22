"""Freeze and run the V21l targeted joint bubble/path mechanism panel."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from helixatlas_path import (
    JointBubbleDenoiseConfig,
    SphereBubbleEvent,
    SphereBubblePathRelation,
    infer_joint_bubble_explanations,
)
from kmer_sphere_v21b_observable_benchmark import sha256


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/111"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21l-joint-bubble-inference-preregistration.md"
)
CONTRACT = Path("results/kmer_sphere_v21l_joint_bubble_inference_contract.json")
RESULT = Path("results/kmer_sphere_v21l_joint_bubble_inference.json")
V21K = Path("results/kmer_sphere_v21k_failure_attribution.json")


def _event(event_id: str, major: int, quality: int, molecules=("m1", "m2")):
    return SphereBubbleEvent(event_id, major, 2, (quality, quality), molecules)


def _cases() -> list[dict]:
    return [
        {
            "case_id": "v21k_klebsiella_single_error",
            "events": (_event("kpn:G369A", 7, 27, ("major:9/R2", "major:15/R2")),),
            "relations": (
                SphereBubblePathRelation("kpn:placement", ("kpn:G369A",), (), 2),
            ),
            "expected_events": {"kpn:G369A": "unresolved"},
            "expected_presence": (),
        },
        {
            "case_id": "v21k_salmonella_single_error",
            "events": (_event("sen:single", 6, 27, ("major:1/R2", "major:10/R2")),),
            "relations": (
                SphereBubblePathRelation("sen:placement", ("sen:single",), (), 2),
            ),
            "expected_events": {"sen:single": "unresolved"},
            "expected_presence": (),
        },
        {
            "case_id": "matched_true_single_snp",
            "events": (_event("true:single", 7, 27),),
            "relations": (),
            "expected_events": {"true:single": "unresolved"},
            "expected_presence": (),
        },
        {
            "case_id": "three_molecule_linked_bubbles",
            "events": tuple(_event(f"local:e{i}", 7, 27) for i in range(3)),
            "relations": (
                SphereBubblePathRelation(
                    "local:path", tuple(f"local:e{i}" for i in range(3)), ("m1", "m2"), 0
                ),
            ),
            "expected_events": {f"local:e{i}": "biological_path" for i in range(3)},
            "expected_presence": ("local:path",),
        },
        {
            "case_id": "two_distant_pair_linked_bubbles",
            "events": (
                _event("paired:left", 7, 27, ("left1", "left2")),
                _event("paired:right", 7, 27, ("right1", "right2")),
            ),
            "relations": (
                SphereBubblePathRelation(
                    "paired:path", ("paired:left", "paired:right"), (), 2
                ),
            ),
            "expected_events": {
                "paired:left": "biological_path",
                "paired:right": "biological_path",
            },
            "expected_presence": ("paired:path",),
        },
        {
            "case_id": "three_unlinked_bubbles",
            "events": tuple(
                _event(f"unlinked:e{i}", 7, 27, (f"u{i}a", f"u{i}b"))
                for i in range(3)
            ),
            "relations": (),
            "expected_events": {f"unlinked:e{i}": "unresolved" for i in range(3)},
            "expected_presence": (),
        },
        {
            "case_id": "low_quality_single_error",
            "events": (_event("lowq:single", 7, 10),),
            "relations": (),
            "expected_events": {"lowq:single": "error"},
            "expected_presence": (),
        },
    ]


def prepare_contract() -> dict:
    attribution = json.loads(V21K.read_text())
    if attribution["false_h1_cells"] != 2:
        raise RuntimeError("V21k false-bubble boundary drift")
    config = JointBubbleDenoiseConfig()
    payload = {
        "schema_version": 1,
        "experiment": "v21l_joint_sphere_bubble_inference",
        "issue": ISSUE,
        "status": "frozen_before_targeted_mechanism_outcomes",
        "inference_class": "outcome_informed_targeted_mechanism_not_qualification",
        "experimental_unit": "bubble/path explanation component",
        "config": asdict(config),
        "case_ids": [row["case_id"] for row in _cases()],
        "gates": {
            "all_expected_event_opinions": True,
            "all_expected_presence_relations": True,
            "order_invariant": True,
            "output_is_input_subset": True,
            "unresolved_preserved": True,
            "maximum_event_states": 7,
            "paths_created": 0,
            "rank_pruning": 0,
            "reference_candidates": 0,
        },
        "source_artifact_sha256": {
            "helixatlas_path/sphere_joint_denoise.py": sha256(
                Path("helixatlas_path/sphere_joint_denoise.py")
            ),
            "kmer_sphere_v21l_joint_bubble_inference.py": sha256(
                Path("kmer_sphere_v21l_joint_bubble_inference.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(V21K): sha256(V21K),
        },
        "stopping_rule": "run once and publish without parameter or fixture repair",
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"source drift: {name}")
    config = JointBubbleDenoiseConfig(**contract["config"])
    rows = []
    for case in _cases():
        result = infer_joint_bubble_explanations(
            case["events"], case["relations"], config
        )
        replay = infer_joint_bubble_explanations(
            tuple(reversed(case["events"])), tuple(reversed(case["relations"])), config
        )
        observed = {row.event_id: row.opinion for row in result.event_opinions}
        rows.append(
            {
                "case_id": case["case_id"],
                "event_count": len(case["events"]),
                "event_opinions": observed,
                "expected_event_opinions": case["expected_events"],
                "presence_supported_relation_ids": list(
                    result.presence_supported_relation_ids
                ),
                "expected_presence_supported_relation_ids": list(
                    case["expected_presence"]
                ),
                "path_explanations": [asdict(row) for row in result.path_explanations],
                "standalone_scores": {
                    row.event_id: row.standalone_log_bayes_with_prior
                    for row in result.event_opinions
                },
                "output_is_input_subset": result.output_is_input_subset,
                "paths_created": result.paths_created,
                "unresolved_preserved": all(
                    event_id in result.unresolved_event_ids
                    for event_id, opinion in observed.items()
                    if opinion == "unresolved"
                ),
                "order_invariant": result == replay,
                "audit": result.audit,
            }
        )
    checks = {
        "all_expected_event_opinions": all(
            row["event_opinions"] == row["expected_event_opinions"] for row in rows
        ),
        "all_expected_presence_relations": all(
            row["presence_supported_relation_ids"]
            == row["expected_presence_supported_relation_ids"]
            for row in rows
        ),
        "order_invariant": all(row["order_invariant"] for row in rows),
        "output_is_input_subset": all(row["output_is_input_subset"] for row in rows),
        "unresolved_preserved": all(row["unresolved_preserved"] for row in rows),
        "event_state_bound": max(row["event_count"] for row in rows)
        <= contract["gates"]["maximum_event_states"],
        "no_paths_created": not any(row["paths_created"] for row in rows),
        "no_rank_pruning": not any(row["audit"]["rank_pruning_used"] for row in rows),
        "zero_reference_candidates": not any(
            row["audit"]["reference_candidate_count"] for row in rows
        ),
    }
    return {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "status": "targeted_mechanism_complete",
        "inference_class": contract["inference_class"],
        "contract_sha256": sha256(CONTRACT),
        "passed": all(checks.values()),
        "checks": checks,
        "rows": rows,
        "decision": (
            "authorize_development_merge_barrier_integration"
            if all(checks.values())
            else "retain_current_caller_and_publish_joint_boundary"
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    payload = prepare_contract() if args.prepare_contract else run()
    if not args.prepare_contract:
        RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
