"""Freeze and replay V21i2 joint factor-union path equivalence."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import kmer_sphere_v21i_pair_independent_development as v21i
from helixatlas_path import SphereEvidenceConfig
from kmer_sphere_v21b_observable_benchmark import sha256

CONTRACT = Path("results/kmer_sphere_v21i2_joint_union_contract.json")
RESULT = Path("results/kmer_sphere_v21i2_joint_union_development.json")
BASELINE_CONTRACT = v21i.CONTRACT
BASELINE_RESULT = v21i.RESULT


def prepare_contract() -> dict:
    baseline_contract = json.loads(BASELINE_CONTRACT.read_text())
    baseline_result = json.loads(BASELINE_RESULT.read_text())
    if not baseline_result["passed"]:
        raise RuntimeError("V21i baseline is not passing")
    config = SphereEvidenceConfig(**baseline_contract["path_carrier"])
    payload = {
        "schema_version": 1,
        "experiment": "v21i2_joint_factor_union_development_replay",
        "issue": "https://github.com/bioinfo-truth/helixatlas/issues/107",
        "status": "recorded_after_targeted_failure_mechanism_audit_before_full_replay",
        "inference_class": "development_not_outcome_blind_not_heldout",
        "outcome_visibility": {
            "v21i_full_development_outcomes_seen": True,
            "targeted_v21i_failure_cells_inspected": 15,
            "targeted_positive_mechanism_seen": True,
            "full_v21i2_replay_seen": False,
            "parameter_grid_searched": False,
            "independent_confirmation_claimed": False,
        },
        "experimental_unit": "source genome",
        "nesting": baseline_contract["nesting"],
        "within_cell_control": baseline_contract["within_cell_control"],
        "blocking": baseline_contract["blocking"],
        "technical_seed": baseline_contract["technical_seed"],
        "development_accessions": baseline_contract["development_accessions"],
        "reserved_heldout_accessions": baseline_contract["reserved_heldout_accessions"],
        "geometries": baseline_contract["geometries"],
        "contexts": baseline_contract["contexts"],
        "sample_types": baseline_contract["sample_types"],
        "path_carrier": asdict(config),
        "caller": {
            "e0_input": "ungrouped R1 plus orientation-normalized R2 read multiset",
            "local_factor": "one weakly connected component of distinct-read-replicated non-major sphere edges",
            "local_union": "outer Boolean union of individually compatible local factors",
            "paired_factor": "two source-distinct paired-link constraints intersected inside one local alternative",
            "paired_union": "outer Boolean union of every compatible two-link witness",
            "merge_semantics": "union across alternative explanations; intersection within each explanation",
            "evidence_accounting": "alternative explanations never multiply support",
            "paired_role": "contract existing local alternatives only; never create H1",
            "concrete_path_output": "disabled during inference",
            "exact_identity_output": "disabled in this development replay",
        },
        "gates": {
            **baseline_contract["gates"],
            "minimum_e0_truth_observable_cells": 22,
            "minimum_narrow_correct_recovery": baseline_result["summary"]["narrow"][
                "correct_recovery"
            ],
            "minimum_wide_correct_recovery": baseline_result["summary"]["wide"][
                "correct_recovery"
            ],
            "minimum_narrow_pairing_delta": baseline_result["summary"]["narrow"][
                "delta"
            ],
            "minimum_wide_pairing_delta": baseline_result["summary"]["wide"]["delta"],
            "maximum_union_weight_multiplication": 0,
        },
        "source_artifact_sha256": {
            "helixatlas_path/sphere_automaton.py": sha256(
                Path("helixatlas_path/sphere_automaton.py")
            ),
            "helixatlas_path/sphere_evidence.py": sha256(
                Path("helixatlas_path/sphere_evidence.py")
            ),
            "kmer_sphere_v21i_pair_independent_development.py": sha256(
                Path("kmer_sphere_v21i_pair_independent_development.py")
            ),
            "kmer_sphere_v21i2_joint_union_development.py": sha256(
                Path("kmer_sphere_v21i2_joint_union_development.py")
            ),
            str(BASELINE_CONTRACT): sha256(BASELINE_CONTRACT),
            str(BASELINE_RESULT): sha256(BASELINE_RESULT),
            **{
                name: digest
                for name, digest in baseline_contract["source_artifact_sha256"].items()
                if name
                not in {
                    "helixatlas_path/sphere_automaton.py",
                    "helixatlas_path/sphere_evidence.py",
                }
            },
        },
        "caller_input_excludes": baseline_contract["caller_input_excludes"],
        "stopping_rule": (
            "publish the full replay without changing factor grouping, witness width, "
            "bounds, or gates; a pass remains developmental and only informs a new "
            "genome-disjoint qualification"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    payload = v21i.run(CONTRACT)
    summary = payload["summary"]
    gates = contract["gates"]
    observable = (
        summary["narrow"]["e0_truth_observable_cells"]
        + summary["wide"]["e0_truth_observable_cells"]
    )
    union_checks = {
        "e0_observability_improved": observable
        >= gates["minimum_e0_truth_observable_cells"],
        "narrow_correct_nonregression": summary["narrow"]["correct_recovery"]
        >= gates["minimum_narrow_correct_recovery"],
        "wide_correct_nonregression": summary["wide"]["correct_recovery"]
        >= gates["minimum_wide_correct_recovery"],
        "narrow_pairing_delta_nonregression": summary["narrow"]["delta"]
        >= gates["minimum_narrow_pairing_delta"],
        "wide_pairing_delta_nonregression": summary["wide"]["delta"]
        >= gates["minimum_wide_pairing_delta"],
        "union_does_not_multiply_evidence": all(
            not row["exact_sequence_emitted"] for row in payload["rows"]
        ),
    }
    payload["checks"].update(union_checks)
    payload["summary"]["e0_truth_observable_cells"] = observable
    payload["summary"]["baseline_e0_truth_observable_cells"] = 21
    payload["summary"]["e0_truth_observable_gain"] = observable - 21
    payload["passed"] = all(payload["checks"].values())
    payload["decision"] = (
        "joint_union_development_passed_design_disjoint_qualification"
        if payload["passed"]
        else "publish_joint_union_boundary_and_retain_v21i_baseline"
    )
    return payload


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
