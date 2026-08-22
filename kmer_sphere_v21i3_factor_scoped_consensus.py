"""Freeze and replay factor-scoped paired consensus over the sphere union."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import kmer_sphere_v21i_pair_independent_development as v21i
from helixatlas_path import SphereEvidenceConfig
from kmer_sphere_v21b_observable_benchmark import sha256

CONTRACT = Path("results/kmer_sphere_v21i3_factor_scoped_consensus_contract.json")
RESULT = Path("results/kmer_sphere_v21i3_factor_scoped_consensus_development.json")
BASELINE_CONTRACT = v21i.CONTRACT
BASELINE_RESULT = v21i.RESULT
V21I2_CONTRACT = Path("results/kmer_sphere_v21i2_joint_union_contract.json")
V21I2_RESULT = Path("results/kmer_sphere_v21i2_joint_union_development.json")


def prepare_contract() -> dict:
    baseline_contract = json.loads(BASELINE_CONTRACT.read_text())
    baseline_result = json.loads(BASELINE_RESULT.read_text())
    v21i2 = json.loads(V21I2_RESULT.read_text())
    if not baseline_result["passed"] or v21i2["passed"]:
        raise RuntimeError("V21i pass / V21i2 failure boundary drift")
    config = SphereEvidenceConfig(**baseline_contract["path_carrier"])
    payload = {
        "schema_version": 1,
        "experiment": "v21i3_factor_scoped_paired_consensus_development_replay",
        "issue": "https://github.com/bioinfo-truth/helixatlas/issues/107",
        "status": "recorded_after_targeted_mechanism_iterations_before_full_replay",
        "inference_class": "development_not_outcome_blind_not_heldout",
        "outcome_visibility": {
            "v21i_and_v21i2_full_development_outcomes_seen": True,
            "targeted_context_by_geometry_cells_inspected": 7,
            "mechanism_rule_iterations_seen": 3,
            "full_v21i3_replay_seen": False,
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
            "local_factor": "one weakly connected component of distinct-read-replicated non-major sphere edges",
            "local_union": "outer Boolean union of individually compatible local factors",
            "paired_provenance": "a paired link is evaluated only inside local factors touched by either selected mate segment",
            "paired_merge": "one filter traversal finds maximum satisfiable relevant links per local factor",
            "consensus_gate": "at least two and at least 80 percent of factor-relevant paired links must coexist",
            "output": "outer union across accepted local factors; intersection within each factor",
            "evidence_accounting": "alternative explanations never multiply support",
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
            "kmer_sphere_v21i3_factor_scoped_consensus.py": sha256(
                Path("kmer_sphere_v21i3_factor_scoped_consensus.py")
            ),
            str(BASELINE_CONTRACT): sha256(BASELINE_CONTRACT),
            str(BASELINE_RESULT): sha256(BASELINE_RESULT),
            str(V21I2_CONTRACT): sha256(V21I2_CONTRACT),
            str(V21I2_RESULT): sha256(V21I2_RESULT),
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
            "publish the full replay without changing factor provenance, the 80 "
            "percent consensus rule, bounds, or gates; the result remains development-only"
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
    payload["checks"].update(
        {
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
    )
    summary["e0_truth_observable_cells"] = observable
    summary["baseline_e0_truth_observable_cells"] = 21
    summary["e0_truth_observable_gain"] = observable - 21
    payload["passed"] = all(payload["checks"].values())
    payload["decision"] = (
        "factor_scoped_consensus_passed_design_disjoint_qualification"
        if payload["passed"]
        else "publish_factor_scoped_consensus_boundary_and_retain_v21i"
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
