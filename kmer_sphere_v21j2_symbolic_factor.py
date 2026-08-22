"""Freeze and run the V21j2 symbolic-factor remediation."""

from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path

import kmer_sphere_v21j_resolution_late_binding as v21j
from kmer_sphere_v21b_observable_benchmark import sha256

CONTRACT = Path("results/kmer_sphere_v21j2_symbolic_factor_contract.json")
RESULT = Path("results/kmer_sphere_v21j2_symbolic_factor_development.json")
BASE_CONTRACT = Path("results/kmer_sphere_v21j_resolution_late_binding_contract.json")
BASE_RESULT = Path("results/kmer_sphere_v21j_resolution_late_binding_development.json")
AMENDMENT = Path("docs/kmer-sphere-v21j2-symbolic-factor-amendment.md")


def prepare_contract() -> dict:
    baseline = json.loads(BASE_RESULT.read_text())
    if baseline["passed"] or baseline["summary"]["resource_unresolved_arms"] != 8:
        raise RuntimeError("V21j resource boundary drift")
    payload = copy.deepcopy(json.loads(BASE_CONTRACT.read_text()))
    payload.update(
        {
            "experiment": "v21j2_symbolic_factor_late_binding_remediation",
            "status": "frozen_after_v21j_failure_attribution_before_v21j2_outcome",
            "inference_class": "outcome_informed_mechanism_remediation_not_heldout",
            "outcome_visibility": {
                **payload["outcome_visibility"],
                "v21j_targeted_panel_seen": True,
                "v21j2_targeted_panel_seen": False,
            },
            "remediation": {
                "removed": "Cartesian assignment of every factor edge to coordinates",
                "replacement": "streaming sphere-edge satisfaction bit mask on coordinate DAG",
                "threshold_changes": 0,
                "target_changes": 0,
                "gate_changes": 0,
            },
        }
    )
    payload["source_artifact_sha256"] = {
        "helixatlas_path/resolution_equivalence.py": sha256(
            Path("helixatlas_path/resolution_equivalence.py")
        ),
        "helixatlas_path/sphere_evidence.py": sha256(
            Path("helixatlas_path/sphere_evidence.py")
        ),
        "helixatlas_path/sphere_automaton.py": sha256(
            Path("helixatlas_path/sphere_automaton.py")
        ),
        "kmer_sphere_v21j_resolution_late_binding.py": sha256(
            Path("kmer_sphere_v21j_resolution_late_binding.py")
        ),
        "kmer_sphere_v21j2_symbolic_factor.py": sha256(
            Path("kmer_sphere_v21j2_symbolic_factor.py")
        ),
        str(AMENDMENT): sha256(AMENDMENT),
        str(BASE_CONTRACT): sha256(BASE_CONTRACT),
        str(BASE_RESULT): sha256(BASE_RESULT),
        str(v21j.v21i.CONTRACT): sha256(v21j.v21i.CONTRACT),
        str(v21j.f3.CONTRACT): sha256(v21j.f3.CONTRACT),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run() -> dict:
    original = v21j.CONTRACT
    try:
        v21j.CONTRACT = CONTRACT
        return v21j.run()
    finally:
        v21j.CONTRACT = original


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
