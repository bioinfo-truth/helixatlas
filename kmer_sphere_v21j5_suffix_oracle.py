"""Freeze and replay the V21j5 exact shared-suffix feasibility oracle."""

from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path

import kmer_sphere_v21j3_full_development as v21j3
import kmer_sphere_v21j4_feasibility_cache as v21j4
from kmer_sphere_v21b_observable_benchmark import sha256

CONTRACT = Path("results/kmer_sphere_v21j5_suffix_oracle_contract.json")
RESULT = Path("results/kmer_sphere_v21j5_suffix_oracle_development.json")
V21J4_CONTRACT = v21j4.CONTRACT
V21J4_RESULT = v21j4.RESULT
PREREGISTRATION = Path("docs/kmer-sphere-v21j5-suffix-oracle-preregistration.md")


def prepare_contract() -> dict:
    v21j3_result = json.loads(v21j3.RESULT.read_text())
    v21j4_result = json.loads(V21J4_RESULT.read_text())
    if (
        v21j4_result["passed"]
        or not v21j4_result["checks"]["decision_equivalence"]
        or not v21j4_result["checks"]["functional_summary_equivalence"]
        or {
            name for name, passed in v21j4_result["checks"].items() if not passed
        }
        != {"filter_state_bound"}
    ):
        raise RuntimeError("V21j4 exact-equivalence/resource boundary drift")
    payload = copy.deepcopy(json.loads(V21J4_CONTRACT.read_text()))
    payload.update(
        {
            "experiment": "v21j5_exact_shared_suffix_feasibility_oracle",
            "status": "frozen_after_v21j4_boundary_before_v21j5_replay",
            "inference_class": "outcome_informed_computational_equivalence_replay",
            "outcome_visibility": {
                **payload["outcome_visibility"],
                "v21j4_full_development_seen": True,
                "v21j5_full_development_seen": False,
            },
            "remediation": {
                "scope": "one factor within one cell arm",
                "whole_map_cache": "retained from V21j4",
                "suffix_key": [
                    "current coordinate-kmer node",
                    "bridge-used flag",
                    "factor mask",
                    "remaining canonical requirement tuple",
                ],
                "cache_value": "exact Boolean suffix feasibility",
                "threshold_changes": 0,
                "membership_changes_allowed": 0,
                "panel_changes": 0,
            },
            "baseline_decision_sha256": v21j4._digest(
                v21j4._decision_rows(v21j3_result["rows"])
            ),
            "minimum_suffix_cache_hits": 1,
            "v21j4_maximum_visited_filter_states": v21j4_result["summary"][
                "maximum_visited_filter_states"
            ],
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
        "kmer_sphere_v21j3_full_development.py": sha256(
            Path("kmer_sphere_v21j3_full_development.py")
        ),
        "kmer_sphere_v21j4_feasibility_cache.py": sha256(
            Path("kmer_sphere_v21j4_feasibility_cache.py")
        ),
        "kmer_sphere_v21j5_suffix_oracle.py": sha256(
            Path("kmer_sphere_v21j5_suffix_oracle.py")
        ),
        str(PREREGISTRATION): sha256(PREREGISTRATION),
        str(v21j3.CONTRACT): sha256(v21j3.CONTRACT),
        str(v21j3.RESULT): sha256(v21j3.RESULT),
        str(V21J4_CONTRACT): sha256(V21J4_CONTRACT),
        str(V21J4_RESULT): sha256(V21J4_RESULT),
        str(v21j3.V21I3_CONTRACT): sha256(v21j3.V21I3_CONTRACT),
        str(v21j3.V21I3_RESULT): sha256(v21j3.V21I3_RESULT),
        str(v21j3.v21i.V21B): sha256(v21j3.v21i.V21B),
        str(v21j3.f3.CONTRACT): sha256(v21j3.f3.CONTRACT),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    baseline = json.loads(v21j3.RESULT.read_text())
    original = v21j3.CONTRACT
    try:
        v21j3.CONTRACT = CONTRACT
        payload = v21j3.run()
    finally:
        v21j3.CONTRACT = original

    decision_rows = v21j4._decision_rows(payload["rows"])
    decision_digest = v21j4._digest(decision_rows)
    functional_match = all(
        payload["summary"][field] == baseline["summary"][field]
        for field in contract["functional_summary_fields"]
    )
    payload["checks"].update(
        {
            "decision_equivalence": decision_digest
            == contract["baseline_decision_sha256"],
            "functional_summary_equivalence": functional_match,
            "whole_map_cache_used": payload["summary"][
                "total_compatibility_cache_hits"
            ]
            >= contract["minimum_compatibility_cache_hits"],
            "suffix_cache_used": payload["summary"]["total_suffix_cache_hits"]
            >= contract["minimum_suffix_cache_hits"],
        }
    )
    payload["summary"].update(
        {
            "v21j3_maximum_visited_filter_states": baseline["summary"][
                "maximum_visited_filter_states"
            ],
            "v21j4_maximum_visited_filter_states": contract[
                "v21j4_maximum_visited_filter_states"
            ],
            "v21j3_visited_reduction_fraction": 1
            - payload["summary"]["maximum_visited_filter_states"]
            / baseline["summary"]["maximum_visited_filter_states"],
            "v21j4_visited_reduction_fraction": 1
            - payload["summary"]["maximum_visited_filter_states"]
            / contract["v21j4_maximum_visited_filter_states"],
            "decision_sha256": decision_digest,
        }
    )
    payload["passed"] = all(payload["checks"].values())
    payload["decision"] = (
        "suffix_equivalence_passed_advance_to_genome_disjoint_qualification"
        if payload["passed"]
        else "retain_v21i3_and_publish_v21j5_boundary"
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
