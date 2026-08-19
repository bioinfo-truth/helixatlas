"""Freeze and replay the V21j4 exact requirement-map feasibility cache."""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path

import kmer_sphere_v21j3_full_development as v21j3
from kmer_sphere_v21b_observable_benchmark import sha256

CONTRACT = Path("results/kmer_sphere_v21j4_feasibility_cache_contract.json")
RESULT = Path("results/kmer_sphere_v21j4_feasibility_cache_development.json")
BASE_CONTRACT = v21j3.CONTRACT
BASE_RESULT = v21j3.RESULT
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21j4-feasibility-cache-preregistration.md"
)

DECISION_FIELDS = (
    "cell_id",
    "arm",
    "local_h1",
    "e0_truth_accepted",
    "compatible_factor_count",
    "pair_opinion_count",
    "opinions_with_members",
    "paired_output_factor_count",
    "paired_informative",
    "paired_status",
    "truth_after_pair",
    "recovered",
    "output_is_input_subset",
    "carrier_changed_by_pair_plugin",
    "paths_materialized",
    "resource_unresolved",
)

FUNCTIONAL_SUMMARY_FIELDS = (
    "cells",
    "rows",
    "e0_truth_observable_cells",
    "positive_e0_truth_accepted_arms",
    "positive_e0_truth_absent_arms",
    "resource_unresolved_arms",
    "source_reuse_violations",
    "wrong_exact_calls",
    "rank_pruning",
    "reference_candidate_count",
    "maximum_stored_state_count",
    "maximum_lifted_nodes",
    "maximum_observed_edges",
    "maximum_transition_classes",
    "maximum_observed_blocks",
    "maximum_pair_opinions",
    "maximum_local_factors",
    "narrow",
    "wide",
)


def _decision_rows(rows: list[dict]) -> list[dict]:
    return sorted(
        ({field: row[field] for field in DECISION_FIELDS} for row in rows),
        key=lambda row: (row["cell_id"], row["arm"]),
    )


def _digest(rows: list[dict]) -> str:
    return hashlib.sha256(
        json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def prepare_contract() -> dict:
    baseline = json.loads(BASE_RESULT.read_text())
    if baseline["passed"] or {
        name for name, passed in baseline["checks"].items() if not passed
    } != {"filter_state_bound"}:
        raise RuntimeError("V21j3 single-filter-work failure boundary drift")
    payload = copy.deepcopy(json.loads(BASE_CONTRACT.read_text()))
    payload.update(
        {
            "experiment": "v21j4_exact_requirement_feasibility_cache",
            "status": "frozen_after_v21j3_work_attribution_before_v21j4_replay",
            "inference_class": "outcome_informed_computational_equivalence_replay",
            "outcome_visibility": {
                **payload["outcome_visibility"],
                "v21j3_full_development_seen": True,
                "v21j4_full_development_seen": False,
            },
            "remediation": {
                "cache_scope": "one local factor within one cell arm",
                "cache_key": "canonical tuple of coordinate-specific required edges",
                "cache_value": "exact Boolean path feasibility",
                "threshold_changes": 0,
                "membership_changes_allowed": 0,
                "panel_changes": 0,
            },
            "decision_fields": list(DECISION_FIELDS),
            "baseline_decision_sha256": _digest(_decision_rows(baseline["rows"])),
            "functional_summary_fields": list(FUNCTIONAL_SUMMARY_FIELDS),
            "minimum_compatibility_cache_hits": 1,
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
        str(PREREGISTRATION): sha256(PREREGISTRATION),
        str(BASE_CONTRACT): sha256(BASE_CONTRACT),
        str(BASE_RESULT): sha256(BASE_RESULT),
        str(v21j3.V21I3_CONTRACT): sha256(v21j3.V21I3_CONTRACT),
        str(v21j3.V21I3_RESULT): sha256(v21j3.V21I3_RESULT),
        str(v21j3.V21J2_CONTRACT): sha256(v21j3.V21J2_CONTRACT),
        str(v21j3.V21J2_RESULT): sha256(v21j3.V21J2_RESULT),
        str(v21j3.v21i.V21B): sha256(v21j3.v21i.V21B),
        str(v21j3.f3.CONTRACT): sha256(v21j3.f3.CONTRACT),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    baseline = json.loads(BASE_RESULT.read_text())
    original = v21j3.CONTRACT
    try:
        v21j3.CONTRACT = CONTRACT
        payload = v21j3.run()
    finally:
        v21j3.CONTRACT = original

    decision_rows = _decision_rows(payload["rows"])
    decision_digest = _digest(decision_rows)
    baseline_digest = contract["baseline_decision_sha256"]
    functional_match = all(
        payload["summary"][field] == baseline["summary"][field]
        for field in contract["functional_summary_fields"]
    )
    payload["checks"].update(
        {
            "decision_equivalence": decision_digest == baseline_digest,
            "functional_summary_equivalence": functional_match,
            "feasibility_cache_used": payload["summary"][
                "total_compatibility_cache_hits"
            ]
            >= contract["minimum_compatibility_cache_hits"],
        }
    )
    payload["summary"].update(
        {
            "baseline_maximum_visited_filter_states": baseline["summary"][
                "maximum_visited_filter_states"
            ],
            "visited_filter_state_reduction": baseline["summary"][
                "maximum_visited_filter_states"
            ]
            - payload["summary"]["maximum_visited_filter_states"],
            "visited_filter_state_reduction_fraction": 1
            - payload["summary"]["maximum_visited_filter_states"]
            / baseline["summary"]["maximum_visited_filter_states"],
            "decision_sha256": decision_digest,
        }
    )
    payload["passed"] = all(payload["checks"].values())
    payload["decision"] = (
        "computational_equivalence_passed_advance_to_genome_disjoint_qualification"
        if payload["passed"]
        else "retain_v21i3_and_publish_v21j4_boundary"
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
