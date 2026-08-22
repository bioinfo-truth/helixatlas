"""Freeze and replay factor-scoped bounded sphere bridges."""

from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path

import kmer_sphere_v21i4_bounded_bridge as v21i4
import kmer_sphere_v21i_pair_independent_development as v21i
from kmer_sphere_v21b_observable_benchmark import sha256

CONTRACT = Path("results/kmer_sphere_v21i5_factor_scoped_bridge_contract.json")
RESULT = Path("results/kmer_sphere_v21i5_factor_scoped_bridge_development.json")
BASELINE_CONTRACT = v21i4.CONTRACT
BASELINE_RESULT = v21i4.RESULT


def prepare_contract() -> dict:
    baseline_contract = json.loads(BASELINE_CONTRACT.read_text())
    baseline = json.loads(BASELINE_RESULT.read_text())
    if baseline["passed"] or baseline["summary"]["e0_truth_observable_gain"] != 3:
        raise RuntimeError("V21i4 failed-resource boundary drift")
    payload = copy.deepcopy(baseline_contract)
    payload.update(
        {
            "experiment": "v21i5_factor_scoped_bounded_sphere_bridge",
            "status": "frozen_after_targeted_factor_scope_audit_before_full_replay",
            "outcome_visibility": {
                **baseline_contract["outcome_visibility"],
                "v21i4_full_development_outcomes_seen": True,
                "targeted_factor_scope_positive_cells_inspected": 3,
                "targeted_factor_scope_artifact_cells_inspected": 1,
                "full_v21i5_replay_seen": False,
            },
            "targeted_mechanism_audit": {
                **baseline_contract["targeted_mechanism_audit"],
                "factor_scope": (
                    "a bridge endpoint must occur in a read walk carrying the "
                    "same replicated local factor"
                ),
                "factor_scoped_positive_truth_e0_recovery": "3/3",
                "factor_scoped_artifact_truth_e0_recovery": "0/1",
                "target_factor_bridge_walk_counts": [2043, 1228, 1836],
                "artifact_factor_bridge_walk_count": 553,
            },
            "stopping_rule": (
                "publish the full replay without changing factor scope, coordinate "
                "consensus, bridge interval, one-bridge budget, path cap, resource "
                "bounds, or gates; this remains a revealed development result"
            ),
        }
    )
    payload["caller"].update(
        {
            "bridge_scope": (
                "per local-factor alternative; at least one endpoint occurs in a "
                "read walk bearing that factor"
            ),
            "union_carrier": (
                "alternatives share the observed graph but retain separate bridge opinions"
            ),
        }
    )
    inherited = baseline_contract["source_artifact_sha256"]
    payload["source_artifact_sha256"] = {
        "helixatlas_path/sphere_automaton.py": sha256(
            Path("helixatlas_path/sphere_automaton.py")
        ),
        "helixatlas_path/sphere_evidence.py": sha256(
            Path("helixatlas_path/sphere_evidence.py")
        ),
        "kmer_sphere_v21i_pair_independent_development.py": sha256(
            Path("kmer_sphere_v21i_pair_independent_development.py")
        ),
        "kmer_sphere_v21i5_factor_scoped_bridge.py": sha256(
            Path("kmer_sphere_v21i5_factor_scoped_bridge.py")
        ),
        str(BASELINE_CONTRACT): sha256(BASELINE_CONTRACT),
        str(BASELINE_RESULT): sha256(BASELINE_RESULT),
        **{
            name: digest
            for name, digest in inherited.items()
            if name
            not in {
                "helixatlas_path/sphere_automaton.py",
                "helixatlas_path/sphere_evidence.py",
                "kmer_sphere_v21i_pair_independent_development.py",
                "kmer_sphere_v21i4_bounded_bridge.py",
            }
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    payload = v21i.run(CONTRACT)
    summary = payload["summary"]
    gates = contract["gates"]
    positive_correct = [
        row
        for row in payload["rows"]
        if row["arm"] == "correct" and row["sample_type"] == "two_strain"
    ]
    targeted = [
        row
        for row in positive_correct
        if (row["accession"], row["context"], row["geometry"])
        in v21i4.TARGETS
    ]
    artifact = [
        row
        for row in positive_correct
        if (row["accession"], row["context"], row["geometry"])
        == v21i4.ARTIFACT
    ]
    observable = (
        summary["narrow"]["e0_truth_observable_cells"]
        + summary["wide"]["e0_truth_observable_cells"]
    )
    targeted_recovered = sum(row["e0_truth_accepted"] is True for row in targeted)
    artifact_recovered = sum(row["e0_truth_accepted"] is True for row in artifact)
    payload["checks"].update(
        {
            "e0_observability_improved": observable
            >= gates["minimum_e0_truth_observable_cells"],
            "targeted_bridge_recovery": targeted_recovered
            >= gates["minimum_targeted_truth_e0_recovery"],
            "artifact_gap_not_bridged": artifact_recovered
            <= gates["maximum_artifact_truth_e0_recovery"],
            "bridge_bound_respected": summary["maximum_bridge_walks"]
            <= gates["maximum_bridge_walks"],
            "narrow_correct_nonregression": summary["narrow"]["correct_recovery"]
            >= gates["minimum_narrow_correct_recovery"],
            "wide_correct_nonregression": summary["wide"]["correct_recovery"]
            >= gates["minimum_wide_correct_recovery"],
            "narrow_pairing_delta_nonregression": summary["narrow"]["delta"]
            >= gates["minimum_narrow_pairing_delta"],
            "wide_pairing_delta_nonregression": summary["wide"]["delta"]
            >= gates["minimum_wide_pairing_delta"],
        }
    )
    summary.update(
        {
            "e0_truth_observable_cells": observable,
            "baseline_e0_truth_observable_cells": 22,
            "e0_truth_observable_gain": observable - 22,
            "targeted_bridge_truth_recovery": targeted_recovered,
            "artifact_truth_recovery": artifact_recovered,
        }
    )
    payload["passed"] = all(payload["checks"].values())
    payload["decision"] = (
        "factor_scoped_bridge_passed_revealed_development_replay"
        if payload["passed"]
        else "publish_factor_scoped_bridge_boundary_and_retain_v21i3"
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
