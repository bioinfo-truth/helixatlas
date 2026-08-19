"""Freeze and replay the bounded relative-coordinate sphere bridge."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import kmer_sphere_v21i_pair_independent_development as v21i
from helixatlas_path import SphereEvidenceConfig
from kmer_sphere_v21b_observable_benchmark import sha256

CONTRACT = Path("results/kmer_sphere_v21i4_bounded_bridge_contract.json")
RESULT = Path("results/kmer_sphere_v21i4_bounded_bridge_development.json")
BASELINE_CONTRACT = Path(
    "results/kmer_sphere_v21i3_factor_scoped_consensus_contract.json"
)
BASELINE_RESULT = Path(
    "results/kmer_sphere_v21i3_factor_scoped_consensus_development.json"
)

TARGETS = {
    ("GCF_019249765.2", "donor_segment", "gapped_wide"),
    ("GCF_032450655.1", "tandem_repeat", "gapped_narrow"),
    ("GCF_051861795.1", "substitution", "gapped_wide"),
}
ARTIFACT = ("GCF_949820605.1", "substitution", "gapped_narrow")


def prepare_contract() -> dict:
    baseline_contract = json.loads(BASELINE_CONTRACT.read_text())
    baseline = json.loads(BASELINE_RESULT.read_text())
    if not baseline["passed"]:
        raise RuntimeError("V21i3 baseline is not passing")
    config = SphereEvidenceConfig(**baseline_contract["path_carrier"])
    payload = {
        "schema_version": 1,
        "experiment": "v21i4_bounded_relative_coordinate_sphere_bridge",
        "issue": "https://github.com/bioinfo-truth/helixatlas/issues/107",
        "status": "frozen_after_targeted_mechanism_audit_before_full_replay",
        "inference_class": "development_not_outcome_blind_not_heldout",
        "outcome_visibility": {
            "v21i3_full_development_outcomes_seen": True,
            "targeted_positive_cells_inspected": 3,
            "targeted_artifact_cells_inspected": 1,
            "matched_no_target_cells_inspected": 4,
            "full_v21i4_replay_seen": False,
            "parameter_grid_searched": False,
            "independent_confirmation_claimed": False,
        },
        "experimental_unit": "source genome",
        "nesting": baseline_contract["nesting"],
        "within_cell_control": baseline_contract["within_cell_control"],
        "blocking": baseline_contract["blocking"],
        "technical_seed": baseline_contract["technical_seed"],
        "development_accessions": baseline_contract["development_accessions"],
        "reserved_heldout_accessions": baseline_contract[
            "reserved_heldout_accessions"
        ],
        "geometries": baseline_contract["geometries"],
        "contexts": baseline_contract["contexts"],
        "sample_types": baseline_contract["sample_types"],
        "path_carrier": asdict(config),
        "caller": {
            "bridge_trigger": "at least one replicated non-major local factor",
            "coordinate_system": "unique H0 k-mer anchors plus ordered read-walk offsets",
            "coordinate_consensus": "at least 80 percent of within-read coordinate votes",
            "bridge_interval_edges": [
                config.minimum_bridge_edges,
                config.maximum_bridge_edges,
            ],
            "bridge_paths": "all exact-length sphere paths up to four per endpoint event",
            "bridge_budget": "at most one bridge macro transition per complete path",
            "bridge_role": "carrier completion only; bridge creates no local or paired evidence",
            "local_and_paired_merge": baseline_contract["caller"],
            "complete_path_materialization": "disabled during inference",
            "exact_identity_output": "disabled in this development replay",
        },
        "targeted_mechanism_audit": {
            "positive_targets": sorted(TARGETS),
            "artifact_target": ARTIFACT,
            "observed_positive_gap_edges": [8, 21, 21],
            "observed_artifact_gap_edges": 50,
            "targeted_positive_truth_e0_recovery": "3/3",
            "targeted_artifact_truth_e0_recovery": "0/1",
            "matched_no_target_h1": "0/4",
        },
        "gates": {
            **baseline_contract["gates"],
            "minimum_e0_truth_observable_cells": 25,
            "minimum_narrow_correct_recovery": baseline["summary"]["narrow"][
                "correct_recovery"
            ],
            "minimum_wide_correct_recovery": baseline["summary"]["wide"][
                "correct_recovery"
            ],
            "minimum_narrow_pairing_delta": baseline["summary"]["narrow"]["delta"],
            "minimum_wide_pairing_delta": baseline["summary"]["wide"]["delta"],
            "maximum_bridge_walks": config.maximum_bridge_walks,
            "maximum_bridges_per_path": config.maximum_bridges_per_path,
            "minimum_targeted_truth_e0_recovery": 3,
            "maximum_artifact_truth_e0_recovery": 0,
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
            "kmer_sphere_v21i4_bounded_bridge.py": sha256(
                Path("kmer_sphere_v21i4_bounded_bridge.py")
            ),
            str(BASELINE_CONTRACT): sha256(BASELINE_CONTRACT),
            str(BASELINE_RESULT): sha256(BASELINE_RESULT),
            **{
                name: digest
                for name, digest in baseline_contract[
                    "source_artifact_sha256"
                ].items()
                if name
                not in {
                    "helixatlas_path/sphere_automaton.py",
                    "helixatlas_path/sphere_evidence.py",
                    "kmer_sphere_v21i_pair_independent_development.py",
                }
            },
        },
        "caller_input_excludes": baseline_contract["caller_input_excludes"],
        "stopping_rule": (
            "publish the full replay without changing coordinate consensus, bridge "
            "interval, one-bridge budget, path cap, resource bounds, or gates; this "
            "remains a revealed development result"
        ),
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
        if (row["accession"], row["context"], row["geometry"]) in TARGETS
    ]
    artifact = [
        row
        for row in positive_correct
        if (row["accession"], row["context"], row["geometry"]) == ARTIFACT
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
        "bounded_bridge_passed_revealed_development_replay"
        if payload["passed"]
        else "publish_bounded_bridge_boundary_and_retain_v21i3"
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
