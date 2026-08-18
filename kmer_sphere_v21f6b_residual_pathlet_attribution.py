"""Outcome-preserving attribution of the frozen V21f6b confirmation failure."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import kmer_sphere_v21f4v_adaptive_history_certificate as v
import kmer_sphere_v21f6b_residual_pathlet_confirmation as b


RESULT = Path(
    "results/kmer_sphere_v21f6b_residual_pathlet_attribution.json"
)


def run() -> dict:
    confirmation = json.loads(b.CONFIRMATION.read_text())
    contract = json.loads(b.CONTRACT.read_text())
    loci = b._load_loci(contract)
    result_by_cell = {row["cell_id"]: row for row in confirmation["rows"]}

    oracle_mismatch_rows = []
    missed_observable_rows = []
    for source in contract["cells"]:
        if source["sample_type"] != "two_strain":
            continue
        result = result_by_cell[source["cell_id"]]
        if result["h1_emitted"] and not result["presence_observable"]:
            local, motif_bases = loci[source["locus_id"]]
            pairs, alternate = b._materialize(source, local, motif_bases)
            truth = alternate[b.PATH_START : b.PATH_END]
            evidence = v._truth_evidence(pairs, local, truth, 420)
            pathlets = result["discovery"]["pathlets"]
            oracle_mismatch_rows.append({
                "cell_id": source["cell_id"],
                "locus_id": source["locus_id"],
                "geometry_stratum": source["geometry_stratum"],
                "truth_edge_observable_fraction": evidence[
                    "truth_edge_observable_fraction"
                ],
                "old_truth_block_eligible": evidence["truth_block_eligible"],
                "old_truth_artifact_eligible": evidence[
                    "truth_artifact_eligible"
                ],
                "old_complete_truth_supporting_fragments": evidence[
                    "truth_supporting_fragments"
                ],
                "old_complete_truth_maximum_coordinate_fragments": evidence[
                    "truth_maximum_coordinate_fragments"
                ],
                "old_presence_reason": evidence[
                    "presence_observability_reason"
                ],
                "local_pathlet_count": len(pathlets),
                "local_pathlet_lengths": [row["length"] for row in pathlets],
                "local_pathlet_base_events": [
                    row["base_event_count"] for row in pathlets
                ],
                "local_pathlet_supporting_fragments": [
                    row["supporting_fragment_count"] for row in pathlets
                ],
                "local_pathlet_cycle_window_fraction": [
                    row["maximum_cycle_window_fraction"] for row in pathlets
                ],
                "all_languages_truth_compatible": result[
                    "all_languages_truth_compatible"
                ],
            })
        if result["presence_observable"] and not result["h1_emitted"]:
            missed_observable_rows.append({
                "cell_id": source["cell_id"],
                "locus_id": source["locus_id"],
                "geometry_stratum": source["geometry_stratum"],
                "prior_presence_status": result["prior_presence_status"],
                "raw_novel_kmer_observations": result["discovery"][
                    "raw_novel_kmer_observations"
                ],
                "replicated_coordinate_kmers": result["discovery"][
                    "replicated_coordinate_kmers"
                ],
                "discovery_reason": result["discovery"]["reason"],
            })

    observable = [
        row for row in confirmation["rows"]
        if row["sample_type"] == "two_strain" and row["presence_observable"]
    ]
    control_challenges = [
        {
            "cell_id": row["cell_id"],
            "sample_type": row["sample_type"],
            "replicated_coordinate_kmers": row["discovery"][
                "replicated_coordinate_kmers"
            ],
            "rejected_pathlets": row["discovery"]["rejected_pathlets"],
        }
        for row in confirmation["rows"]
        if row["sample_type"] != "two_strain"
        and row["discovery"]["replicated_coordinate_kmers"]
    ]
    payload = {
        "schema_version": 1,
        "experiment": "v21f6b_frozen_failure_attribution",
        "confirmation_passed": confirmation["passed"],
        "call_or_threshold_changed": False,
        "formal_failed_checks": sorted(
            name for name, passed in confirmation["checks"].items() if not passed
        ),
        "prior_presence_status_in_observable_subset": dict(sorted(Counter(
            row["prior_presence_status"] for row in observable
        ).items())),
        "oracle_mismatch": {
            "count": len(oracle_mismatch_rows),
            "truth_compatible_count": sum(
                row["all_languages_truth_compatible"]
                for row in oracle_mismatch_rows
            ),
            "rows": oracle_mismatch_rows,
            "interpretation": (
                "the preregistered observability label evaluates the complete "
                "truth candidate and counted one supporting fragment, whereas "
                "the local pathlet representation found two-fragment exact "
                "support; this explains the label disagreement but does not "
                "retroactively pass the safety gate"
            ),
        },
        "missed_observable": {
            "count": len(missed_observable_rows),
            "zero_replicated_coordinate_kmer_count": sum(
                row["replicated_coordinate_kmers"] == 0
                for row in missed_observable_rows
            ),
            "rows": missed_observable_rows,
            "interpretation": (
                "exact coordinate-level k-mer replication is more conservative "
                "and less sensitive than the candidate-injected likelihood oracle"
            ),
        },
        "target_mechanism_coverage": {
            "presence_observable_cells": len(observable),
            "prior_h0_sufficient_cells": sum(
                row["prior_presence_status"] == "h0_sufficient"
                for row in observable
            ),
            "interpretation": (
                "the fresh design did not materialize a presence-observable "
                "h0_sufficient cell, so its preregistered rescue gate could not "
                "be exercised"
            ),
        },
        "control_challenges": {
            "cells_with_replicated_coordinate_kmers": len(control_challenges),
            "plugins_emitted": confirmation["summary"]["control_plugins"],
            "rows": control_challenges,
        },
        "causal_attribution": {
            "algorithmic_precision_signal": (
                "supported: all five positive languages retained truth and all "
                "48 controls were negative"
            ),
            "algorithmic_sensitivity_signal": (
                "limited: four of seven old-oracle-observable positive cells "
                "had no exact replicated coordinate k-mer"
            ),
            "evaluation_mismatch": (
                "material: complete-path observability and local-pathlet "
                "observability are not the same estimand"
            ),
            "design_coverage_failure": (
                "material: no old h0_sufficient miss existed in the "
                "presence-observable subset"
            ),
        },
        "sealed_boundary": confirmation["sealed_boundary"],
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    output = run()
    print(json.dumps({
        "formal_failed_checks": output["formal_failed_checks"],
        "oracle_mismatch": output["oracle_mismatch"],
        "missed_observable": output["missed_observable"],
        "target_mechanism_coverage": output["target_mechanism_coverage"],
        "control_challenges": output["control_challenges"],
    }, indent=2, sort_keys=True))

