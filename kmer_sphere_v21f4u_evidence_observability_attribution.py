"""Post-outcome attribution for the frozen V21f4u confirmation failure."""

from __future__ import annotations

import json
from pathlib import Path

import kmer_sphere_v21f4q_fresh_validation as v21f4q
import kmer_sphere_v21f4u_evidence_observability as v21f4u


ATTRIBUTION = Path("results/kmer_sphere_v21f4u_evidence_observability_attribution.json")


def run_attribution() -> dict:
    contract = json.loads(v21f4u.CONTRACT.read_text())
    result = json.loads(v21f4u.CONFIRMATION.read_text())
    development = json.loads(v21f4u.DEVELOPMENT.read_text())
    miss = next(
        row for row in result["rows"]
        if row["sample_type"] == "two_strain"
        and row["path_observable"]
        and not row["truth_in_proposal"]
    )
    loci = v21f4q._load_loci(contract)
    local, motif_bases = loci[miss["locus_id"]]
    quota_rows = []
    for histories in (0, 1, 2, 3, 4, 5, 6, 8, 12, 16):
        row = v21f4u._run_cell(
            miss,
            local,
            motif_bases,
            histories=histories,
        )
        quota_rows.append({
            "histories_per_node": histories,
            "truth_in_proposal": row["truth_in_proposal"],
            "artifact_presence_status": row["artifact_presence_status"],
            "truth_in_component_set": row["truth_in_component_set"],
            "portfolio_peak_states": row["portfolio_peak_states"],
            "adaptive_expanded": row["adaptive_expanded"],
        })
    summary = result["summary"]
    payload = {
        "experiment": "kmer_sphere_v21f4u_evidence_observability_attribution",
        "frozen_confirmation_passed": result["passed"],
        "failed_frozen_gates": [key for key, passed in result["gates"].items() if not passed],
        "development": {
            "known_v21f4t_miss_recovered": development["known_miss_recovered"],
            "lost_baseline_path_hits": development["summary"]["lost_baseline_path_hits"],
            "new_false_h1_identity": development["summary"]["new_false_h1_identity"],
        },
        "fresh_confirmation_layers": {
            "positive_cells": summary["positive_cells"],
            "path_observable_cells": summary["path_observable_cells"],
            "path_observable_truth_proposed": round(
                summary["path_observable_proposal_recall"]
                * summary["path_observable_cells"]
            ),
            "presence_observable_cells": summary["presence_observable_cells"],
            "presence_observable_h1_calls": summary["presence_observable_h1_calls"],
            "presence_observable_h1_truth_retained": round(
                summary["presence_observable_h1_conditional_truth_in_component_set"]
                * summary["presence_observable_h1_calls"]
            ),
            "presence_unobservable_h1": summary["presence_unobservable_h1"],
            "h1_bearing_units": summary["h1_bearing_units"],
        },
        "fresh_miss": {
            key: miss[key] for key in (
                "cell_id", "accession", "locus_id", "copies", "topology",
                "alternate_depth", "insert_mean", "quality_profile",
                "presence_observable", "truth_supporting_fragments",
                "truth_maximum_coordinate_fragments",
                "initial_portfolio_peak_states", "portfolio_peak_states",
                "adaptive_expanded",
            )
        },
        "posthoc_history_quota": quota_rows,
        "posthoc_minimum_truth_recovery_histories": min(
            row["histories_per_node"] for row in quota_rows if row["truth_in_proposal"]
        ),
        "posthoc_false_h1_history_quotas": [
            row["histories_per_node"] for row in quota_rows
            if row["artifact_presence_status"] == "h1_added"
            and not row["truth_in_component_set"]
        ],
        "controls": summary["control_status_counts"],
        "interpretation": (
            "a fixed three-history quota was sufficient for the revealed miss but "
            "not the fresh reconvergence; six histories recovered the fresh truth, "
            "while intermediate quotas four and five exposed a wrong H1 component"
        ),
        "v21f4t_reclassified": False,
        "reserved_heldout_opened": False,
        "v21g_authorized": False,
        "decision_boundary": (
            "posthoc quota results cannot convert the frozen V21f4u failure into a pass"
        ),
    }
    ATTRIBUTION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    run_attribution()
