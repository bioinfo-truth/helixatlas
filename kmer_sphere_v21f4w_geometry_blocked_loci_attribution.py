"""Post-outcome attribution for the frozen V21f4w failure."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import kmer_sphere_v21f4q_fresh_validation as v21f4q
from kmer_sphere_v21f4n_repeat_generalization import PATH_END, PATH_START
import kmer_sphere_v21f4v_adaptive_history_certificate as v21f4v
import kmer_sphere_v21f4w_geometry_blocked_loci as v21f4w


ATTRIBUTION = Path("results/kmer_sphere_v21f4w_geometry_blocked_loci_attribution.json")
POSTHOC_HISTORIES = (3, 6, 8, 12, 16, 24)


def run() -> dict:
    contract = json.loads(v21f4w.CONTRACT.read_text())
    result = json.loads(v21f4w.CONFIRMATION.read_text())
    loci = v21f4q._load_loci(contract)
    source_by_id = {row["cell_id"]: row for row in contract["cells"]}
    escalated = [row for row in result["rows"] if row["history_stage_count"] > 1]
    trajectories = []
    for frozen_row in escalated:
        source = source_by_id[frozen_row["cell_id"]]
        local, motif_bases = loci[source["locus_id"]]
        pairs, alternate = v21f4w._materialize_cell(source, local, motif_bases)
        truth = alternate[PATH_START:PATH_END]
        truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest()
        stages = []
        for histories in POSTHOC_HISTORIES:
            stage = v21f4v._run_stage(
                pairs, local, source["insert_mean"], histories
            )
            stages.append({
                "histories_per_node": histories,
                "artifact_presence_status": stage["artifact_presence_status"],
                "component_count": stage["component_count"],
                "component_sequence_sha256": stage["component_sequence_sha256"],
                "truth_in_proposal": (
                    stage["major_path"] == truth or truth in stage["frontier_sequences"]
                ),
                "truth_in_component_set": truth_hash in stage["component_sequence_sha256"],
                "portfolio_peak_states": stage["portfolio_peak_states"],
            })
        trajectories.append({
            "cell_id": source["cell_id"],
            "accession": source["accession"],
            "locus_id": source["locus_id"],
            "technical_seed": source["technical_seed"],
            "frozen_certificate_status": frozen_row["search_certificate_status"],
            "frozen_reported_status": frozen_row["artifact_presence_status"],
            "posthoc_stages": stages,
            "posthoc_wrong_h1_histories": [
                row["histories_per_node"] for row in stages
                if row["artifact_presence_status"] == "h1_added"
                and not row["truth_in_component_set"]
            ],
            "posthoc_stable_adjacent_pairs": [
                [left["histories_per_node"], right["histories_per_node"]]
                for left, right in zip(stages, stages[1:])
                if left["artifact_presence_status"] == right["artifact_presence_status"]
                and left["component_sequence_sha256"] == right["component_sequence_sha256"]
            ],
        })

    positives = [row for row in result["rows"] if row["sample_type"] == "two_strain"]
    presence = [row for row in positives if row["presence_observable"]]
    identity_observable = [
        row for row in positives if row["path_observable"] and row["presence_observable"]
    ]
    identity_h1 = [
        row for row in identity_observable if row["artifact_presence_status"] == "h1_added"
    ]
    presence_only = [
        row for row in positives if row["presence_observable"] and not row["path_observable"]
    ]
    failed = [key for key, passed in result["gates"].items() if not passed]
    payload = {
        "experiment": "kmer_sphere_v21f4w_geometry_blocked_loci_attribution",
        "frozen_confirmation_passed": result["passed"],
        "failed_frozen_gates": failed,
        "geometry_enrichment": {
            "predicted_high_escalated_cells": result["summary"]["high_pressure_escalated_cells"],
            "predicted_high_escalating_units": result["summary"]["high_pressure_escalating_units"],
            "companion_escalated_cells": result["summary"]["companion_escalated_cells"],
            "high_minus_companion_rate": result["summary"]["high_minus_companion_escalation_rate"],
            "conclusion": "geometry-only blocking enriched the frozen adaptive trigger",
        },
        "frozen_escalated_cells": {
            "count": len(escalated),
            "terminally_stable": sum(
                row["search_certificate_status"] == "search_stable_within_schedule"
                for row in escalated
            ),
            "search_incomplete_ambiguous": sum(
                row["search_certificate_status"] == "search_incomplete_ambiguous"
                for row in escalated
            ),
            "uncertified_reported_h1": result["summary"]["uncertified_reported_h1"],
        },
        "estimand_audit": {
            "presence_observable_cells": len(presence),
            "identity_observable_path_and_presence_cells": len(identity_observable),
            "presence_observable_but_path_unobservable_cells": len(presence_only),
            "presence_only_cell_ids": [row["cell_id"] for row in presence_only],
            "identity_observable_h1_coverage": (
                len(identity_h1) / len(identity_observable) if identity_observable else 0.0
            ),
            "identity_observable_h1_truth_rate": (
                sum(row["truth_in_component_set"] is True for row in identity_h1)
                / len(identity_h1) if identity_h1 else 0.0
            ),
            "conclusion": (
                "presence evidence can be observable when the exact path is not; exact "
                "component identity requires the intersection of path and presence observability"
            ),
        },
        "posthoc_history_trajectories": trajectories,
        "mechanistic_conclusions": [
            "the frozen geometry score successfully enriched adaptive activation",
            "two changing terminal component sets were safely suppressed as search_incomplete_ambiguous",
            "one stable H0 plateau still omitted a presence-observable truth path",
            "the stable H0 plateau persisted through histories 16 and became a wrong H1 at 24",
            "adjacent quota stability is not a search-completeness proof",
            "raising a fixed history quota cannot repair the failure safely",
        ],
        "next_mechanism": (
            "replace quota-plateau certification with closure over observed specific-edge and "
            "fragment-linkage equivalence classes; emit ambiguity unless every evidence class "
            "has a represented compatible path history"
        ),
        "posthoc_results_reclassify_frozen_failure": False,
        "adaptive_branch_coverage_gap_closed": False,
        "v21g_readiness_review_authorized": False,
        "v21g_opened": False,
        "reserved_heldout_opened": False,
    }
    ATTRIBUTION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    run()
