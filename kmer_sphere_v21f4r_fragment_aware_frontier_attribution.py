"""Read-only attribution of the frozen V21f4r development result."""

from __future__ import annotations

import json
from pathlib import Path

from helixatlas_path import FragmentFrontierConfig, propose_fragment_aware_frontier
import kmer_sphere_v21f4q_fresh_validation as v21f4q
from kmer_sphere_v21f4r_fragment_aware_frontier import CONTRACT, DEVELOPMENT


ATTRIBUTION = Path("results/kmer_sphere_v21f4r_fragment_aware_frontier_attribution.json")


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    result = json.loads(DEVELOPMENT.read_text())
    q_contract = json.loads(v21f4q.CONTRACT.read_text())
    cells = {row["cell_id"]: row for row in q_contract["cells"]}
    loci = v21f4q._load_loci(q_contract)
    by_id = {row["cell_id"]: row for row in result["rows"]}
    frozen_misses = [
        cell_id for cell_id in contract["beam_pruned_ids"]
        if not by_id[cell_id]["truth_in_frontier"]
    ]
    expansion_rows = []
    for cell_id in frozen_misses:
        row = cells[cell_id]
        local, motif_bases = loci[row["locus_id"]]
        pairs, alternate = v21f4q._materialize_cell(row, local, motif_bases)
        truth = alternate[v21f4q.PATH_START : v21f4q.PATH_END]
        expanded = propose_fragment_aware_frontier(
            pairs,
            local[v21f4q.PATH_START : v21f4q.PATH_START + 20],
            local[v21f4q.PATH_END - 20 : v21f4q.PATH_END],
            v21f4q._residual_config(),
            FragmentFrontierConfig(portfolio_beam_width=768, maximum_paths=256),
        )
        expansion_rows.append({
            "cell_id": cell_id,
            "frozen_peak_states": by_id[cell_id]["portfolio_peak_states"],
            "expanded_peak_states": expanded["portfolio_peak_states"],
            "expanded_states": expanded["expanded_states"],
            "truth_recovered": truth in [item["sequence"] for item in expanded["rows"]],
            "frontier_paths": len(expanded["rows"]),
        })
    positives = [row for row in result["rows"] if row["sample_type"] == "two_strain"]
    control_types = ("no_target", "systematic_error", "chimera")
    payload = {
        "experiment": "kmer_sphere_v21f4r_fragment_aware_frontier_attribution",
        "status": "posthoc_read_only_audit",
        "frozen_development_passed": result["passed"],
        "reserved_heldout_opened": False,
        "proposal": {
            "frozen_beam_cases": len(contract["beam_pruned_ids"]),
            "frozen_truth_recovered": result["metrics"]["beam_truth_recovered"],
            "frozen_misses_at_portfolio_cap": sum(
                by_id[cell_id]["portfolio_peak_states"] == 512 for cell_id in frozen_misses
            ),
            "posthoc_768_truth_recovered": sum(row["truth_recovered"] for row in expansion_rows),
            "posthoc_rows": expansion_rows,
        },
        "presence": {
            "positive_statuses": {
                status: sum(row["artifact_presence_status"] == status for row in positives)
                for status in ("h1_added", "molecule_or_cycle_ambiguous", "h0_sufficient")
            },
            "single_fragment_old_eligible": sum(row["single_fragment_old_eligible"] for row in positives),
            "single_fragment_h1": sum(row["single_fragment_promoted_to_h1"] for row in positives),
            "previous_multi_fragment_h1": result["metrics"]["previous_multi_fragment_h1"],
        },
        "controls": {
            kind: {
                "cells": sum(row["sample_type"] == kind for row in result["rows"]),
                "h1": sum(
                    row["sample_type"] == kind and row["artifact_presence_status"] == "h1_added"
                    for row in result["rows"]
                ),
                "ambiguous": sum(
                    row["sample_type"] == kind
                    and row["artifact_presence_status"] == "molecule_or_cycle_ambiguous"
                    for row in result["rows"]
                ),
            }
            for kind in control_types
        },
        "interpretation_boundary": {
            "768_state_result_is_posthoc_not_a_frozen_pass": True,
            "adaptive_expansion_trigger_may_use_saturation_but_not_truth": True,
            "v21f4q_and_v21f4r_rows_are_development_only": True,
        },
    }
    ATTRIBUTION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    run()
