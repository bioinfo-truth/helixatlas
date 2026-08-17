"""Post-outcome attribution for the frozen V21f4t validation failure."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

from helixatlas_path import FragmentFrontierConfig, propose_fragment_aware_frontier
import kmer_sphere_v21f4q_fresh_validation as v21f4q
import kmer_sphere_v21f4t_fresh_locus_validation as v21f4t


ATTRIBUTION = Path("results/kmer_sphere_v21f4t_fresh_locus_validation_attribution.json")


def _status_counts(rows: list[dict]) -> dict[str, int]:
    return dict(sorted(Counter(row["artifact_presence_status"] for row in rows).items()))


def run_attribution() -> dict:
    contract = json.loads(v21f4t.CONTRACT.read_text())
    result = json.loads(v21f4t.VALIDATION.read_text())
    complete = [
        row for row in result["rows"]
        if row["sample_type"] == "two_strain" and row["all_truth_edges_observed"]
    ]
    complete_h1 = [
        row for row in complete if row["artifact_presence_status"] == "h1_added"
    ]
    unit_rows = result["summary"]["unit_rows"]
    zero_h1_units = [row for row in unit_rows if row["h1_cells"] == 0]

    miss = next(row for row in complete if not row["truth_in_proposal"])
    loci = v21f4q._load_loci(contract)
    local, motif_bases = loci[miss["locus_id"]]
    pairs, alternate = v21f4t._materialize_cell(miss, local, motif_bases)
    truth = alternate[v21f4t.PATH_START : v21f4t.PATH_END]
    wider = []
    for width, maximum_paths in ((1024, 256), (1536, 256), (2048, 512), (4096, 512)):
        config = FragmentFrontierConfig(
            portfolio_beam_width=width,
            maximum_paths=maximum_paths,
            edge_quota_fraction=0.25,
            coherence_quota_fraction=0.50,
            fragment_coherence_weight=1.0,
        )
        proposal = propose_fragment_aware_frontier(
            pairs,
            local[v21f4t.PATH_START : v21f4t.PATH_START + 20],
            local[v21f4t.PATH_END - 20 : v21f4t.PATH_END],
            v21f4q._residual_config(),
            config,
        )
        wider.append({
            "beam_width": width,
            "portfolio_peak_states": proposal["portfolio_peak_states"],
            "frontier_paths": len(proposal["rows"]),
            "truth_in_proposal": (
                proposal["major_path"] == truth
                or truth in [row["sequence"] for row in proposal["rows"]]
            ),
            "expanded_states": proposal["expanded_states"],
        })

    controls = {
        kind: [row for row in result["rows"] if row["sample_type"] == kind]
        for kind in ("no_target", "systematic_error", "chimera")
    }
    payload = {
        "experiment": "kmer_sphere_v21f4t_fresh_locus_validation_attribution",
        "frozen_validation_passed": result["passed"],
        "failed_frozen_gates": [key for key, passed in result["gates"].items() if not passed],
        "identity_estimand": {
            "complete_h1_calls": len(complete_h1),
            "complete_h1_truth_in_component_set": sum(
                row["truth_in_component_set"] is True for row in complete_h1
            ),
            "pooled_conditional_identity": (
                sum(row["truth_in_component_set"] is True for row in complete_h1)
                / len(complete_h1)
            ),
            "h1_bearing_units": sum(row["h1_cells"] > 0 for row in unit_rows),
            "all_units": len(unit_rows),
            "h1_bearing_unit_identity_rates": [
                row["h1_truth_in_component_set"] for row in unit_rows if row["h1_cells"] > 0
            ],
            "zero_h1_units": zero_h1_units,
            "frozen_zero_h1_unit_contribution": 0.0,
            "frozen_unit_macro_identity": result["summary"]["metrics"][
                "unit_macro_h1_truth_in_component_set"
            ],
            "interpretation": (
                "the frozen implementation assigned zero to a unit with no H1 calls, "
                "conflating conditional identity with selective coverage"
            ),
        },
        "presence": {
            "complete_cells": len(complete),
            "complete_status_counts": _status_counts(complete),
            "zero_h1_unit_complete_rows": [
                {
                    "cell_id": row["cell_id"],
                    "truth_in_proposal": row["truth_in_proposal"],
                    "artifact_presence_status": row["artifact_presence_status"],
                    "artifact_presence_reason": row["artifact_presence_reason"],
                }
                for row in complete
                if any(row["locus_id"] == unit["locus_id"] for unit in zero_h1_units)
            ],
        },
        "proposal": {
            "complete_truth_recovered": sum(row["truth_in_proposal"] is True for row in complete),
            "complete_cells": len(complete),
            "frozen_miss": {
                key: miss[key] for key in (
                    "cell_id", "accession", "locus_id", "copies", "topology",
                    "alternate_depth", "insert_mean", "quality_profile",
                    "technical_seed", "initial_portfolio_peak_states",
                    "portfolio_peak_states", "adaptive_expanded",
                )
            },
            "posthoc_wider_frontiers": wider,
            "interpretation": (
                "naive beam widening through 4096 states did not recover the one "
                "complete-edge proposal miss"
            ),
        },
        "controls": {
            kind: {"cells": len(rows), "status_counts": _status_counts(rows)}
            for kind, rows in controls.items()
        },
        "reserved_heldout_opened": False,
        "v21g_design_authorized": False,
        "decision_boundary": (
            "posthoc attribution cannot convert the frozen V21f4t failure into a pass"
        ),
    }
    ATTRIBUTION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    run_attribution()
