"""Read-only attribution of the frozen V21f4q prospective result."""

from __future__ import annotations

import json
from collections import Counter
from dataclasses import replace
from pathlib import Path

from helixatlas_path import rank_sphere_path_frontier
from helixatlas_path.benchmark import observed_edges, path_edges
import kmer_sphere_v21f4q_fresh_validation as v21f4q


ATTRIBUTION = Path("results/kmer_sphere_v21f4q_fresh_validation_attribution.json")


def _rate(rows: list[dict], key: str) -> float:
    return sum(row.get(key) is True for row in rows) / len(rows) if rows else 0.0


def run() -> dict:
    contract = json.loads(v21f4q.CONTRACT.read_text())
    result = json.loads(v21f4q.VALIDATION.read_text())
    loci = v21f4q._load_loci(contract)
    cells = {row["cell_id"]: row for row in contract["cells"]}
    positives = [row for row in result["rows"] if row["sample_type"] == "two_strain"]
    complete = [row for row in positives if row["all_truth_edges_observed"]]
    h1 = [row for row in complete if row["presence_status"] == "h1_added"]
    misses = [row for row in complete if row.get("truth_in_top_evidence_set") is not True]

    miss_rows = []
    for summary in misses:
        row = cells[summary["cell_id"]]
        local, motif_bases = loci[row["locus_id"]]
        pairs, alternate = v21f4q._materialize_cell(row, local, motif_bases)
        truth = alternate[v21f4q.PATH_START : v21f4q.PATH_END]
        required = path_edges(truth, 21)
        fragment_support = Counter()
        for pair in pairs:
            for edge in observed_edges([pair], 21) & required:
                fragment_support[edge] += 1
        frozen = rank_sphere_path_frontier(
            pairs,
            local[v21f4q.PATH_START : v21f4q.PATH_START + 20],
            local[v21f4q.PATH_END - 20 : v21f4q.PATH_END],
            v21f4q._residual_config(),
            v21f4q._corridor_config(row["insert_mean"]),
        )
        wide = rank_sphere_path_frontier(
            pairs,
            local[v21f4q.PATH_START : v21f4q.PATH_START + 20],
            local[v21f4q.PATH_END - 20 : v21f4q.PATH_END],
            replace(v21f4q._residual_config(), beam_width=1024),
            replace(v21f4q._corridor_config(row["insert_mean"]), maximum_paths=256),
        )
        frozen_sequences = [item["sequence"] for item in frozen.get("rows", [])]
        wide_sequences = [item["sequence"] for item in wide.get("rows", [])]
        major_is_truth = frozen.get("major_path") == truth
        if major_is_truth:
            attribution = "truth_selected_as_h0_major_component"
        elif truth in wide_sequences:
            attribution = "truth_pruned_by_frozen_beam"
        else:
            attribution = "truth_absent_after_wide_beam"
        miss_rows.append({
            "cell_id": row["cell_id"],
            "copies": row["copies"],
            "topology": row["topology"],
            "alternate_depth": row["alternate_depth"],
            "insert_mean": row["insert_mean"],
            "quality_profile": row["quality_profile"],
            "frozen_presence_status": summary["presence_status"],
            "frozen_frontier_paths": len(frozen_sequences),
            "truth_in_frozen_frontier": truth in frozen_sequences,
            "frozen_major_is_truth": major_is_truth,
            "truth_in_wide_frontier": truth in wide_sequences,
            "wide_frontier_paths": len(wide_sequences),
            "minimum_truth_edge_fragment_support": min(fragment_support.values()),
            "singleton_truth_edges": sum(value == 1 for value in fragment_support.values()),
            "attribution": attribution,
        })

    by_factor = {}
    for key in ("copies", "topology", "alternate_depth", "insert_mean", "quality_profile"):
        values = sorted({str(row[key]) for row in complete})
        by_factor[key] = {}
        for value in values:
            subset = [row for row in complete if str(row[key]) == value]
            by_factor[key][value] = {
                "complete_cells": len(subset),
                "presence": sum(row["presence_status"] == "h1_added" for row in subset),
                "truth_in_top_set": sum(row.get("truth_in_top_evidence_set") is True for row in subset),
                "exact_representative": sum(row.get("representative_is_truth") is True for row in subset),
            }

    control_modes = {}
    for sample_type in ("no_target", "systematic_error", "chimera"):
        subset = [
            row for row in result["rows"]
            if row["sample_type"] == sample_type and row["presence_status"] == "h1_added"
        ]
        control_modes[sample_type] = {
            "h1": len(subset),
            "resolved": sum(row["class_status"] == "resolved" for row in subset),
            "multi_explanation": sum(row["class_status"] == "multi_explanation" for row in subset),
            "evidence_modes": dict(sorted(Counter(row["evidence_mode"] for row in subset).items())),
        }

    payload = {
        "experiment": "kmer_sphere_v21f4q_fresh_validation_attribution",
        "status": "posthoc_read_only_audit",
        "contract_sha256": v21f4q.CONTRACT_SHA256,
        "frozen_validation_passed": result["passed"],
        "reserved_heldout_opened": False,
        "stage_decomposition": {
            "complete_observable_cells": len(complete),
            "presence_h1": len(h1),
            "truth_in_top_set": sum(row.get("truth_in_top_evidence_set") is True for row in complete),
            "exact_representative": sum(row.get("representative_is_truth") is True for row in complete),
            "truth_in_top_set_given_h1": _rate(h1, "truth_in_top_evidence_set"),
            "exact_representative_given_h1": _rate(h1, "representative_is_truth"),
            "truth_absent_from_frozen_frontier": len(miss_rows),
        },
        "miss_attribution": {
            "cells": len(miss_rows),
            "beam_pruned_truth": sum(row["attribution"] == "truth_pruned_by_frozen_beam" for row in miss_rows),
            "truth_selected_as_h0_major_component": sum(
                row["attribution"] == "truth_selected_as_h0_major_component" for row in miss_rows
            ),
            "truth_absent_after_wide_beam": sum(
                row["attribution"] == "truth_absent_after_wide_beam" for row in miss_rows
            ),
            "wide_beam_truth_recovered": sum(row["truth_in_wide_frontier"] for row in miss_rows),
            "rows": miss_rows,
        },
        "complete_observable_by_factor": by_factor,
        "control_attribution": control_modes,
        "interpretation_boundary": {
            "wide_beam_is_posthoc_diagnostic_not_a_validated_fix": True,
            "systematic_error_control_is_adversarial_not_a_prevalence_estimate": True,
            "technical_cells_are_nested_not_independent_replicates": True,
        },
    }
    ATTRIBUTION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    run()
