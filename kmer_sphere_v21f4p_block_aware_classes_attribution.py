"""Post-hoc attribution for frozen V21f4p development results."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from kmer_sphere_v21f4n_repeat_generalization import DEVELOPMENT as V21F4N_RESULT
from kmer_sphere_v21f4o_residual_path_blocks_attribution import (
    ATTRIBUTION as V21F4O_ATTRIBUTION,
)
from kmer_sphere_v21f4p_block_aware_classes import CONTRACT, DEVELOPMENT


ATTRIBUTION = Path("results/kmer_sphere_v21f4p_block_aware_classes_attribution.json")


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    result = json.loads(DEVELOPMENT.read_text())
    v21f4n = json.loads(V21F4N_RESULT.read_text())
    v21f4o = json.loads(V21F4O_ATTRIBUTION.read_text())
    rescue_ids = set(contract["rescue_h1_ids"])
    positives = [row for row in result["rows"] if row["sample_type"] == "two_strain"]
    rescue = [row for row in positives if row["cell_id"] in rescue_ids]
    retention = [row for row in positives if row["cell_id"] not in rescue_ids]
    nulls = [row for row in result["rows"] if row["sample_type"] == "no_target"]
    member_counts = [row["top_set_member_count"] for row in positives]
    class_counts = [row["top_set_class_count"] for row in positives]
    sensitivity = {}
    for floor in (0.5, 0.2, 0.05, 0.01):
        minimum = math.log(floor)
        sensitivity[str(floor)] = sum(
            row["truth_class_relative_log_evidence"] >= minimum for row in positives
        )
    payload = {
        "experiment": "kmer_sphere_v21f4p_block_aware_classes_attribution",
        "status": "posthoc_read_only_audit",
        "development_passed": result["passed"],
        "reserved_heldout_opened": False,
        "stage_comparison": {
            "complete_development_cells": 39,
            "v21f4n_presence_h1": v21f4n["summary"]["development"]["metrics"]["complete_observable_cells"] - 10,
            "v21f4n_truth_class_top": 27,
            "v21f4n_exact_representative": 25,
            "v21f4o_presence_h1": v21f4o["overall"]["h1"],
            "v21f4o_truth_class_top": v21f4o["overall"]["denoised_truth_class_top"],
            "v21f4o_exact_representative": v21f4o["overall"]["denoised_exact_top"],
            "v21f4p_top_set_truth": sum(row["truth_in_top_evidence_set"] for row in positives),
            "v21f4p_exact_representative": sum(row["representative_is_truth"] for row in positives),
        },
        "rescue": {
            "cells": len(rescue),
            "top_set_truth": sum(row["truth_in_top_evidence_set"] for row in rescue),
            "exact_representative": sum(row["representative_is_truth"] for row in rescue),
        },
        "retention": {
            "cells": len(retention),
            "top_set_truth": sum(row["truth_in_top_evidence_set"] for row in retention),
            "exact_representative": sum(row["representative_is_truth"] for row in retention),
        },
        "uncertainty": {
            "resolved_cells": sum(row["class_status"] == "resolved" for row in positives),
            "multi_explanation_cells": sum(row["class_status"] == "multi_explanation" for row in positives),
            "top_set_member_count_median": float(np.median(member_counts)),
            "top_set_member_count_minimum": min(member_counts),
            "top_set_member_count_maximum": max(member_counts),
            "top_set_two_class_cells": sum(value == 2 for value in class_counts),
        },
        "likelihood_floor_sensitivity": {
            "truth_coverage_by_floor_out_of_38": sensitivity,
            "worst_truth_class_relative_log_evidence": min(
                row["truth_class_relative_log_evidence"] for row in positives
            ),
        },
        "specificity": {
            "no_target_cells": len(nulls),
            "no_target_h1": sum(row["presence_status"] == "h1_added" for row in nulls),
        },
        "non_exact_rows": [
            {
                key: row[key]
                for key in (
                    "cell_id", "block_truth_rank", "truth_block_log_evidence_gap",
                    "truth_class_relative_log_evidence", "top_set_class_count",
                    "top_set_member_count", "class_status",
                )
            }
            for row in positives if not row["representative_is_truth"]
        ],
    }
    ATTRIBUTION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    run()
