"""Post-hoc identity and evidence attribution for frozen V21f4o results."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from helixatlas_path import infer_layered_repeat_state, rank_sphere_path_frontier
from kmer_sphere_v21f4n_repeat_generalization import (
    PATH_END,
    PATH_START,
    _corridor_config,
    _materialize_cell,
    _repeat_config,
    _residual_config,
)
from kmer_sphere_v21f4o_residual_path_blocks import (
    CONTRACT,
    DEVELOPMENT,
    _cells_by_id,
    _locus_materialization,
)


ATTRIBUTION = Path("results/kmer_sphere_v21f4o_residual_path_blocks_attribution.json")


def _summary(rows: list[dict]) -> dict:
    h1 = [row for row in rows if row["new_status"] == "h1_added"]
    return {
        "cells": len(rows),
        "h1": len(h1),
        "block_truth_rank_one": sum(row.get("truth_block_rank") == 1 for row in h1),
        "denoised_truth_class_present": sum(row.get("truth_class_rank") is not None for row in h1),
        "denoised_truth_class_top": sum(row.get("truth_class_rank") == 1 for row in h1),
        "denoised_exact_top": sum(row.get("top_representative_is_truth", False) for row in h1),
    }


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    development = json.loads(DEVELOPMENT.read_text())
    cell_contract = _cells_by_id()
    loci = _locus_materialization(contract)
    rescue_ids = set(contract["development_rescue_ids"])
    positive_rows = [row for row in development["rows"] if row["sample_type"] == "two_strain"]
    identity = []
    for output_row in positive_rows:
        row = cell_contract[output_row["cell_id"]]
        local, motif_bases = loci[row["locus_id"]]
        pairs, alternate, source, _ = _materialize_cell(
            {**row, "motif_bases": motif_bases}, local
        )
        truth = alternate[PATH_START:PATH_END]
        frontier = rank_sphere_path_frontier(
            pairs,
            source[PATH_START : PATH_START + 20],
            source[PATH_END - 20 : PATH_END],
            _residual_config(),
            _corridor_config(row["insert_mean"]),
        )
        audit = {
            **output_row,
            "group": "rescue" if output_row["cell_id"] in rescue_ids else "retention",
            "truth_class_rank": None,
            "top_representative_is_truth": False,
        }
        if output_row["new_status"] == "h1_added" and frontier.get("rows"):
            layered = infer_layered_repeat_state(
                pairs, frontier["rows"], frontier["major_path"], _repeat_config()
            )
            truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest()
            truth_class = next(
                (
                    group for group in layered["denoised"]["classes"]
                    if truth_hash in group["member_sequence_sha256"]
                ),
                None,
            )
            top = layered["denoised"]["classes"][0]
            audit["truth_class_rank"] = truth_class["rank"] if truth_class else None
            audit["top_representative_is_truth"] = top["representative_sequence"] == truth
        identity.append(audit)
    rescue = [row for row in identity if row["group"] == "rescue"]
    retention = [row for row in identity if row["group"] == "retention"]
    nulls = [row for row in development["rows"] if row["sample_type"] == "no_target"]
    rescue_h1 = [row for row in rescue if row["new_status"] == "h1_added"]
    null_net = [row["best_path_net_gain"] for row in nulls if row["best_path_net_gain"] is not None]
    rescue_net = [row["best_path_net_gain"] for row in rescue_h1]
    payload = {
        "experiment": "kmer_sphere_v21f4o_residual_path_blocks_attribution",
        "status": "posthoc_read_only_audit",
        "development_passed": development["passed"],
        "reserved_heldout_opened": False,
        "overall": _summary(identity),
        "rescue": _summary(rescue),
        "retention": _summary(retention),
        "evidence_mode": {
            "rescued_by_single_multi_event_fragment": sum(
                row["best_path_supporting_fragments"] == 1 for row in rescue_h1
            ),
            "rescued_by_multiple_specific_fragments": sum(
                (row["best_path_supporting_fragments"] or 0) >= 2 for row in rescue_h1
            ),
            "rescued_fragment_event_range": [
                min(row["best_path_maximum_fragment_events"] for row in rescue_h1),
                max(row["best_path_maximum_fragment_events"] for row in rescue_h1),
            ],
        },
        "separation": {
            "rescue_h1_net_gain_minimum": min(rescue_net),
            "rescue_h1_net_gain_median": float(np.median(rescue_net)),
            "no_target_net_gain_maximum": max(null_net),
            "no_target_net_gain_median": float(np.median(null_net)),
            "no_target_maximum_fragment_events": max(
                row["best_path_maximum_fragment_events"] or 0 for row in nulls
            ),
            "no_target_h1": sum(row["new_status"] == "h1_added" for row in nulls),
        },
        "remaining_failure": next(
            row for row in rescue if row["new_status"] != "h1_added"
        ),
        "rows": identity,
    }
    ATTRIBUTION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    run()
