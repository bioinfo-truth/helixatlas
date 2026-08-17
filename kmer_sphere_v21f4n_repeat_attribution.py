"""Post-hoc attribution for the frozen V21f4n outcome.

This audit does not alter the caller, contract, gates, or primary result.  It
separates natural-sampling observability, H0/H1 presence, denoised identity, and
copy-flow inference, then reruns only failed fully-observable presence cells to
recover the residual-path failure reason omitted from the compact result rows.
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

from helixatlas_path import pursue_residual_path, rank_sphere_path_frontier
from helixatlas_path.paired_residual import _unlinked_mates
from kmer_sphere_v21f4n_repeat_generalization import (
    CONTRACT,
    DEVELOPMENT,
    LOCAL_LENGTH,
    PATH_END,
    PATH_START,
    _fasta_paths,
    _load_longest,
    _materialize_cell,
    _corridor_config,
    _residual_config,
)


ATTRIBUTION = Path("results/kmer_sphere_v21f4n_repeat_generalization_attribution.json")


def _cell_metrics(rows: list[dict]) -> dict:
    complete = [row for row in rows if row["all_truth_edges_observed"]]
    h1 = [row for row in complete if row["reported"]]
    truth_top = [row for row in complete if row.get("top_class_contains_truth", False)]
    exact_top = [row for row in complete if row.get("top_representative_is_truth", False)]
    return {
        "positive_cells": len(rows),
        "complete_observable_cells": len(complete),
        "complete_observable_rate": len(complete) / len(rows) if rows else None,
        "h1_among_complete": len(h1),
        "h1_rate_among_complete": len(h1) / len(complete) if complete else None,
        "truth_class_top_among_complete": len(truth_top),
        "truth_class_coverage_among_complete": (
            len(truth_top) / len(complete) if complete else None
        ),
        "exact_top_among_complete": len(exact_top),
        "exact_rate_among_complete": len(exact_top) / len(complete) if complete else None,
        "truth_class_top_given_h1": len(truth_top) / len(h1) if h1 else None,
        "exact_top_given_h1": len(exact_top) / len(h1) if h1 else None,
    }


def _group_metrics(rows: list[dict], field: str) -> dict:
    values = sorted({row[field] for row in rows}, key=str)
    return {
        str(value): _cell_metrics([row for row in rows if row[field] == value])
        for value in values
    }


def _presence_failure_audit(rows: list[dict], contract: dict) -> dict:
    failed = [
        row for row in rows
        if row["all_truth_edges_observed"] and not row["reported"]
    ]
    paths = _fasta_paths()
    loci = {}
    for panel in contract["panel"]:
        sequence = _load_longest(paths[panel["accession"]])
        for locus in panel["loci"]:
            loci[locus["locus_id"]] = (
                sequence[locus["contig_start"] : locus["contig_start"] + LOCAL_LENGTH],
                locus["motif_bases"],
            )
    diagnostics = []
    for output_row in failed:
        local, motif_bases = loci[output_row["locus_id"]]
        materialized = {**output_row, "motif_bases": motif_bases}
        pairs, _, major, _ = _materialize_cell(materialized, local)
        entrance = major[PATH_START : PATH_START + 20]
        exit_node = major[PATH_END - 20 : PATH_END]
        frontier = rank_sphere_path_frontier(
            pairs,
            entrance,
            exit_node,
            _residual_config(),
            _corridor_config(output_row["insert_mean"]),
        )
        presence = pursue_residual_path(
            _unlinked_mates(pairs),
            entrance,
            exit_node,
            _residual_config(),
        )
        replay_status = frontier.get("presence_status", frontier["status"])
        if replay_status != output_row["presence_status"]:
            raise RuntimeError(f"presence replay changed for {output_row['cell_id']}")
        detail = presence if "presence_status" in frontier else frontier
        diagnostics.append({
            "cell_id": output_row["cell_id"],
            "split": output_row["split"],
            "presence_status": replay_status,
            "reason": detail["reason"],
            "replicated_specific_edges": detail.get("replicated_specific_edges"),
            "residual_fragments": detail.get("residual_fragments"),
            "net_gain": detail.get("net_gain"),
            "raw_path_count": output_row["raw_path_count"],
        })
    return {
        "cells": len(diagnostics),
        "status_counts": dict(sorted(Counter(row["presence_status"] for row in diagnostics).items())),
        "reason_counts": dict(sorted(Counter(row["reason"] for row in diagnostics).items())),
        "diagnostics": diagnostics,
    }


def run() -> dict:
    result = json.loads(DEVELOPMENT.read_text())
    contract = json.loads(CONTRACT.read_text())
    positives = [row for row in result["rows"] if row["sample_type"] == "two_strain"]
    no_targets = [row for row in result["rows"] if row["sample_type"] == "no_target"]
    reported = [row for row in positives if row["reported"]]
    complete_h1 = [
        row for row in positives if row["all_truth_edges_observed"] and row["reported"]
    ]
    payload = {
        "experiment": "kmer_sphere_v21f4n_repeat_generalization_attribution",
        "status": "posthoc_read_only_audit",
        "primary_result_passed": result["passed"],
        "reserved_heldout_opened": False,
        "overall_funnel": _cell_metrics(positives),
        "by_split": _group_metrics(positives, "split"),
        "descriptive_factors": {
            field: _group_metrics(positives, field)
            for field in (
                "alternate_depth", "insert_mean", "topology", "quality_profile",
                "copies", "motif_bases", "locus_id",
            )
        },
        "presence_failure_audit": _presence_failure_audit(positives, contract),
        "denoising_stage": {
            "complete_h1_cells": len(complete_h1),
            "truth_absent_from_all_denoised_classes": sum(
                row.get("truth_class_rank") is None for row in complete_h1
            ),
            "truth_class_not_top": sum(
                row.get("truth_class_rank") not in (None, 1) for row in complete_h1
            ),
            "truth_class_top": sum(row.get("truth_class_rank") == 1 for row in complete_h1),
            "exact_top": sum(row.get("top_representative_is_truth", False) for row in complete_h1),
        },
        "copy_flow_stage": {
            "reported_positive_cells": len(reported),
            "flow_identifiable_perfect_cells": sum(
                row.get("flow_status") in {"unique", "bounded"}
                for row in positives if row["topology"] == "perfect"
            ),
            "truth_covered_when_identifiable": sum(
                row.get("copy_truth_covered") is True for row in positives
            ),
        },
        "specificity": {
            "no_target_cells": len(no_targets),
            "no_target_h1_reports": sum(row["reported"] for row in no_targets),
        },
        "duplicate_boundary": {
            "primary_cells_with_exact_duplicates_removed": sum(
                row.get("duplicates_removed", 0) > 0 for row in positives
            ),
            "interpretation": (
                "Without UMI or physical start/end metadata, two identical read pairs "
                "cannot be labeled as PCR duplicates versus independent molecules."
            ),
        },
    }
    ATTRIBUTION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    run()
