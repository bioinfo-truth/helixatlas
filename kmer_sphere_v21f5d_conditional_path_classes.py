"""Run the revealed-label V21f5d conditional path-class mechanism test."""

from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

from helixatlas_path import (
    ConditionalPathConfig,
    FragmentLikelihoodConfig,
    infer_conditional_path_classes,
    propose_adaptive_fragment_frontier,
    score_artifact_aware_presence,
    score_residual_path_blocks,
    sequence_is_compatible,
)
from helixatlas_path.likelihood import _common_scoring_flanks
from helixatlas_path.paired_residual import _unlinked_mates
from kmer_sphere_v21f4n_repeat_generalization import PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f4s_adaptive_frontier as s
import kmer_sphere_v21f4v_adaptive_history_certificate as v
import kmer_sphere_v21f5b_fragment_error_class as b
import kmer_sphere_v21f5c_cycle_error_likelihood as c


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/86"
RESULT = Path("results/kmer_sphere_v21f5d_conditional_path_classes.json")
CONFIG = ConditionalPathConfig()


def _artifact_stage(pairs, local: str, insert_mean: int) -> tuple[str, dict]:
    initial, expanded = v._frontier_configs(3)
    proposal = propose_adaptive_fragment_frontier(
        pairs,
        local[PATH_START : PATH_START + 20],
        local[PATH_END - 20 : PATH_END],
        q._residual_config(),
        initial,
        expanded,
    )
    major = proposal.get("major_path")
    frontier = proposal.get("rows", [])
    if not major or not frontier:
        return major, {
            "status": "non_identifiable",
            "reason": "no_frontier_rows",
            "rows": [],
            "reference_candidate_count": 0,
        }
    flank_config = FragmentLikelihoodConfig(
        mapping_kmer=21,
        minimum_mapping_kmers=3,
        scoring_flank_bases=80,
    )
    left, right = _common_scoring_flanks(
        _unlinked_mates(pairs),
        [major, *(row["sequence"] for row in frontier)],
        flank_config,
    )
    block = score_residual_path_blocks(
        pairs,
        major,
        frontier,
        left,
        right,
        v._block_config(insert_mean),
    )
    return major, score_artifact_aware_presence(block, s._artifact_config())


def _select_cases() -> list[tuple[object, dict, str, int, str]]:
    selections = []
    specifications = (
        (
            b,
            b.CONTRACT,
            lambda row: (
                row["accession"] == "GCF_026015545.1"
                and row["locus_id"].endswith("_1")
                and row["sample_type"] == "two_strain"
                and row.get("condition") == "wide_linkage"
                and row["technical_seed"] == 2026090101
            ),
            "wide_positive",
        ),
        (
            c,
            c.CONTRACT,
            lambda row: (
                row["accession"] == "GCF_026015515.1"
                and row["locus_id"].endswith("_1")
                and row["sample_type"] == "two_strain"
                and row["technical_seed"] == 2026090202
            ),
            "overlap_positive",
        ),
    )
    for module, contract_path, positive_selector, label in specifications:
        contract = json.loads(contract_path.read_text())
        positive = next(row for row in contract["cells"] if positive_selector(row))
        selections.append((module, positive, label, len(selections), str(contract_path)))
        for sample_type in ("no_target", "systematic_error", "chimera"):
            control = next(
                row for row in contract["cells"]
                if row["accession"] == positive["accession"]
                and row["locus_id"] == positive["locus_id"]
                and row["sample_type"] == sample_type
            )
            selections.append((
                module,
                control,
                f"{label}_{sample_type}",
                len(selections),
                str(contract_path),
            ))
    return selections


def _run_case(module, source: dict, label: str, contract_path: str) -> dict:
    contract = json.loads(Path(contract_path).read_text())
    loci = q._load_loci(contract)
    local, motif_bases = loci[source["locus_id"]]
    pairs, alternate = module._materialize(source, local, motif_bases)
    truth = alternate[PATH_START:PATH_END] if alternate else None
    major, artifact = _artifact_stage(pairs, local, source["insert_mean"])
    conditional = (
        infer_conditional_path_classes(
            pairs,
            major,
            artifact,
            v._block_config(source["insert_mean"]),
            CONFIG,
        )
        if major else {
            "status": "non_identifiable",
            "reason": "major_path_missing",
            "classes": [],
            "reference_candidate_count": 0,
        }
    )
    compatible = [
        row for row in conditional["classes"]
        if truth is not None and sequence_is_compatible(row, truth)
    ]
    exact_truth = [
        row for row in conditional["classes"]
        if truth is not None and row.get("exact_sequence") == truth
    ]
    best = compatible[0] if compatible else (
        conditional["classes"][0] if conditional["classes"] else None
    )
    return {
        "label": label,
        "cell_id": source["cell_id"],
        "accession": source["accession"],
        "locus_id": source["locus_id"],
        "sample_type": source["sample_type"],
        "insert_mean": source["insert_mean"],
        "pair_count": len(pairs),
        "pair_multiset_sha256": q._pairs_sha256(pairs),
        "artifact_status": artifact["status"],
        "conditional_status": conditional["status"],
        "conditional_reason": conditional["reason"],
        "class_count": len(conditional["classes"]),
        "truth_compatible": bool(compatible) if truth is not None else None,
        "exact_truth": bool(exact_truth) if truth is not None else None,
        "best_fixed_positions": best["fixed_position_count"] if best else 0,
        "best_fixed_internal_positions": (
            best["fixed_internal_position_count"] if best else 0
        ),
        "best_unresolved_positions": best["unresolved_position_count"] if best else 0,
        "best_ambiguous_positions": best["ambiguous_position_count"] if best else 0,
        "best_compatible_fragments": best["compatible_fragment_count"] if best else 0,
        "left_flank_bases": conditional.get("left_flank_bases"),
        "right_flank_bases": conditional.get("right_flank_bases"),
        "duplicate_audit_present": conditional.get("duplicates") is not None,
        "reference_candidate_count": (
            artifact.get("reference_candidate_count", 0)
            + conditional.get("reference_candidate_count", 0)
        ),
        "truth_sequence_sha256": (
            hashlib.sha256(truth.encode()).hexdigest() if truth else None
        ),
        "classes": conditional["classes"],
        "diagnostics": conditional.get("diagnostics", []),
    }


def run() -> dict:
    rows = [
        _run_case(module, source, label, contract_path)
        for module, source, label, _, contract_path in _select_cases()
    ]
    wide = next(row for row in rows if row["label"] == "wide_positive")
    overlap = next(row for row in rows if row["label"] == "overlap_positive")
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    replay = _select_cases()[0]
    deterministic = _run_case(replay[0], replay[1], replay[2], replay[4]) == rows[0]
    checks = {
        "wide_truth_compatible": wide["truth_compatible"] is True,
        "wide_internal_fixed": wide["best_fixed_internal_positions"] >= 40,
        "overlap_exact_truth": overlap["exact_truth"] is True,
        "matched_controls_emit_no_class": all(row["class_count"] == 0 for row in controls),
        "duplicate_audit_active": all(
            row["duplicate_audit_present"]
            for row in rows if row["artifact_status"] == "h1_added"
        ),
        "zero_reference_candidates": sum(
            row["reference_candidate_count"] for row in rows
        ) == 0,
        "deterministic": deterministic,
    }
    summary = {
        "cells": len(rows),
        "positives": sum(row["sample_type"] == "two_strain" for row in rows),
        "controls": len(controls),
        "artifact_status_counts": dict(sorted(Counter(
            row["artifact_status"] for row in rows
        ).items())),
        "conditional_status_counts": dict(sorted(Counter(
            row["conditional_status"] for row in rows
        ).items())),
        "truth_compatible_positives": sum(
            row["truth_compatible"] is True for row in rows
        ),
        "exact_truth_positives": sum(row["exact_truth"] is True for row in rows),
        "control_classes": sum(row["class_count"] for row in controls),
        "reference_candidate_count": sum(
            row["reference_candidate_count"] for row in rows
        ),
    }
    payload = {
        "experiment": "v21f5d_revealed_label_conditional_path_classes",
        "issue": ISSUE,
        "scope": "small_revealed_label_mechanism_test",
        "config": CONFIG.__dict__,
        "checks": checks,
        "passed": all(checks.values()),
        "summary": summary,
        "rows": rows,
        "v21g_authorized": False,
        "reserved_heldout_opened": False,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    print(json.dumps(run()["summary"], indent=2, sort_keys=True))
