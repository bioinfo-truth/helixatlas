"""Freeze and run V21f4p block-aware denoised class ranking."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import resource
from pathlib import Path

from helixatlas_path import (
    infer_layered_repeat_state,
    rank_block_aware_classes,
    rank_sphere_path_frontier,
    score_residual_path_blocks,
)
from helixatlas_path.likelihood import FragmentLikelihoodConfig, _common_scoring_flanks
from helixatlas_path.paired_residual import _unlinked_mates
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4n_repeat_generalization import (
    PATH_END,
    PATH_START,
    _corridor_config,
    _materialize_cell,
    _repeat_config,
    _residual_config,
)
from kmer_sphere_v21f4o_residual_path_blocks import (
    CONTRACT as V21F4O_CONTRACT,
    DEVELOPMENT as V21F4O_DEVELOPMENT,
    PILOT as V21F4O_PILOT,
    _block_config,
    _cells_by_id,
    _locus_materialization,
)


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/56"
PREREG = Path("docs/kmer-sphere-v21f4p-block-aware-classes-preregistration.md")
SOURCE = Path("helixatlas_path/block_classes.py")
CONTRACT = Path("results/kmer_sphere_v21f4p_block_aware_classes_contract.json")
PILOT = Path("results/kmer_sphere_v21f4p_block_aware_classes_pilot.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4p_block_aware_classes_development.json")
CONTRACT_SHA256 = "ca17f7e01480e4bcd95528665f56a840419596eb9bb08e391eb74f41d1a4c4ce"
LIKELIHOOD_RATIO_FLOOR = 0.05
PILOT_IDS = (
    "GCF_009493705.1:GCF_009493705.1_v21f4n_1:two_strain:5:interrupted:0.5:420:constant:2026081805",
    "GCF_009493705.1:GCF_009493705.1_v21f4n_2:two_strain:3:perfect:2.0:420:cycle:2026081806",
    "GCF_019249765.2:GCF_019249765.2_v21f4n_1:two_strain:8:perfect:2.0:220:cycle:2026081806",
    "GCF_019249765.2:GCF_019249765.2_v21f4n_2:two_strain:5:perfect:2.0:420:constant:2026081806",
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def prepare_contract() -> dict:
    parent_contract = json.loads(V21F4O_CONTRACT.read_text())
    parent = json.loads(V21F4O_DEVELOPMENT.read_text())
    if not parent["passed"]:
        raise RuntimeError("V21f4o development did not authorize V21f4p")
    parent_by_id = {row["cell_id"]: row for row in parent["rows"]}
    rescue_h1 = [
        cell_id for cell_id in parent_contract["development_rescue_ids"]
        if parent_by_id[cell_id]["new_status"] == "h1_added"
    ]
    rescue_failed = [
        cell_id for cell_id in parent_contract["development_rescue_ids"]
        if parent_by_id[cell_id]["new_status"] != "h1_added"
    ]
    retention = list(parent_contract["development_retention_ids"])
    no_target = list(parent_contract["development_no_target_ids"])
    if not set(PILOT_IDS) <= set(rescue_h1):
        raise RuntimeError("pilot cell is not a frozen V21f4o rescue")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4p_block_aware_classes",
        "status": "frozen_before_v21f4p_outcomes",
        "issue": ISSUE,
        "boundary": {
            "presence_model": "frozen V21f4o",
            "development_only": True,
            "previous_internal_validation_is_diagnostic_only": True,
            "reserved_heldout_opened": False,
            "v21g_authorized": False,
        },
        "pilot_ids": list(PILOT_IDS),
        "rescue_h1_ids": rescue_h1,
        "rescue_failed_ids": rescue_failed,
        "retention_ids": retention,
        "no_target_ids": no_target,
        "counts": {
            "pilot": len(PILOT_IDS),
            "rescue_h1": len(rescue_h1),
            "rescue_failed": len(rescue_failed),
            "retention": len(retention),
            "no_target": len(no_target),
        },
        "fixed_class_model": {
            "initial_classes": "frozen V21f4n event-denoised classes",
            "class_score": "maximum member V21f4o molecule-lower-bound block net gain",
            "representative": "observed member with maximum block net gain",
            "likelihood_ratio_floor": LIKELIHOOD_RATIO_FLOOR,
            "maximum_log_evidence_gap": -math.log(LIKELIHOOD_RATIO_FLOOR),
            "multiplicity_reward": 0,
        },
        "gates": {
            "pilot_minimum_top_set_truth": 4,
            "pilot_minimum_exact_representative": 3,
            "rescue_minimum_top_set_truth": len(rescue_h1),
            "rescue_minimum_exact_representative": 7,
            "retention_minimum_top_set_truth": len(retention),
            "retention_minimum_exact_representative": 25,
            "required_no_target_h1": 0,
            "required_v21f4o_rescue_h1": len(rescue_h1),
            "required_v21f4o_retained_h1": len(retention),
            "zero_reference_candidates": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(SOURCE): sha256(SOURCE),
            str(V21F4O_CONTRACT): sha256(V21F4O_CONTRACT),
            str(V21F4O_PILOT): sha256(V21F4O_PILOT),
            str(V21F4O_DEVELOPMENT): sha256(V21F4O_DEVELOPMENT),
        },
        "caller_input_excludes": [
            "truth_sequence", "source_label", "fragment_start", "realized_insert",
            "observability", "reference_candidate_sequences", "permutation_null",
        ],
        "stopping_rule": (
            "pilot failure stops expansion; development failure stops fresh validation; "
            "reserved heldout remains sealed"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _run_cell(
    cell_id: str,
    cells: dict[str, dict],
    loci: dict[str, tuple[str, int]],
    *,
    include_truth: bool,
) -> dict:
    row = cells[cell_id]
    local, motif_bases = loci[row["locus_id"]]
    pairs, alternate, source, _ = _materialize_cell({**row, "motif_bases": motif_bases}, local)
    truth = alternate[PATH_START:PATH_END] if include_truth else None
    frontier = rank_sphere_path_frontier(
        pairs,
        source[PATH_START : PATH_START + 20],
        source[PATH_END - 20 : PATH_END],
        _residual_config(),
        _corridor_config(row["insert_mean"]),
    )
    major = frontier.get("major_path")
    frontier_rows = frontier.get("rows", [])
    if major and frontier_rows:
        flank_config = FragmentLikelihoodConfig(
            mapping_kmer=21, minimum_mapping_kmers=3, scoring_flank_bases=80
        )
        left, right = _common_scoring_flanks(
            _unlinked_mates(pairs),
            [major, *(item["sequence"] for item in frontier_rows)],
            flank_config,
        )
        block = score_residual_path_blocks(
            pairs, major, frontier_rows, left, right, _block_config(row["insert_mean"])
        )
    else:
        block = {
            "status": "non_identifiable", "rows": [], "reference_candidate_count": 0
        }
    output = {
        "cell_id": cell_id,
        "sample_type": row["sample_type"],
        "presence_status": block["status"],
        "frontier_paths": len(frontier_rows),
        "reference_candidate_count": block["reference_candidate_count"],
        "truth_in_top_evidence_set": None,
        "representative_is_truth": None,
        "old_truth_class_rank": None,
        "block_truth_rank": None,
        "truth_block_log_evidence_gap": None,
        "truth_class_relative_log_evidence": None,
        "top_set_class_count": None,
        "top_set_member_count": None,
        "top_set_maximum_class_gap": None,
        "class_status": None,
    }
    if block["status"] != "h1_added":
        return output
    layered = infer_layered_repeat_state(
        pairs, frontier_rows, major, _repeat_config()
    )
    ranked = rank_block_aware_classes(
        block["rows"],
        layered["denoised"],
        likelihood_ratio_floor=LIKELIHOOD_RATIO_FLOOR,
    )
    output.update({
        "class_status": ranked["status"],
        "top_set_class_count": ranked["top_evidence_set"]["class_count"],
        "top_set_member_count": ranked["top_evidence_set"]["member_count"],
        "top_set_maximum_class_gap": max(
            -item["relative_log_evidence"]
            for item in ranked["classes"] if item["in_top_evidence_set"]
        ),
        "class_count": ranked["class_count"],
    })
    if truth:
        truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest()
        old_truth = next(
            (
                item for item in layered["denoised"]["classes"]
                if truth_hash in item["member_sequence_sha256"]
            ),
            None,
        )
        block_truth = next(
            (item for item in block["rows"] if item["sequence"] == truth), None
        )
        new_truth = next(
            (
                item for item in ranked["classes"]
                if truth_hash in item["member_sequence_sha256"]
            ),
            None,
        )
        output.update({
            "truth_in_top_evidence_set": (
                truth_hash in ranked["top_evidence_set"]["member_sequence_sha256"]
            ),
            "representative_is_truth": (
                ranked["top_evidence_set"]["representative_sequence_sha256"] == truth_hash
            ),
            "old_truth_class_rank": old_truth["rank"] if old_truth else None,
            "block_truth_rank": block_truth["rank"] if block_truth else None,
            "truth_block_log_evidence_gap": (
                block["rows"][0]["net_gain"] - block_truth["net_gain"]
                if block_truth else None
            ),
            "truth_class_relative_log_evidence": (
                new_truth["relative_log_evidence"] if new_truth else None
            ),
        })
    return output


def _process_controls() -> dict:
    def sequence(base: str) -> str:
        return base * 20
    def digest(value: str) -> str:
        return hashlib.sha256(value.encode("ascii")).hexdigest()
    def member(value: str) -> dict:
        return {"raw_sequence": value, "raw_sequence_sha256": digest(value)}
    def old_class(rank: int, *values: str) -> dict:
        return {
            "class_id": f"class:{rank}", "rank": rank,
            "representative_sequence_sha256": digest(values[0]),
            "members": [member(value) for value in values],
        }
    def block(value: str, score: float) -> dict:
        return {
            "sequence": value, "net_gain": score, "eligible": True,
            "supporting_fragments": 1, "maximum_fragment_events": 3,
        }
    first, second, third, weak = map(sequence, "ACGT")
    reranked = rank_block_aware_classes(
        [block(first, 1.0), block(second, 10.0)],
        {"classes": [old_class(1, first), old_class(2, second)]},
        likelihood_ratio_floor=LIKELIHOOD_RATIO_FLOOR,
    )
    near = rank_block_aware_classes(
        [block(first, 10.0), block(second, 8.0), block(third, 6.0)],
        {"classes": [old_class(1, first), old_class(2, second), old_class(3, third)]},
        likelihood_ratio_floor=LIKELIHOOD_RATIO_FLOOR,
    )
    base = rank_block_aware_classes(
        [block(first, 5.0), block(second, 1.0)],
        {"classes": [old_class(1, first, second)]},
        likelihood_ratio_floor=LIKELIHOOD_RATIO_FLOOR,
    )
    expanded = rank_block_aware_classes(
        [block(first, 5.0), block(second, 1.0), block(weak, 0.5)],
        {"classes": [old_class(1, first, second, weak)]},
        likelihood_ratio_floor=LIKELIHOOD_RATIO_FLOOR,
    )
    return {
        "block_evidence_overrides_old_rank": (
            reranked["top_evidence_set"]["representative_sequence"] == second
        ),
        "near_tie_is_multi_explanation": (
            near["status"] == "multi_explanation"
            and near["top_evidence_set"]["class_count"] == 2
        ),
        "far_class_excluded": not near["classes"][2]["in_top_evidence_set"],
        "multiplicity_invariant": (
            base["classes"][0]["class_block_score"]
            == expanded["classes"][0]["class_block_score"]
        ),
        "representative_is_observed_member": (
            expanded["top_evidence_set"]["representative_sequence_sha256"]
            in expanded["top_evidence_set"]["member_sequence_sha256"]
        ),
    }


def _run_ids(ids: list[str], *, include_truth: bool) -> list[dict]:
    cells = _cells_by_id()
    loci = _locus_materialization(json.loads(V21F4O_CONTRACT.read_text()))
    return [
        _run_cell(cell_id, cells, loci, include_truth=include_truth)
        for cell_id in ids
    ]


def run_pilot() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4p contract changed")
    contract = json.loads(CONTRACT.read_text())
    rows = _run_ids(contract["pilot_ids"], include_truth=True)
    controls = _process_controls()
    repeated_controls = _process_controls()
    metrics = {
        "cells": len(rows),
        "truth_in_top_evidence_set": sum(row["truth_in_top_evidence_set"] is True for row in rows),
        "exact_representative": sum(row["representative_is_truth"] is True for row in rows),
    }
    gates = {
        "top_set_truth": metrics["truth_in_top_evidence_set"] >= contract["gates"]["pilot_minimum_top_set_truth"],
        "exact_representative": metrics["exact_representative"] >= contract["gates"]["pilot_minimum_exact_representative"],
        "process_controls": all(controls.values()),
        "deterministic_controls": controls == repeated_controls,
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "memory": _peak_rss_gib() <= contract["gates"]["maximum_peak_rss_gib"],
    }
    passed = all(gates.values())
    payload = {
        "experiment": contract["experiment"], "stage": "mechanism_pilot",
        "contract_sha256": CONTRACT_SHA256, "passed": passed,
        "development_expansion_authorized": passed,
        "fresh_validation_authorized": False,
        "reserved_heldout_opened": False,
        "metrics": metrics, "gates": gates, "controls": controls,
        "peak_rss_gib": _peak_rss_gib(), "rows": rows,
    }
    PILOT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run_development() -> dict:
    if not PILOT.exists() or not json.loads(PILOT.read_text())["passed"]:
        raise RuntimeError("frozen V21f4p pilot did not authorize expansion")
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4p contract changed")
    contract = json.loads(CONTRACT.read_text())
    rescue = _run_ids(contract["rescue_h1_ids"], include_truth=True)
    retention = _run_ids(contract["retention_ids"], include_truth=True)
    nulls = _run_ids(contract["no_target_ids"], include_truth=False)
    metrics = {
        "rescue_cells": len(rescue),
        "rescue_top_set_truth": sum(row["truth_in_top_evidence_set"] is True for row in rescue),
        "rescue_exact_representative": sum(row["representative_is_truth"] is True for row in rescue),
        "retention_cells": len(retention),
        "retention_top_set_truth": sum(row["truth_in_top_evidence_set"] is True for row in retention),
        "retention_exact_representative": sum(row["representative_is_truth"] is True for row in retention),
        "v21f4o_rescue_h1": sum(row["presence_status"] == "h1_added" for row in rescue),
        "v21f4o_retained_h1": sum(row["presence_status"] == "h1_added" for row in retention),
        "no_target_cells": len(nulls),
        "no_target_h1": sum(row["presence_status"] == "h1_added" for row in nulls),
        "multi_explanation_cells": sum(row["class_status"] == "multi_explanation" for row in rescue + retention),
    }
    controls = _process_controls()
    gates = {
        "rescue_top_set_truth": metrics["rescue_top_set_truth"] >= contract["gates"]["rescue_minimum_top_set_truth"],
        "rescue_exact_representative": metrics["rescue_exact_representative"] >= contract["gates"]["rescue_minimum_exact_representative"],
        "retention_top_set_truth": metrics["retention_top_set_truth"] >= contract["gates"]["retention_minimum_top_set_truth"],
        "retention_exact_representative": metrics["retention_exact_representative"] >= contract["gates"]["retention_minimum_exact_representative"],
        "presence_rescue": metrics["v21f4o_rescue_h1"] == contract["gates"]["required_v21f4o_rescue_h1"],
        "presence_retention": metrics["v21f4o_retained_h1"] == contract["gates"]["required_v21f4o_retained_h1"],
        "no_target_specificity": metrics["no_target_h1"] == contract["gates"]["required_no_target_h1"],
        "process_controls": all(controls.values()),
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rescue + retention + nulls),
        "memory": _peak_rss_gib() <= contract["gates"]["maximum_peak_rss_gib"],
    }
    passed = all(gates.values())
    payload = {
        "experiment": contract["experiment"], "stage": "development_expansion",
        "contract_sha256": CONTRACT_SHA256, "passed": passed,
        "fresh_validation_authorized": passed,
        "reserved_heldout_opened": False,
        "metrics": metrics, "gates": gates, "controls": controls,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rescue + retention + nulls,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--development", action="store_true")
    arguments = parser.parse_args()
    if sum((arguments.prepare_contract, arguments.pilot, arguments.development)) != 1:
        parser.error("choose exactly one action")
    if arguments.prepare_contract:
        prepare_contract()
    elif arguments.pilot:
        run_pilot()
    else:
        run_development()


if __name__ == "__main__":
    main()
