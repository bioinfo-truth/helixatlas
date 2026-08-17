"""Freeze and run V21f4r fragment-aware proposal and presence remediation."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
import time
from pathlib import Path

from helixatlas_path import (
    ArtifactPresenceConfig,
    FragmentFrontierConfig,
    assemble_component_path_set,
    infer_layered_repeat_state,
    propose_fragment_aware_frontier,
    rank_block_aware_classes,
    score_artifact_aware_presence,
    score_residual_path_blocks,
)
from helixatlas_path.likelihood import FragmentLikelihoodConfig, _common_scoring_flanks
from helixatlas_path.paired_residual import _unlinked_mates
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4o_residual_path_blocks import _block_config
from kmer_sphere_v21f4p_block_aware_classes import LIKELIHOOD_RATIO_FLOOR
import kmer_sphere_v21f4q_fresh_validation as v21f4q
from kmer_sphere_v21f4q_fresh_validation_attribution import ATTRIBUTION as V21F4Q_ATTRIBUTION


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/60"
PREREG = Path("docs/kmer-sphere-v21f4r-fragment-aware-frontier-preregistration.md")
CONTRACT = Path("results/kmer_sphere_v21f4r_fragment_aware_frontier_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4r_fragment_aware_frontier_development.json")
CONTRACT_SHA256 = "28df65c47b88e790e807ab93bc0a718910fe0d7fab9ea230a5696f2af9fed1bc"
FRESH_CONTROL_SEEDS = (2026081901, 2026081902)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _frontier_config() -> FragmentFrontierConfig:
    return FragmentFrontierConfig(
        portfolio_beam_width=512,
        maximum_paths=256,
        edge_quota_fraction=0.25,
        coherence_quota_fraction=0.50,
        fragment_coherence_weight=1.0,
    )


def _artifact_config() -> ArtifactPresenceConfig:
    return ArtifactPresenceConfig(
        minimum_multi_event_fragments=2,
        minimum_single_event_fragments=3,
        minimum_cycle_delta=5,
    )


def _control_cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["sample_type"], "none", "none", 0,
        row["insert_mean"], row["quality_profile"], row["technical_seed"], "v21f4r",
    )
    return ":".join(map(str, values))


def _new_control_rows(q_contract: dict) -> list[dict]:
    rows = []
    for panel in q_contract["panel"]:
        for locus in panel["loci"]:
            for sample_type, insert, quality in (
                ("no_target", 220, "constant"),
                ("systematic_error", 220, "constant"),
                ("chimera", 420, "cycle"),
            ):
                for seed in FRESH_CONTROL_SEEDS:
                    row = {
                        "accession": panel["accession"],
                        "locus_id": locus["locus_id"],
                        "sample_type": sample_type,
                        "insert_mean": insert,
                        "quality_profile": quality,
                        "technical_seed": seed,
                    }
                    row["cell_id"] = _control_cell_id(row)
                    rows.append(row)
    rows.sort(key=lambda row: hashlib.sha256(row["cell_id"].encode()).digest())
    return rows


def prepare_contract() -> dict:
    q_contract = json.loads(v21f4q.CONTRACT.read_text())
    q_result = json.loads(v21f4q.VALIDATION.read_text())
    attribution = json.loads(V21F4Q_ATTRIBUTION.read_text())
    if q_result["passed"]:
        raise RuntimeError("V21f4r is defined for the frozen V21f4q failure")
    rows = {row["cell_id"]: row for row in q_result["rows"]}
    beam_ids = [
        row["cell_id"] for row in attribution["miss_attribution"]["rows"]
        if row["attribution"] == "truth_pruned_by_frozen_beam"
    ]
    label_ids = [
        row["cell_id"] for row in attribution["miss_attribution"]["rows"]
        if row["attribution"] == "truth_selected_as_h0_major_component"
    ]
    retention_ids = sorted(
        row["cell_id"] for row in q_result["rows"]
        if row["sample_type"] == "two_strain"
        and row["all_truth_edges_observed"]
        and row.get("truth_in_top_evidence_set") is True
    )
    multi_fragment_ids = sorted(
        cell_id for cell_id in retention_ids
        if rows[cell_id]["representative_supporting_fragments"] >= 2
    )
    controls = _new_control_rows(q_contract)
    frontier = _frontier_config()
    artifact = _artifact_config()
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4r_fragment_aware_frontier",
        "status": "frozen_before_v21f4r_outcomes",
        "issue": ISSUE,
        "boundary": {
            "v21f4q_is_revealed_development_only": True,
            "new_control_instances_frozen_before_run": True,
            "reserved_heldout_opened": False,
            "v21g_authorized": False,
        },
        "beam_pruned_ids": beam_ids,
        "h0_label_swap_ids": label_ids,
        "retention_ids": retention_ids,
        "previous_multi_fragment_ids": multi_fragment_ids,
        "fresh_control_rows": controls,
        "counts": {
            "beam_pruned": len(beam_ids),
            "h0_label_swap": len(label_ids),
            "retention": len(retention_ids),
            "previous_multi_fragment": len(multi_fragment_ids),
            "fresh_no_target": sum(row["sample_type"] == "no_target" for row in controls),
            "fresh_systematic_error": sum(row["sample_type"] == "systematic_error" for row in controls),
            "fresh_chimera": sum(row["sample_type"] == "chimera" for row in controls),
        },
        "fixed_fragment_frontier": frontier.__dict__,
        "fixed_artifact_presence": artifact.__dict__,
        "fixed_identity": {
            "model": "unchanged V21f4p block-aware denoised classes",
            "likelihood_ratio_floor": LIKELIHOOD_RATIO_FLOOR,
        },
        "gates": {
            "minimum_beam_truth_recovered": 5,
            "minimum_retention_truth_in_frontier": 34,
            "required_h0_truth_in_component_set": len(label_ids),
            "maximum_single_fragment_h1": 0,
            "minimum_previous_multi_fragment_h1": max(1, len(multi_fragment_ids) // 2),
            "maximum_fresh_no_target_h1": 0,
            "maximum_fresh_systematic_h1": 0,
            "maximum_fresh_chimera_h1": 0,
            "maximum_control_false_unique": 0,
            "maximum_portfolio_peak_states": frontier.portfolio_beam_width,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True,
            "deterministic": True,
        },
        "caller_input_excludes": [
            "truth_sequence", "source_label", "sample_type", "fragment_start",
            "realized_insert", "observability", "reference_candidate_sequences",
            "permutation_null",
        ],
        "sealed_reserved_heldout_accessions": q_contract["sealed_reserved_heldout_accessions"],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/fragment_frontier.py": sha256(Path("helixatlas_path/fragment_frontier.py")),
            "helixatlas_path/artifact_presence.py": sha256(Path("helixatlas_path/artifact_presence.py")),
            "helixatlas_path/residual_blocks.py": sha256(Path("helixatlas_path/residual_blocks.py")),
            str(v21f4q.CONTRACT): sha256(v21f4q.CONTRACT),
            str(v21f4q.VALIDATION): sha256(v21f4q.VALIDATION),
            str(V21F4Q_ATTRIBUTION): sha256(V21F4Q_ATTRIBUTION),
        },
        "stopping_rule": (
            "failure freezes this development mechanism and new control draw; "
            "pass authorizes only a separately frozen fresh-control validation"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _materialize(row: dict, loci: dict[str, tuple[str, int]]):
    local, motif_bases = loci[row["locus_id"]]
    # The V21f4q materializer hashes the full opaque cell id. Fresh V21f4r
    # control identifiers therefore produce new deterministic read multisets.
    pairs, alternate = v21f4q._materialize_cell(row, local, motif_bases)
    return local, pairs, alternate


def _run_cell(row: dict, loci: dict[str, tuple[str, int]]) -> dict:
    started = time.perf_counter()
    local, pairs, alternate = _materialize(row, loci)
    truth = alternate[v21f4q.PATH_START : v21f4q.PATH_END] if alternate else None
    proposal = propose_fragment_aware_frontier(
        pairs,
        local[v21f4q.PATH_START : v21f4q.PATH_START + 20],
        local[v21f4q.PATH_END - 20 : v21f4q.PATH_END],
        v21f4q._residual_config(),
        _frontier_config(),
    )
    major = proposal.get("major_path")
    frontier_rows = proposal.get("rows", [])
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
        artifact = score_artifact_aware_presence(block, _artifact_config())
    else:
        block = {"status": "non_identifiable", "rows": [], "reference_candidate_count": 0}
        artifact = score_artifact_aware_presence(block, _artifact_config())

    ranked = None
    if artifact["status"] == "h1_added":
        eligible_rows = [item for item in artifact["rows"] if item["artifact_eligible"]]
        layered = infer_layered_repeat_state(
            pairs, frontier_rows, major, v21f4q._repeat_config()
        )
        ranked = rank_block_aware_classes(
            eligible_rows,
            layered["denoised"],
            likelihood_ratio_floor=LIKELIHOOD_RATIO_FLOOR,
        )
    components = assemble_component_path_set(major, ranked)
    truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest() if truth else None
    single_fragment_old_eligible = any(
        item.get("eligible") and item.get("supporting_fragments", 0) < 2
        for item in artifact["rows"]
    )
    output = {
        **row,
        "proposal_status": proposal["status"],
        "frontier_paths": len(frontier_rows),
        "portfolio_peak_states": proposal["portfolio_peak_states"],
        "expanded_states": proposal["expanded_states"],
        "truth_in_frontier": truth in [item["sequence"] for item in frontier_rows] if truth else None,
        "major_is_truth": major == truth if truth else None,
        "artifact_presence_status": artifact["status"],
        "artifact_presence_reason": artifact["reason"],
        "artifact_eligible_paths": artifact["eligible_paths"],
        "single_fragment_old_eligible": single_fragment_old_eligible,
        "single_fragment_promoted_to_h1": bool(
            artifact["status"] == "h1_added"
            and artifact["rows"]
            and artifact["rows"][0].get("supporting_fragments", 0) < 2
        ),
        "class_status": ranked["status"] if ranked else None,
        "component_status": components["status"],
        "component_count": components["component_count"],
        "truth_in_component_set": (
            truth_hash in components["component_sequence_sha256"] if truth_hash else None
        ),
        "reference_candidate_count": (
            proposal["reference_candidate_count"]
            + block["reference_candidate_count"]
            + artifact["reference_candidate_count"]
            + components["reference_candidate_count"]
        ),
        "runtime_seconds": time.perf_counter() - started,
    }
    return output


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4r contract changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source changed: {path}")
    q_contract = json.loads(v21f4q.CONTRACT.read_text())
    q_cells = {row["cell_id"]: row for row in q_contract["cells"]}
    ids = list(dict.fromkeys(
        contract["beam_pruned_ids"]
        + contract["h0_label_swap_ids"]
        + contract["retention_ids"]
    ))
    rows_to_run = [q_cells[cell_id] for cell_id in ids] + contract["fresh_control_rows"]
    loci = v21f4q._load_loci(q_contract)
    rows = [_run_cell(row, loci) for row in rows_to_run]
    by_id = {row["cell_id"]: row for row in rows}
    beam = [by_id[cell_id] for cell_id in contract["beam_pruned_ids"]]
    label_swap = [by_id[cell_id] for cell_id in contract["h0_label_swap_ids"]]
    retention = [by_id[cell_id] for cell_id in contract["retention_ids"]]
    previous_multi = [by_id[cell_id] for cell_id in contract["previous_multi_fragment_ids"]]
    controls = {
        kind: [row for row in rows if row["sample_type"] == kind]
        for kind in ("no_target", "systematic_error", "chimera")
    }
    metrics = {
        "cells": len(rows),
        "beam_truth_recovered": sum(row["truth_in_frontier"] is True for row in beam),
        "retention_truth_in_frontier": sum(row["truth_in_frontier"] is True for row in retention),
        "h0_truth_in_component_set": sum(row["truth_in_component_set"] is True for row in label_swap),
        "single_fragment_old_eligible": sum(row["single_fragment_old_eligible"] for row in rows),
        "single_fragment_h1": sum(row["single_fragment_promoted_to_h1"] for row in rows),
        "previous_multi_fragment_h1": sum(
            row["artifact_presence_status"] == "h1_added" for row in previous_multi
        ),
        "fresh_no_target_h1": sum(row["artifact_presence_status"] == "h1_added" for row in controls["no_target"]),
        "fresh_systematic_h1": sum(row["artifact_presence_status"] == "h1_added" for row in controls["systematic_error"]),
        "fresh_chimera_h1": sum(row["artifact_presence_status"] == "h1_added" for row in controls["chimera"]),
        "control_false_unique": sum(
            row["artifact_presence_status"] == "h1_added" and row["class_status"] == "resolved"
            for values in controls.values() for row in values
        ),
        "maximum_portfolio_peak_states": max(row["portfolio_peak_states"] for row in rows),
        "expanded_states_total": sum(row["expanded_states"] for row in rows),
        "runtime_seconds_total": sum(row["runtime_seconds"] for row in rows),
    }
    gates = contract["gates"]
    checks = {
        "beam_truth_recovered": metrics["beam_truth_recovered"] >= gates["minimum_beam_truth_recovered"],
        "retention_truth_in_frontier": metrics["retention_truth_in_frontier"] >= gates["minimum_retention_truth_in_frontier"],
        "h0_truth_in_component_set": metrics["h0_truth_in_component_set"] == gates["required_h0_truth_in_component_set"],
        "single_fragment_h1": metrics["single_fragment_h1"] <= gates["maximum_single_fragment_h1"],
        "previous_multi_fragment_h1": metrics["previous_multi_fragment_h1"] >= gates["minimum_previous_multi_fragment_h1"],
        "fresh_no_target_h1": metrics["fresh_no_target_h1"] <= gates["maximum_fresh_no_target_h1"],
        "fresh_systematic_h1": metrics["fresh_systematic_h1"] <= gates["maximum_fresh_systematic_h1"],
        "fresh_chimera_h1": metrics["fresh_chimera_h1"] <= gates["maximum_fresh_chimera_h1"],
        "control_false_unique": metrics["control_false_unique"] <= gates["maximum_control_false_unique"],
        "portfolio_bound": metrics["maximum_portfolio_peak_states"] <= gates["maximum_portfolio_peak_states"],
    }
    repeated = _run_cell(rows_to_run[0], loci)
    deterministic = all(
        repeated[key] == rows[0][key] for key in repeated if key != "runtime_seconds"
    )
    cross_cutting = {
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "deterministic": deterministic,
        "memory": _peak_rss_gib() <= gates["maximum_peak_rss_gib"],
        "reserved_heldout_sealed": not any(
            row["accession"] in set(contract["sealed_reserved_heldout_accessions"])
            for row in rows
        ),
    }
    passed = all(checks.values()) and all(cross_cutting.values())
    payload = {
        "experiment": contract["experiment"],
        "stage": "revealed_development_plus_fresh_artifact_controls",
        "contract_sha256": CONTRACT_SHA256,
        "passed": passed,
        "fresh_control_validation_authorized": passed,
        "v21g_authorized": False,
        "reserved_heldout_opened": False,
        "metrics": metrics,
        "gates": checks,
        "cross_cutting": cross_cutting,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rows,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--development", action="store_true")
    arguments = parser.parse_args()
    if arguments.prepare_contract == arguments.development:
        parser.error("choose exactly one action")
    if arguments.prepare_contract:
        prepare_contract()
    else:
        run_development()


if __name__ == "__main__":
    main()
