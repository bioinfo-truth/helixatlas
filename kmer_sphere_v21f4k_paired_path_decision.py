"""Freeze and run V21f4k pairing-invariant proposal plus joint pair decision."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from pathlib import Path

from helixatlas_path import (
    PairedResidualConfig,
    ResidualPathConfig,
    pair_condition_residual_path,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f3_pair_constraints import _long_cells
from kmer_sphere_v21f4b_fragment_background_likelihood import (
    TECHNICAL_SEED,
    V21B_CONTRACT,
    V21F3_CONTRACT,
)
from kmer_sphere_v21f4g_shared_path_pilot import NO_TARGET_CELL_IDS, POSITIVE_CELL_IDS


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4k-paired-path-decision-preregistration.md")
SOURCE = Path("helixatlas_path/paired_residual.py")
V21F4J_CONTRACT = Path("results/kmer_sphere_v21f4j_residual_path_pursuit_contract.json")
V21F4J_RESULT = Path("results/kmer_sphere_v21f4j_residual_path_pursuit.json")
AMENDMENT = Path("docs/kmer-sphere-v21f4k-paired-path-decision-amendment-v2.md")
ORIGINAL_CONTRACT = Path("results/kmer_sphere_v21f4k_paired_path_decision_contract_v1.json")
ORIGINAL_RESULT = Path("results/kmer_sphere_v21f4k_paired_path_decision_v1.json")
CONTRACT = Path("results/kmer_sphere_v21f4k_paired_path_decision_contract_v2.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4k_paired_path_decision_v2.json")
CONTRACT_SHA256 = "3c6448606846d6e61be8a38deadcb09efe8f256f41d9a04db9d8ad6e3c8ed8da"
SEED = 2026081801


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _residual_config() -> ResidualPathConfig:
    return ResidualPathConfig(
        kmer=21, path_edges=340, beam_width=128,
        minimum_replicated_edge_fragments=2, minimum_residual_fragments=2,
        minimum_net_gain=0.0, fallback_base_error_rate=0.01,
        maximum_node_visits=6, maximum_edge_visits=5,
        maximum_repeat_edges=40, singleton_edge_penalty=0.25,
    )


def _pair_config(cell: dict) -> PairedResidualConfig:
    return PairedResidualConfig(
        expected_insert_mean=cell["insert_mean"], insert_sd=cell["insert_sd"],
        read_length=150, mapping_kmer=21, minimum_mapping_kmers=3,
        maximum_insert_z=3.0, maximum_joint_placements=32,
        placement_ambiguity_penalty=0.25, scoring_flank_bases=120,
        missing_geometry_penalty=1.0, minimum_compatible_specific_fragments=2,
        pair_linkage_weight=1.0,
    )


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4k_paired_path_decision",
        "status": "frozen_before_development_outcomes",
        "amendment": {
            "supersedes": str(ORIGINAL_CONTRACT),
            "reason": "normalize stored R2 orientation before pairing-invariant flank inference",
            "prior_result_retained": str(ORIGINAL_RESULT),
            "parameters_or_gates_changed": False,
        },
        "issue": ISSUE, "seed": SEED, "technical_seed": TECHNICAL_SEED,
        "scope": "same three positive mechanism blocks and matched no-target controls as V21f4j",
        "experimental_unit": "source genome; three-block mechanistic pilot",
        "positive_cell_ids": list(POSITIVE_CELL_IDS),
        "matched_no_target_cell_ids": list(NO_TARGET_CELL_IDS),
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "fixed_residual_model": _residual_config().__dict__,
        "fixed_pair_model": {
            "read_length": 150, "mapping_kmer": 21, "minimum_mapping_kmers": 3,
            "maximum_insert_z": 3.0, "maximum_joint_placements": 32,
            "placement_ambiguity_penalty": 0.25, "scoring_flank_bases": 120,
            "missing_geometry_penalty": 1.0,
            "minimum_compatible_specific_fragments": 2, "pair_linkage_weight": 1.0,
            "insert_mean_and_sd": "frozen per library geometry", "parameter_grid": None,
        },
        "controls": {
            "proposal": "sorted unlinked mate multiset; invariant to R1/R2 permutation",
            "broken_links": "rotate complete R2 sequence and quality by half the cell pair count",
            "matched_no_target": True,
        },
        "gates": {
            "pairing_invariant_proposals": 3,
            "positive_distinct_proposals": 3,
            "minimum_exact_truth_proposals": 2,
            "minimum_correct_h1_calls": 2,
            "minimum_correct_linkage_over_broken": 3,
            "minimum_correct_compatible_over_broken": 2,
            "maximum_no_target_h1_calls": 0,
            "maximum_expanded_states": 250000,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True, "deterministic": True,
        },
        "stopping_rule": "full pass authorizes only a separately frozen H0-identifiable-null expansion",
        "caller_input_excludes": [
            "truth_sequence", "reference_candidate_sequences", "source_label",
            "fragment_start", "realized_insert", "observability", "sample_type",
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG), str(AMENDMENT): sha256(AMENDMENT),
            str(SOURCE): sha256(SOURCE),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT), str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
            str(V21F4J_CONTRACT): sha256(V21F4J_CONTRACT), str(V21F4J_RESULT): sha256(V21F4J_RESULT),
            str(ORIGINAL_CONTRACT): sha256(ORIGINAL_CONTRACT),
            str(ORIGINAL_RESULT): sha256(ORIGINAL_RESULT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _digest(sequence: str | None) -> str | None:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest() if sequence else None


def _run(cell: dict, arm: str) -> dict:
    pairs = cell["pairs"] if arm == "correct" else _broken_links(cell["pairs"])
    result = pair_condition_residual_path(
        pairs, cell["entrance"], cell["exit"], _residual_config(), _pair_config(cell)
    )
    repeated = pair_condition_residual_path(
        pairs, cell["entrance"], cell["exit"], _residual_config(), _pair_config(cell)
    )
    truth = cell["truth_path"] if cell["sample_type"] == "two_strain" else None
    return {
        "cell_id": cell["cell_id"], "accession": cell["accession"],
        "context": cell["context"], "geometry": cell["geometry"],
        "sample_type": cell["sample_type"], "arm": arm,
        "status": result["status"], "reason": result["reason"],
        "proposal_status": result["proposal_status"],
        "major_path_sha256": _digest(result.get("major_path")),
        "added_path_sha256": _digest(result.get("added_path")),
        "truth_path_sha256": _digest(truth),
        "truth_exact": bool(truth and result.get("added_path") == truth),
        "distinct_proposal": result.get("added_path") is not None,
        "deterministic": json.dumps(result, sort_keys=True) == json.dumps(repeated, sort_keys=True),
        **{
            key: result.get(key, 0) for key in (
                "net_gain", "paired_net_gain", "pair_informative_fragments",
                "pair_compatible_specific_fragments", "pair_linkage_log_gain",
                "mean_pair_linkage_gain", "pair_geometry_reasons",
                "scoring_left_flank_bases", "scoring_right_flank_bases",
                "expanded_states", "observed_edges", "reference_candidate_count",
            )
        },
    }


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4k contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b, v21f3 = json.loads(V21B_CONTRACT.read_text()), json.loads(V21F3_CONTRACT.read_text())
    wanted = set(POSITIVE_CELL_IDS + NO_TARGET_CELL_IDS)
    cells = {
        row["cell_id"]: row for row in _long_cells(v21f3, v21b)
        if row["technical_seed"] == TECHNICAL_SEED and row["cell_id"] in wanted
    }
    rows = []
    for positive_id, null_id in zip(POSITIVE_CELL_IDS, NO_TARGET_CELL_IDS, strict=True):
        for cell_id in (positive_id, null_id):
            for arm in ("correct", "broken"):
                rows.append(_run(cells[cell_id], arm))
    indexed = {(row["cell_id"], row["arm"]): row for row in rows}
    comparisons = []
    for positive_id, null_id in zip(POSITIVE_CELL_IDS, NO_TARGET_CELL_IDS, strict=True):
        correct, broken = indexed[positive_id, "correct"], indexed[positive_id, "broken"]
        null = indexed[null_id, "correct"]
        invariant = (
            correct["major_path_sha256"] == broken["major_path_sha256"]
            and correct["added_path_sha256"] == broken["added_path_sha256"]
            and abs(correct["net_gain"] - broken["net_gain"]) < 1e-12
        )
        comparisons.append({
            "positive_cell_id": positive_id, "matched_no_target_cell_id": null_id,
            "pairing_invariant_proposal": invariant,
            "correct_pair_linkage_gain": correct["pair_linkage_log_gain"],
            "broken_pair_linkage_gain": broken["pair_linkage_log_gain"],
            "correct_linkage_over_broken": correct["pair_linkage_log_gain"] > broken["pair_linkage_log_gain"],
            "correct_compatible_fragments": correct["pair_compatible_specific_fragments"],
            "broken_compatible_fragments": broken["pair_compatible_specific_fragments"],
            "correct_compatible_over_broken": correct["pair_compatible_specific_fragments"] > broken["pair_compatible_specific_fragments"],
            "correct_paired_net_gain": correct["paired_net_gain"],
            "broken_paired_net_gain": broken["paired_net_gain"],
            "truth_exact": correct["truth_exact"], "matched_null_status": null["status"],
        })
    positive = [indexed[cell_id, "correct"] for cell_id in POSITIVE_CELL_IDS]
    nulls = [indexed[cell_id, "correct"] for cell_id in NO_TARGET_CELL_IDS]
    summary = {
        "pairing_invariant_proposals": sum(row["pairing_invariant_proposal"] for row in comparisons),
        "positive_distinct_proposals": sum(row["distinct_proposal"] for row in positive),
        "exact_truth_proposals": sum(row["truth_exact"] for row in positive),
        "correct_h1_calls": sum(row["status"] == "h1_added" for row in positive),
        "correct_linkage_over_broken": sum(row["correct_linkage_over_broken"] for row in comparisons),
        "correct_compatible_over_broken": sum(row["correct_compatible_over_broken"] for row in comparisons),
        "no_target_h1_calls": sum(row["status"] == "h1_added" for row in nulls),
        "maximum_expanded_states": max(row["expanded_states"] for row in rows),
    }
    g = contract["gates"]
    checks = {
        "pairing_invariant_proposals": summary["pairing_invariant_proposals"] >= g["pairing_invariant_proposals"],
        "positive_distinct_proposals": summary["positive_distinct_proposals"] >= g["positive_distinct_proposals"],
        "exact_truth_proposals": summary["exact_truth_proposals"] >= g["minimum_exact_truth_proposals"],
        "correct_h1_calls": summary["correct_h1_calls"] >= g["minimum_correct_h1_calls"],
        "correct_linkage_over_broken": summary["correct_linkage_over_broken"] >= g["minimum_correct_linkage_over_broken"],
        "correct_compatible_over_broken": summary["correct_compatible_over_broken"] >= g["minimum_correct_compatible_over_broken"],
        "no_target_h1_calls": summary["no_target_h1_calls"] <= g["maximum_no_target_h1_calls"],
        "work_bound": summary["maximum_expanded_states"] <= g["maximum_expanded_states"],
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "deterministic": all(row["deterministic"] for row in rows),
        "memory": _peak_rss_gib() <= g["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"], "contract_sha256": CONTRACT_SHA256,
        "development_only": True, "reserved_heldout_opened": False,
        "rows": rows, "comparisons": comparisons, "summary": summary,
        "gates": checks, "passed": all(checks.values()),
        "h0_identifiable_null_expansion_authorized": all(checks.values()),
        "peak_rss_gib": _peak_rss_gib(),
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    if args.prepare_contract == args.development:
        parser.error("choose exactly one action")
    prepare_contract() if args.prepare_contract else run_development()


if __name__ == "__main__":
    main()
