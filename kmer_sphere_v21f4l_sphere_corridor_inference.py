"""Freeze and run V21f4l direct paired compression of a sphere path frontier."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from pathlib import Path

from helixatlas_path import ResidualPathConfig, SphereCorridorConfig, rank_sphere_path_frontier
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f3_pair_constraints import _long_cells
from kmer_sphere_v21f4b_fragment_background_likelihood import (
    TECHNICAL_SEED, V21B_CONTRACT, V21F3_CONTRACT,
)
from kmer_sphere_v21f4g_shared_path_pilot import NO_TARGET_CELL_IDS, POSITIVE_CELL_IDS


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4l-sphere-corridor-inference-preregistration.md")
SOURCE = Path("helixatlas_path/corridor.py")
V21F4K_CONTRACT = Path("results/kmer_sphere_v21f4k_paired_path_decision_contract_v2.json")
V21F4K_RESULT = Path("results/kmer_sphere_v21f4k_paired_path_decision_v2.json")
AMENDMENT = Path("docs/kmer-sphere-v21f4l-sphere-corridor-inference-amendment-v2.md")
ORIGINAL_CONTRACT = Path("results/kmer_sphere_v21f4l_sphere_corridor_inference_contract_v1.json")
ORIGINAL_RESULT = Path("results/kmer_sphere_v21f4l_sphere_corridor_inference_v1.json")
CONTRACT = Path("results/kmer_sphere_v21f4l_sphere_corridor_inference_contract_v2.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4l_sphere_corridor_inference_v2.json")
CONTRACT_SHA256 = "1ff1c4cdfb047e011a5cc095cbdb59964b7358f5e612a820d0763e9c78926358"
SEED = 2026081803
PREFIXES = (1, 2, 4, 8)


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


def _corridor_config(cell: dict) -> SphereCorridorConfig:
    return SphereCorridorConfig(
        expected_insert_mean=cell["insert_mean"], insert_sd=cell["insert_sd"],
        read_length=150, mapping_kmer=21, minimum_mapping_kmers=3,
        maximum_joint_placements=32, scoring_flank_bases=120, maximum_paths=64,
        missing_log_likelihood=-6.0,
        alternate_fractions=(0.05, 0.10, 0.20, 0.30, 0.40), pair_score_weight=1.0,
    )


def _pair_order(pairs: list) -> list:
    def key(pair):
        visible = f"{SEED}:{pair.r1}:{pair.r2}".encode("ascii")
        return hashlib.sha256(visible).digest()
    return sorted(pairs, key=key)


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4l_sphere_corridor_inference",
        "status": "frozen_before_development_outcomes",
        "amendment": {
            "supersedes": str(ORIGINAL_CONTRACT),
            "prior_result_retained": str(ORIGINAL_RESULT),
            "reason": "zero-mass entropy continuity and enforce frozen presence-before-identity boundary",
            "parameters_or_gates_changed": False,
        },
        "issue": ISSUE, "seed": SEED, "technical_seed": TECHNICAL_SEED,
        "scope": "three fixed positive mechanism cells and matched no-target controls",
        "experimental_unit": "source genome; three-block mechanism pilot",
        "positive_cell_ids": list(POSITIVE_CELL_IDS),
        "matched_no_target_cell_ids": list(NO_TARGET_CELL_IDS),
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "fixed_residual_model": _residual_config().__dict__,
        "fixed_corridor_model": {
            "read_length": 150, "mapping_kmer": 21, "minimum_mapping_kmers": 3,
            "maximum_joint_placements": 32, "scoring_flank_bases": 120,
            "maximum_paths": 64, "missing_log_likelihood": -6.0,
            "alternate_fractions": [0.05, 0.10, 0.20, 0.30, 0.40],
            "pair_score_weight": 1.0, "insert_mean_and_sd": "fixed per geometry",
            "parameter_grid": None,
        },
        "pair_prefixes": [*PREFIXES, "all"],
        "pair_order": "SHA256(seed:R1:R2); caller-visible and source-label independent",
        "process_control": {
            "two_bubble_active_paths": 3, "minimum_edge_effective_paths": 2.5,
            "maximum_paired_effective_paths": 1.5, "truth_paired_rank": 1,
            "all_pairs_truth_evidence_exceeds_one_pair": True,
        },
        "gates": {
            "truth_in_frontier": 3, "truth_rank_nonworsening": 3,
            "minimum_truth_posterior_increases": 2,
            "minimum_effective_path_compressions": 2,
            "donor_effective_path_compression": True,
            "minimum_all_over_one_pair_evidence": 2,
            "minimum_truth_top_paths": 2,
            "maximum_no_target_pair_reports": 0,
            "maximum_active_paths": 64, "maximum_expanded_states": 250000,
            "zero_reference_candidates": True, "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "stopping_rule": "pass authorizes only a separately frozen H0-identifiable expansion and incremental corridor beam",
        "caller_input_excludes": [
            "truth_sequence", "reference_candidate_sequences", "source_label",
            "fragment_start", "realized_insert", "observability", "sample_type",
            "permutation_or_broken_link_control",
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG), str(AMENDMENT): sha256(AMENDMENT),
            str(SOURCE): sha256(SOURCE),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT), str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
            str(V21F4K_CONTRACT): sha256(V21F4K_CONTRACT), str(V21F4K_RESULT): sha256(V21F4K_RESULT),
            str(ORIGINAL_CONTRACT): sha256(ORIGINAL_CONTRACT),
            str(ORIGINAL_RESULT): sha256(ORIGINAL_RESULT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _sequence_hash(sequence: str | None) -> str | None:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest() if sequence else None


def _compact(result: dict, truth: str | None, prefix: int | str) -> dict:
    truth_row = next((row for row in result.get("rows", []) if row["sequence"] == truth), None)
    best = result.get("rows", [{}])[0] if result.get("rows") else {}
    return {
        "prefix": prefix, "status": result["status"], "reason": result.get("reason"),
        "presence_status": result.get("presence_status", result["status"]),
        "presence_net_gain": result.get("presence_net_gain", 0.0),
        "path_count": result.get("path_count", 0),
        "truth_in_frontier": truth_row is not None,
        "truth_edge_rank": truth_row.get("edge_rank") if truth_row else None,
        "truth_paired_rank": truth_row.get("paired_rank") if truth_row else None,
        "truth_edge_posterior": truth_row.get("edge_identity_score_posterior") if truth_row else None,
        "truth_paired_posterior": truth_row.get("paired_score_posterior") if truth_row else None,
        "truth_pair_log_bayes_factor": truth_row.get("pair_log_bayes_factor") if truth_row else None,
        "truth_fitted_alternate_fraction": truth_row.get("fitted_alternate_fraction") if truth_row else None,
        "best_edge_path_sha256": _sequence_hash(result.get("best_edge_path")),
        "best_paired_path_sha256": _sequence_hash(result.get("best_paired_path")),
        "truth_path_sha256": _sequence_hash(truth),
        "best_paired_is_truth": bool(truth and result.get("best_paired_path") == truth),
        "edge_effective_paths": result.get("edge_distribution", {}).get("effective_paths", 0.0),
        "paired_effective_paths": result.get("paired_distribution", {}).get("effective_paths", 0.0),
        "effective_path_compression": result.get("effective_path_compression", 0.0),
        "best_pair_log_bayes_factor": best.get("pair_log_bayes_factor", 0.0),
        "positive_pair_supported_report": bool(
            result.get("presence_status") == "h1_added"
            and result.get("rows") and best.get("pair_log_bayes_factor", 0.0) > 0
        ),
        "expanded_states": result.get("expanded_states", 0),
        "reference_candidate_count": result.get("reference_candidate_count", 0),
        "scoring_left_flank_bases": result.get("scoring_left_flank_bases", 0),
        "scoring_right_flank_bases": result.get("scoring_right_flank_bases", 0),
    }


def _run_cell(cell: dict) -> dict:
    ordered = _pair_order(cell["pairs"])
    truth = cell["truth_path"] if cell["sample_type"] == "two_strain" else None
    curves = []
    for prefix in (*PREFIXES, "all"):
        scoring = ordered if prefix == "all" else ordered[:prefix]
        result = rank_sphere_path_frontier(
            cell["pairs"], cell["entrance"], cell["exit"],
            _residual_config(), _corridor_config(cell), scoring_pairs=scoring,
        )
        curves.append(_compact(result, truth, prefix))
    repeated = rank_sphere_path_frontier(
        cell["pairs"], cell["entrance"], cell["exit"],
        _residual_config(), _corridor_config(cell), scoring_pairs=ordered,
    )
    deterministic = curves[-1] == _compact(repeated, truth, "all")
    return {
        "cell_id": cell["cell_id"], "accession": cell["accession"],
        "context": cell["context"], "geometry": cell["geometry"],
        "sample_type": cell["sample_type"], "deterministic": deterministic,
        "curves": curves,
    }


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4l contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b, v21f3 = json.loads(V21B_CONTRACT.read_text()), json.loads(V21F3_CONTRACT.read_text())
    wanted = set(POSITIVE_CELL_IDS + NO_TARGET_CELL_IDS)
    cells = [
        row for row in _long_cells(v21f3, v21b)
        if row["technical_seed"] == TECHNICAL_SEED and row["cell_id"] in wanted
    ]
    rows = [_run_cell(cell) for cell in sorted(cells, key=lambda row: row["cell_id"])]
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    nulls = [row for row in rows if row["sample_type"] == "no_target"]
    final = {row["cell_id"]: row["curves"][-1] for row in rows}
    summary = {
        "truth_in_frontier": sum(final[row["cell_id"]]["truth_in_frontier"] for row in positives),
        "truth_rank_nonworsening": sum(
            final[row["cell_id"]]["truth_in_frontier"]
            and final[row["cell_id"]]["truth_paired_rank"] <= final[row["cell_id"]]["truth_edge_rank"]
            for row in positives
        ),
        "truth_posterior_increases": sum(
            final[row["cell_id"]]["truth_in_frontier"]
            and final[row["cell_id"]]["truth_paired_posterior"] > final[row["cell_id"]]["truth_edge_posterior"]
            for row in positives
        ),
        "effective_path_compressions": sum(final[row["cell_id"]]["effective_path_compression"] > 0 for row in positives),
        "donor_effective_path_compression": next(
            final[row["cell_id"]]["effective_path_compression"] > 0 for row in positives if row["context"] == "donor_segment"
        ),
        "all_over_one_pair_evidence": sum(
            row["curves"][-1]["truth_in_frontier"] and row["curves"][0]["truth_in_frontier"]
            and row["curves"][-1]["truth_pair_log_bayes_factor"] > row["curves"][0]["truth_pair_log_bayes_factor"]
            for row in positives
        ),
        "truth_top_paths": sum(final[row["cell_id"]]["best_paired_is_truth"] for row in positives),
        "no_target_pair_reports": sum(final[row["cell_id"]]["positive_pair_supported_report"] for row in nulls),
        "maximum_active_paths": max(final[row["cell_id"]]["path_count"] for row in rows),
        "maximum_expanded_states": max(final[row["cell_id"]]["expanded_states"] for row in rows),
    }
    g = contract["gates"]
    checks = {
        "truth_in_frontier": summary["truth_in_frontier"] >= g["truth_in_frontier"],
        "truth_rank_nonworsening": summary["truth_rank_nonworsening"] >= g["truth_rank_nonworsening"],
        "truth_posterior_increases": summary["truth_posterior_increases"] >= g["minimum_truth_posterior_increases"],
        "effective_path_compressions": summary["effective_path_compressions"] >= g["minimum_effective_path_compressions"],
        "donor_effective_path_compression": summary["donor_effective_path_compression"] == g["donor_effective_path_compression"],
        "all_over_one_pair_evidence": summary["all_over_one_pair_evidence"] >= g["minimum_all_over_one_pair_evidence"],
        "truth_top_paths": summary["truth_top_paths"] >= g["minimum_truth_top_paths"],
        "no_target_pair_reports": summary["no_target_pair_reports"] <= g["maximum_no_target_pair_reports"],
        "active_path_bound": summary["maximum_active_paths"] <= g["maximum_active_paths"],
        "work_bound": summary["maximum_expanded_states"] <= g["maximum_expanded_states"],
        "zero_reference_candidates": all(
            curve["reference_candidate_count"] == 0 for row in rows for curve in row["curves"]
        ),
        "deterministic": all(row["deterministic"] for row in rows),
        "memory": _peak_rss_gib() <= g["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"], "contract_sha256": CONTRACT_SHA256,
        "development_only": True, "reserved_heldout_opened": False,
        "rows": rows, "summary": summary, "gates": checks,
        "passed": all(checks.values()),
        "h0_identifiable_expansion_authorized": all(checks.values()),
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
