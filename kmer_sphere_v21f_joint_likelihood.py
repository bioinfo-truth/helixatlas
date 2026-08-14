"""Freeze and run V21f joint-likelihood development selection."""

from __future__ import annotations

import argparse
import json
import resource
import time
from dataclasses import asdict
from itertools import product
from pathlib import Path

from helixatlas_path import SolverConfig, generate_candidate_paths, reconstruct_secondary_path
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _cells, _summarize
from kmer_sphere_v21e_pair_geometry import _broken_links


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/23"
PREREG = Path("docs/kmer-sphere-v21f-joint-likelihood-preregistration.md")
V21B_CONTRACT = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21C_CONTRACT = Path("results/kmer_sphere_v21c_repeat_remediation_contract.json")
V21D_CONTRACT = Path("results/kmer_sphere_v21d_quality_likelihood_contract.json")
V21E_CONTRACT = Path("results/kmer_sphere_v21e_pair_geometry_contract.json")
V21E_DEVELOPMENT = Path("results/kmer_sphere_v21e_pair_geometry_development.json")
CONTRACT = Path("results/kmer_sphere_v21f_joint_likelihood_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f_joint_likelihood_development.json")
AUDIT = Path("results/kmer_sphere_v21f_truth_candidate_audit.json")
CONTRACT_SHA256 = "c9b71ecb3d991d5677b15703271b6d410efd7042f49096c4a75bd2f5783adf0d"


def _base_config() -> SolverConfig:
    return SolverConfig(
        beam_width=64,
        minimum_fragments=2,
        maximum_path_edges=220,
        maximum_node_visits=6,
        maximum_edge_visits=5,
        maximum_repeat_edges=40,
        repeat_copy_penalty_weight=3.0,
        use_base_qualities=True,
        quality_score_weight=0.05,
        minimum_quality_log_odds=2.0,
        use_pair_geometry=True,
        expected_insert_mean=220,
        insert_sd=30,
        read_length=150,
        minimum_pair_kmers=3,
        maximum_pair_z=2.0,
        pair_geometry_weight=0.1,
        minimum_compatible_pairs=0,
        minimum_joint_log_odds=2.0,
    )


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21e = json.loads(V21E_DEVELOPMENT.read_text())
    expected_hashes = {
        V21B_CONTRACT: "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477",
        V21C_CONTRACT: "923e1c2d8d593a916043994f44bf8755a3cfa564b9e0389c2daaa8b98b97c949",
        V21D_CONTRACT: "52daa4de185e31466b1eb4182f56d34d9484cd749adc90c10a1d27fe6ee34629",
        V21E_CONTRACT: "1b5eb8f434713690043725f739058a0d746a122f7ff3fd5e03a2f8ef1cda13ab",
    }
    for path, expected in expected_hashes.items():
        if sha256(path) != expected:
            raise RuntimeError(f"source contract drift: {path}")
    soft = next(row for row in v21e["comparisons"] if row["config_id"] == "pair_w0.1_m0_z2.0")
    if soft["correct"]["complete_exact_rate"] != 42 / 54 or not v21e["passed"]:
        raise RuntimeError("V21e soft candidate drift")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f_joint_likelihood",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "screening_slice": json.loads(V21C_CONTRACT.read_text())["screening_slice"],
        "soft_v21e_control": asdict(_base_config()),
        "joint_grid": {
            "repeat_copy_penalty_weight": [3.0, 6.0, 12.0, 24.0],
            "quality_score_weight": [0.03, 0.05],
            "pair_geometry_weight": [0.05, 0.1],
            "minimum_joint_log_odds": 2.0,
        },
        "selection_order": [
            "require no-target false alternate <= 0.02",
            "require pooled non-repeat exact recovery == 1.0",
            "maximize complete-observability exact recovery",
            "maximize repeat exact recovery",
            "prefer lower repeat, quality, and pair weights",
        ],
        "gates": {
            "minimum_complete_exact_rate": 0.80,
            "minimum_nonrepeat_exact_rate": 1.0,
            "minimum_repeat_exact_rate": 0.25,
            "maximum_no_target_false_alternate_rate": 0.02,
            "strict_positive_pairing_gain": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21C_CONTRACT): sha256(V21C_CONTRACT),
            str(V21D_CONTRACT): sha256(V21D_CONTRACT),
            str(V21E_CONTRACT): sha256(V21E_CONTRACT),
            str(V21E_DEVELOPMENT): sha256(V21E_DEVELOPMENT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _configs(contract: dict) -> list[tuple[str, SolverConfig]]:
    base = contract["soft_v21e_control"]
    grid = contract["joint_grid"]
    output = []
    for repeat_weight, quality_weight, pair_weight in product(
        grid["repeat_copy_penalty_weight"], grid["quality_score_weight"], grid["pair_geometry_weight"]
    ):
        values = dict(base)
        values.update(
            {
                "repeat_copy_penalty_weight": repeat_weight,
                "quality_score_weight": quality_weight,
                "pair_geometry_weight": pair_weight,
                "minimum_joint_log_odds": grid["minimum_joint_log_odds"],
            }
        )
        name = f"joint_r{repeat_weight:.0f}_q{quality_weight:.2f}_p{pair_weight:.2f}"
        output.append((name, SolverConfig(**values)))
    return output


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _run_cell(cell: dict, config_id: str, config: SolverConfig, arm: str) -> dict:
    pairs = cell["pairs"] if arm == "correct" else _broken_links(cell["pairs"])
    started = time.perf_counter()
    result = reconstruct_secondary_path(pairs, cell["entrance"], cell["exit"], config)
    sequence = result.get("sequence")
    return {
        "accession": cell["accession"],
        "locus_id": cell["locus_id"],
        "context": cell["context"],
        "sample_type": cell["sample_type"],
        "technical_seed": cell["technical_seed"],
        "config_id": f"{config_id}:{arm}",
        "arm": arm,
        "all_truth_edges_observed": cell["observability"]["all_truth_edges_observed"],
        "truth_edge_observable_fraction": cell["observability"]["truth_edge_observable_fraction"],
        "reported": sequence is not None,
        "exact": sequence == cell["truth_path"] and cell["sample_type"] == "two_strain",
        "result": result,
        "elapsed_seconds": time.perf_counter() - started,
    }


def run_development() -> dict:
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f contract changed")
    contract = json.loads(CONTRACT.read_text())
    cells = list(_cells(json.loads(V21C_CONTRACT.read_text()), json.loads(V21B_CONTRACT.read_text())))
    rows = []
    for config_id, config in _configs(contract):
        rows.extend(_run_cell(cell, config_id, config, "correct") for cell in cells)
    summaries = [_summarize(rows, f"{config_id}:correct") for config_id, _ in _configs(contract)]
    eligible = [
        row
        for row in summaries
        if row["no_target_false_alternate_rate"] <= contract["gates"]["maximum_no_target_false_alternate_rate"]
        and row["nonrepeat_exact_rate"] >= contract["gates"]["minimum_nonrepeat_exact_rate"]
    ]
    pool = eligible or summaries
    selected_summary = max(
        pool,
        key=lambda row: (
            row["complete_exact_rate"],
            row["repeat_exact_rate"],
            -float(row["config_id"].split("_r")[1].split("_")[0]),
            -float(row["config_id"].split("_q")[1].split("_")[0]),
            -float(row["config_id"].split("_p")[1].split(":")[0]),
        ),
    )
    selected_id = selected_summary["config_id"].split(":")[0]
    selected_config = dict(_configs(contract))[selected_id]
    broken_rows = [_run_cell(cell, selected_id, selected_config, "broken") for cell in cells]
    rows.extend(broken_rows)
    broken_summary = _summarize(rows, f"{selected_id}:broken")
    pairing_gain = selected_summary["complete_exact_rate"] - broken_summary["complete_exact_rate"]
    peak = _peak_rss_gib()
    gates = {
        "complete_exact": selected_summary["complete_exact_rate"] >= contract["gates"]["minimum_complete_exact_rate"],
        "nonrepeat_exact": selected_summary["nonrepeat_exact_rate"] >= contract["gates"]["minimum_nonrepeat_exact_rate"],
        "repeat_exact": selected_summary["repeat_exact_rate"] >= contract["gates"]["minimum_repeat_exact_rate"],
        "no_target_false_alternate": selected_summary["no_target_false_alternate_rate"]
        <= contract["gates"]["maximum_no_target_false_alternate_rate"],
        "strict_positive_pairing_gain": pairing_gain > 0,
        "peak_rss": peak <= contract["gates"]["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"],
        "contract_sha256": sha256(CONTRACT),
        "development_only": True,
        "reserved_heldout_opened": False,
        "candidate_generation_separate_from_scoring": True,
        "rows": rows,
        "summaries": summaries,
        "selected": {
            "config_id": selected_id,
            "config": asdict(selected_config),
            "correct": selected_summary,
            "broken": broken_summary,
            "pairing_exact_gain": pairing_gain,
        },
        "peak_rss_gib": peak,
        "gates": gates,
        "passed": all(gates.values()),
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run_candidate_audit() -> dict:
    result = json.loads(DEVELOPMENT.read_text())
    if result["contract_sha256"] != CONTRACT_SHA256:
        raise RuntimeError("V21f development result drift")
    config = SolverConfig(**result["selected"]["config"])
    cells = list(_cells(json.loads(V21C_CONTRACT.read_text()), json.loads(V21B_CONTRACT.read_text())))
    rows = []
    for cell in cells:
        if cell["context"] != "tandem_repeat" or cell["sample_type"] != "two_strain":
            continue
        candidates = generate_candidate_paths(cell["pairs"], cell["entrance"], cell["exit"], config).candidates
        sequences = [row["sequence"] for row in candidates]
        present = cell["truth_path"] in sequences
        rows.append(
            {
                "accession": cell["accession"],
                "technical_seed": cell["technical_seed"],
                "candidate_count": len(sequences),
                "truth_candidate_present": present,
                "truth_candidate_rank_by_depth": sequences.index(cell["truth_path"]) if present else None,
            }
        )
    payload = {
        "experiment": "kmer_sphere_v21f_posthoc_truth_candidate_audit",
        "scope": "development tandem-repeat cells only",
        "diagnostic_only": True,
        "rows": rows,
        "truth_candidate_present": sum(row["truth_candidate_present"] for row in rows),
        "cells": len(rows),
        "conclusion": "ranking_failure" if all(row["truth_candidate_present"] for row in rows) else "candidate_generation_failure",
    }
    AUDIT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--development", action="store_true")
    parser.add_argument("--candidate-audit", action="store_true")
    arguments = parser.parse_args()
    if sum((arguments.prepare_contract, arguments.development, arguments.candidate_audit)) != 1:
        parser.error("choose exactly one action")
    if arguments.prepare_contract:
        prepare_contract()
    elif arguments.candidate_audit:
        run_candidate_audit()
    else:
        run_development()


if __name__ == "__main__":
    main()
