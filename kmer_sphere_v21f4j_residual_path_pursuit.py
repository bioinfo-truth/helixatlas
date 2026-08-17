"""Freeze and run the V21f4j candidate-free residual path pilot."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from pathlib import Path

from helixatlas_path import ResidualPathConfig, pursue_residual_path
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
PREREG = Path("docs/kmer-sphere-v21f4j-residual-path-pursuit-preregistration.md")
SOURCE = Path("helixatlas_path/residual_path.py")
CONTRACT = Path("results/kmer_sphere_v21f4j_residual_path_pursuit_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4j_residual_path_pursuit.json")
CONTRACT_SHA256 = "de447d76d1dccef8dec96d561003eefc22a1df28c8e070323ab2e04501b6499e"
SEED = 2026081704


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _config() -> ResidualPathConfig:
    return ResidualPathConfig(
        kmer=21,
        path_edges=340,
        beam_width=128,
        minimum_replicated_edge_fragments=2,
        minimum_residual_fragments=2,
        minimum_net_gain=0.0,
        fallback_base_error_rate=0.01,
        maximum_node_visits=6,
        maximum_edge_visits=5,
        maximum_repeat_edges=40,
        singleton_edge_penalty=0.25,
    )


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4j_residual_path_pursuit",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "scope": "three fixed positive mechanism cases and three matched no-target controls",
        "experimental_unit": "source genome; this three-block pilot is mechanistic, not a performance estimate",
        "positive_cell_ids": list(POSITIVE_CELL_IDS),
        "matched_no_target_cell_ids": list(NO_TARGET_CELL_IDS),
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "fixed_model": {
            **_config().__dict__,
            "hypotheses": "H0 major path plus error; H1 H0 plus one residual connected path",
            "null_event_probability": "mean caller-visible base-error probability divided by three",
            "description_length": "one log(1 + 3 * path_edges) penalty per residual block",
            "reference_candidates": None,
            "parameter_grid": None,
        },
        "gates": {
            "positive_distinct_paths": 3,
            "minimum_positive_h1_calls": 2,
            "maximum_no_target_h1_calls": 0,
            "minimum_positive_over_matched_null": 3,
            "minimum_exact_truth_paths": 2,
            "minimum_correct_over_broken": 2,
            "maximum_expanded_states": 250000,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True,
            "deterministic": True,
        },
        "stopping_rule": "pass authorizes only a separately frozen broader development-panel validation",
        "caller_input_excludes": [
            "truth_sequence", "reference_candidate_sequences", "source_label", "fragment_start",
            "realized_insert", "observability", "sample_type",
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(SOURCE): sha256(SOURCE),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _sequence_sha256(sequence: str | None) -> str | None:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest() if sequence else None


def _run(cell: dict, arm: str, config: ResidualPathConfig) -> dict:
    pairs = cell["pairs"] if arm == "correct" else _broken_links(cell["pairs"])
    result = pursue_residual_path(pairs, cell["entrance"], cell["exit"], config)
    repeated = pursue_residual_path(pairs, cell["entrance"], cell["exit"], config)
    deterministic = json.dumps(result, sort_keys=True) == json.dumps(repeated, sort_keys=True)
    truth = cell["truth_path"] if cell["sample_type"] == "two_strain" else None
    return {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "context": cell["context"],
        "geometry": cell["geometry"],
        "sample_type": cell["sample_type"],
        "arm": arm,
        "status": result["status"],
        "reason": result["reason"],
        "major_path_sha256": _sequence_sha256(result.get("major_path")),
        "added_path_sha256": _sequence_sha256(result.get("added_path")),
        "truth_path_sha256": _sequence_sha256(truth),
        "truth_exact": bool(truth and result.get("added_path") == truth),
        "distinct_path": result.get("added_path") is not None,
        "deterministic": deterministic,
        **{
            key: result.get(key, 0)
            for key in (
                "added_specific_edges", "replicated_specific_edges", "residual_blocks",
                "residual_fragments", "major_fragments", "ambiguous_fragments",
                "base_error_rate", "null_event_probability", "log_likelihood_gain",
                "description_length_penalty", "net_gain", "observed_edges",
                "expanded_states", "reference_candidate_count",
            )
        },
    }


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4j contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21f3 = json.loads(V21F3_CONTRACT.read_text())
    wanted = set(POSITIVE_CELL_IDS + NO_TARGET_CELL_IDS)
    cells = {
        row["cell_id"]: row for row in _long_cells(v21f3, v21b)
        if row["technical_seed"] == TECHNICAL_SEED and row["cell_id"] in wanted
    }
    config = _config()
    rows = []
    for positive_id, null_id in zip(POSITIVE_CELL_IDS, NO_TARGET_CELL_IDS, strict=True):
        for cell_id in (positive_id, null_id):
            for arm in ("correct", "broken"):
                rows.append(_run(cells[cell_id], arm, config))
    indexed = {(row["cell_id"], row["arm"]): row for row in rows}
    comparisons = []
    for positive_id, null_id in zip(POSITIVE_CELL_IDS, NO_TARGET_CELL_IDS, strict=True):
        positive = indexed[positive_id, "correct"]
        broken = indexed[positive_id, "broken"]
        null = indexed[null_id, "correct"]
        comparisons.append(
            {
                "positive_cell_id": positive_id,
                "matched_no_target_cell_id": null_id,
                "positive_net_gain": positive["net_gain"],
                "broken_positive_net_gain": broken["net_gain"],
                "matched_null_net_gain": null["net_gain"],
                "positive_over_matched_null": positive["net_gain"] > null["net_gain"],
                "correct_over_broken": positive["net_gain"] > broken["net_gain"],
                "truth_exact": positive["truth_exact"],
            }
        )
    positive_rows = [indexed[cell_id, "correct"] for cell_id in POSITIVE_CELL_IDS]
    null_rows = [indexed[cell_id, "correct"] for cell_id in NO_TARGET_CELL_IDS]
    summary = {
        "positive_distinct_paths": sum(row["distinct_path"] for row in positive_rows),
        "positive_h1_calls": sum(row["status"] == "h1_added" for row in positive_rows),
        "no_target_h1_calls": sum(row["status"] == "h1_added" for row in null_rows),
        "positive_over_matched_null": sum(row["positive_over_matched_null"] for row in comparisons),
        "exact_truth_paths": sum(row["truth_exact"] for row in positive_rows),
        "correct_over_broken": sum(row["correct_over_broken"] for row in comparisons),
        "maximum_expanded_states": max(row["expanded_states"] for row in rows),
    }
    gates = contract["gates"]
    checks = {
        "positive_distinct_paths": summary["positive_distinct_paths"] >= gates["positive_distinct_paths"],
        "positive_h1_calls": summary["positive_h1_calls"] >= gates["minimum_positive_h1_calls"],
        "no_target_h1_calls": summary["no_target_h1_calls"] <= gates["maximum_no_target_h1_calls"],
        "positive_over_matched_null": summary["positive_over_matched_null"] >= gates["minimum_positive_over_matched_null"],
        "exact_truth_paths": summary["exact_truth_paths"] >= gates["minimum_exact_truth_paths"],
        "correct_over_broken": summary["correct_over_broken"] >= gates["minimum_correct_over_broken"],
        "work_bound": summary["maximum_expanded_states"] <= gates["maximum_expanded_states"],
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "deterministic": all(row["deterministic"] for row in rows),
        "memory": _peak_rss_gib() <= gates["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"],
        "contract_sha256": CONTRACT_SHA256,
        "development_only": True,
        "reserved_heldout_opened": False,
        "rows": rows,
        "comparisons": comparisons,
        "summary": summary,
        "gates": checks,
        "passed": all(checks.values()),
        "broader_validation_authorized": all(checks.values()),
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
