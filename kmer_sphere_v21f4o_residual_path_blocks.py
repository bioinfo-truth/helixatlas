"""Freeze and run V21f4o fragment-level residual path-block remediation."""

from __future__ import annotations

import argparse
import json
import resource
from pathlib import Path

from helixatlas_path import (
    PairObservation,
    ResidualBlockConfig,
    rank_sphere_path_frontier,
    score_residual_path_blocks,
)
from helixatlas_path.likelihood import FragmentLikelihoodConfig, _common_scoring_flanks
from helixatlas_path.paired_residual import _unlinked_mates
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4n_repeat_generalization import (
    CONTRACT as V21F4N_CONTRACT,
    DEVELOPMENT as V21F4N_RESULT,
    LOCAL_LENGTH,
    PATH_END,
    PATH_START,
    _corridor_config,
    _fasta_paths,
    _load_longest,
    _materialize_cell,
    _residual_config,
)


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/54"
PREREG = Path("docs/kmer-sphere-v21f4o-residual-path-blocks-preregistration.md")
SOURCE = Path("helixatlas_path/residual_blocks.py")
CONTRACT = Path("results/kmer_sphere_v21f4o_residual_path_blocks_contract.json")
PILOT = Path("results/kmer_sphere_v21f4o_residual_path_blocks_pilot.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4o_residual_path_blocks_development.json")
CONTRACT_SHA256 = "82c5406d65f58d149b2f2a6873d43d9790ae19f6ba0e0f8b61e455e77fd06d9a"
PILOT_POSITIVE_IDS = (
    "GCF_019249765.2:GCF_019249765.2_v21f4n_2:two_strain:5:perfect:2.0:420:constant:2026081806",
    "GCF_019249765.2:GCF_019249765.2_v21f4n_1:two_strain:3:perfect:0.5:220:constant:2026081805",
    "GCF_009493705.1:GCF_009493705.1_v21f4n_1:two_strain:5:interrupted:0.5:420:constant:2026081805",
    "GCF_009493705.1:GCF_009493705.1_v21f4n_1:two_strain:8:perfect:2.0:220:cycle:2026081806",
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _block_config(insert_mean: int) -> ResidualBlockConfig:
    return ResidualBlockConfig(
        expected_insert_mean=insert_mean,
        insert_sd=15.0,
        path_edges=PATH_END - PATH_START - 20,
        event_link_bases=21,
        minimum_fragment_log_bayes=4.0,
        minimum_supporting_fragments=2,
        minimum_single_fragment_events=3,
        minimum_net_gain=0.0,
        maximum_alignments_per_mate=8,
        maximum_insert_z=5.0,
        alternate_fractions=(0.05, 0.10, 0.20, 0.30, 0.40),
        fallback_phred=20,
    )


def _matching_null(positive: dict, cells: list[dict]) -> dict:
    matches = [
        row for row in cells
        if row["sample_type"] == "no_target"
        and row["accession"] == positive["accession"]
        and row["locus_id"] == positive["locus_id"]
        and row["insert_mean"] == positive["insert_mean"]
        and row["quality_profile"] == positive["quality_profile"]
        and row["technical_seed"] == positive["technical_seed"]
    ]
    if len(matches) != 1:
        raise RuntimeError(f"expected one matched null for {positive['cell_id']}")
    return matches[0]


def prepare_contract() -> dict:
    old_contract = json.loads(V21F4N_CONTRACT.read_text())
    old_result = json.loads(V21F4N_RESULT.read_text())
    old_by_id = {row["cell_id"]: row for row in old_result["rows"]}
    cells = [row for row in old_contract["cells"] if row["split"] == "development"]
    positives = [row for row in cells if row["sample_type"] == "two_strain"]
    rescue = [
        row for row in positives
        if old_by_id[row["cell_id"]]["all_truth_edges_observed"]
        and not old_by_id[row["cell_id"]]["reported"]
    ]
    retention = [
        row for row in positives
        if old_by_id[row["cell_id"]]["all_truth_edges_observed"]
        and old_by_id[row["cell_id"]]["reported"]
    ]
    nulls = [row for row in cells if row["sample_type"] == "no_target"]
    pilot_positives = [next(row for row in rescue if row["cell_id"] == cell_id) for cell_id in PILOT_POSITIVE_IDS]
    pilot_nulls = [_matching_null(row, cells) for row in pilot_positives]
    config = _block_config(220)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4o_residual_path_blocks",
        "status": "frozen_before_v21f4o_outcomes",
        "issue": ISSUE,
        "boundary": {
            "development_only": True,
            "previous_internal_validation_is_diagnostic_only": True,
            "reserved_heldout_opened": False,
            "v21g_authorized": False,
        },
        "pilot_positive_ids": [row["cell_id"] for row in pilot_positives],
        "pilot_no_target_ids": [row["cell_id"] for row in pilot_nulls],
        "development_rescue_ids": sorted(row["cell_id"] for row in rescue),
        "development_retention_ids": sorted(row["cell_id"] for row in retention),
        "development_no_target_ids": sorted(row["cell_id"] for row in nulls),
        "counts": {
            "pilot_positive": len(pilot_positives),
            "pilot_no_target": len(pilot_nulls),
            "development_rescue": len(rescue),
            "development_retention": len(retention),
            "development_no_target": len(nulls),
        },
        "fixed_block_model": {
            **config.__dict__,
            "expected_insert_mean": "cell-specific frozen 220 or 420",
            "block_penalty": "specific_block_count * log1p(3 * path_edges)",
            "decision_molecule_bound": "exact-duplicate-collapsed lower bound",
        },
        "fixed_sphere_frontier": {
            "source": "V21f4n candidate-free observed sphere corridor",
            "beam_width": 128,
            "maximum_paths": 64,
            "scoring_flank_bases": 80,
            "reference_candidate_count": 0,
        },
        "gates": {
            "pilot_minimum_rescue_h1": 3,
            "pilot_maximum_no_target_h1": 0,
            "development_minimum_rescue_h1": 8,
            "development_minimum_retained_h1": len(retention),
            "development_maximum_no_target_h1": 1,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True,
            "deterministic": True,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(SOURCE): sha256(SOURCE),
            str(V21F4N_CONTRACT): sha256(V21F4N_CONTRACT),
            str(V21F4N_RESULT): sha256(V21F4N_RESULT),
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


def _locus_materialization(contract: dict) -> dict[str, tuple[str, int]]:
    old_contract = json.loads(V21F4N_CONTRACT.read_text())
    needed = {
        cell_id.split(":")[1]
        for key in (
            "development_rescue_ids", "development_retention_ids", "development_no_target_ids"
        )
        for cell_id in contract[key]
    }
    paths = _fasta_paths()
    output = {}
    for panel in old_contract["panel"]:
        if panel["split"] != "development":
            continue
        sequence = _load_longest(paths[panel["accession"]])
        for locus in panel["loci"]:
            if locus["locus_id"] in needed:
                local = sequence[locus["contig_start"] : locus["contig_start"] + LOCAL_LENGTH]
                output[locus["locus_id"]] = (local, locus["motif_bases"])
    return output


def _cells_by_id() -> dict[str, dict]:
    old_contract = json.loads(V21F4N_CONTRACT.read_text())
    return {row["cell_id"]: row for row in old_contract["cells"]}


def _run_cell(row: dict, local: str, motif_bases: int) -> dict:
    materialized = {**row, "motif_bases": motif_bases}
    pairs, alternate, source, _ = _materialize_cell(materialized, local)
    truth = alternate[PATH_START:PATH_END] if alternate else None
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
        left = right = ""
        block = score_residual_path_blocks(
            pairs, major or source[PATH_START:PATH_END], [], left, right,
            _block_config(row["insert_mean"]),
        )
    truth_row = next((item for item in block["rows"] if item["sequence"] == truth), None)
    best = block["rows"][0] if block["rows"] else None
    return {
        "cell_id": row["cell_id"],
        "accession": row["accession"],
        "locus_id": row["locus_id"],
        "sample_type": row["sample_type"],
        "insert_mean": row["insert_mean"],
        "quality_profile": row["quality_profile"],
        "technical_seed": row["technical_seed"],
        "pair_count": len(pairs),
        "old_presence_status": frontier.get("presence_status", frontier["status"]),
        "sphere_frontier_paths": len(frontier_rows),
        "new_status": block["status"],
        "new_reason": block["reason"],
        "best_path_is_truth": best["sequence"] == truth if best and truth else None,
        "best_path_net_gain": best["net_gain"] if best else None,
        "best_path_supporting_fragments": best.get("supporting_fragments") if best else None,
        "best_path_maximum_fragment_events": best.get("maximum_fragment_events") if best else None,
        "truth_in_frontier": truth_row is not None if truth else None,
        "truth_block_rank": truth_row["rank"] if truth_row else None,
        "truth_block_eligible": truth_row["eligible"] if truth_row else None,
        "truth_block_net_gain": truth_row["net_gain"] if truth_row else None,
        "truth_supporting_fragments": truth_row.get("supporting_fragments") if truth_row else None,
        "truth_maximum_fragment_events": truth_row.get("maximum_fragment_events") if truth_row else None,
        "left_flank_bases": len(left),
        "right_flank_bases": len(right),
        "duplicates_removed": block.get("duplicates", {}).get("duplicate_observations_removed", 0),
        "reference_candidate_count": block["reference_candidate_count"],
    }


def _process_controls() -> dict:
    major = "ACGT" * 20
    def changed(positions: tuple[int, ...]) -> str:
        values = list(major)
        for position in positions:
            values[position] = next(base for base in "ACGT" if base != values[position])
        return "".join(values)
    singleton = changed((34,))
    coherent = changed((30, 34, 38))
    config = ResidualBlockConfig(expected_insert_mean=80, path_edges=60)
    def score(pairs: list[PairObservation], candidate: str) -> str:
        return score_residual_path_blocks(
            pairs, major, [{"sequence": candidate}], "", "", config
        )["status"]
    return {
        "singleton_rejected": score([
            PairObservation("single", singleton, "", "I" * 80, "")
        ], singleton) == "h0_sufficient",
        "coherent_single_retained": score([
            PairObservation("coherent", coherent, "", "I" * 80, "")
        ], coherent) == "h1_added",
        "replicated_single_event_retained": score([
            PairObservation("first", singleton[10:70], "", "I" * 60, ""),
            PairObservation("second", singleton[20:80], "", "I" * 60, ""),
        ], singleton) == "h1_added",
        "duplicate_upper_only_ambiguous": score([
            PairObservation("dup:1", singleton, "", "I" * 80, ""),
            PairObservation("dup:2", singleton, "", "I" * 80, ""),
        ], singleton) == "molecule_identity_ambiguous",
    }


def _run_ids(ids: list[str]) -> list[dict]:
    contract = json.loads(CONTRACT.read_text())
    cells = _cells_by_id()
    loci = _locus_materialization(contract)
    rows = []
    for cell_id in ids:
        row = cells[cell_id]
        local, motif_bases = loci[row["locus_id"]]
        rows.append(_run_cell(row, local, motif_bases))
    return rows


def run_pilot() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4o contract changed")
    contract = json.loads(CONTRACT.read_text())
    ids = contract["pilot_positive_ids"] + contract["pilot_no_target_ids"]
    rows = _run_ids(ids)
    positive_ids = set(contract["pilot_positive_ids"])
    positives = [row for row in rows if row["cell_id"] in positive_ids]
    nulls = [row for row in rows if row["cell_id"] not in positive_ids]
    controls = _process_controls()
    repeated_controls = _process_controls()
    metrics = {
        "positive_cells": len(positives),
        "positive_h1": sum(row["new_status"] == "h1_added" for row in positives),
        "no_target_cells": len(nulls),
        "no_target_h1": sum(row["new_status"] == "h1_added" for row in nulls),
    }
    gates = {
        "positive_rescue": metrics["positive_h1"] >= contract["gates"]["pilot_minimum_rescue_h1"],
        "no_target_specificity": metrics["no_target_h1"] <= contract["gates"]["pilot_maximum_no_target_h1"],
        "process_controls": all(controls.values()),
        "deterministic_controls": controls == repeated_controls,
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "memory": _peak_rss_gib() <= contract["gates"]["maximum_peak_rss_gib"],
    }
    passed = all(gates.values())
    payload = {
        "experiment": contract["experiment"],
        "stage": "mechanism_pilot",
        "contract_sha256": CONTRACT_SHA256,
        "passed": passed,
        "development_expansion_authorized": passed,
        "fresh_validation_authorized": False,
        "reserved_heldout_opened": False,
        "controls": controls,
        "metrics": metrics,
        "gates": gates,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rows,
    }
    PILOT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run_development() -> dict:
    if not PILOT.exists() or not json.loads(PILOT.read_text())["passed"]:
        raise RuntimeError("frozen mechanism pilot did not authorize expansion")
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4o contract changed")
    contract = json.loads(CONTRACT.read_text())
    ids = (
        contract["development_rescue_ids"]
        + contract["development_retention_ids"]
        + contract["development_no_target_ids"]
    )
    rows = _run_ids(ids)
    rescue_ids = set(contract["development_rescue_ids"])
    retention_ids = set(contract["development_retention_ids"])
    null_ids = set(contract["development_no_target_ids"])
    rescue = [row for row in rows if row["cell_id"] in rescue_ids]
    retention = [row for row in rows if row["cell_id"] in retention_ids]
    nulls = [row for row in rows if row["cell_id"] in null_ids]
    metrics = {
        "rescue_cells": len(rescue),
        "rescue_h1": sum(row["new_status"] == "h1_added" for row in rescue),
        "retention_cells": len(retention),
        "retained_h1": sum(row["new_status"] == "h1_added" for row in retention),
        "no_target_cells": len(nulls),
        "no_target_h1": sum(row["new_status"] == "h1_added" for row in nulls),
    }
    gates = {
        "rescue": metrics["rescue_h1"] >= contract["gates"]["development_minimum_rescue_h1"],
        "retention": metrics["retained_h1"] >= contract["gates"]["development_minimum_retained_h1"],
        "no_target_specificity": metrics["no_target_h1"] <= contract["gates"]["development_maximum_no_target_h1"],
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "memory": _peak_rss_gib() <= contract["gates"]["maximum_peak_rss_gib"],
    }
    passed = all(gates.values())
    payload = {
        "experiment": contract["experiment"],
        "stage": "development_expansion",
        "contract_sha256": CONTRACT_SHA256,
        "passed": passed,
        "fresh_validation_authorized": passed,
        "reserved_heldout_opened": False,
        "metrics": metrics,
        "gates": gates,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rows,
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
