"""Freeze and run V21f4t fresh-genome/locus validation."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import resource
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

from helixatlas_path import (
    assemble_component_path_set,
    infer_layered_repeat_state,
    observability,
    propose_adaptive_fragment_frontier,
    rank_block_aware_classes,
    score_artifact_aware_presence,
    score_residual_path_blocks,
)
from helixatlas_path.likelihood import FragmentLikelihoodConfig, _common_scoring_flanks
from helixatlas_path.paired_residual import _unlinked_mates
from kmer_sphere_v21b_observable_benchmark import CONTRACT as V21B_CONTRACT
from kmer_sphere_v21b_observable_benchmark import sha256, text_sha256
from kmer_sphere_v21f4n_repeat_generalization import LOCAL_LENGTH, PATH_END, PATH_START
from kmer_sphere_v21f4o_residual_path_blocks import _block_config
from kmer_sphere_v21f4p_block_aware_classes import LIKELIHOOD_RATIO_FLOOR
import kmer_sphere_v21f4q_fresh_validation as v21f4q
import kmer_sphere_v21f4s_adaptive_frontier as v21f4s


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/64"
PREREG = Path("docs/kmer-sphere-v21f4t-fresh-locus-validation-preregistration.md")
CONTRACT = Path("results/kmer_sphere_v21f4t_fresh_locus_validation_contract.json")
VALIDATION = Path("results/kmer_sphere_v21f4t_fresh_locus_validation.json")
CONTRACT_SHA256 = "96bb79965a7e0f344dbb7e252bedd7d6d5de2a1dfb63ac5298b082d3802fc45f"
SEED = 2026082101
ACCESSIONS = (
    "GCF_026015425.1",
    "GCF_026015565.1",
    "GCF_009494105.1",
    "GCF_009695805.1",
)
TECHNICAL_SEEDS = (2026082101, 2026082102)
POSITIVE_SCREEN = (
    (3, "perfect", 0.5, 220, "cycle"),
    (3, "interrupted", 2.0, 420, "constant"),
    (5, "perfect", 0.5, 420, "constant"),
    (5, "interrupted", 2.0, 220, "cycle"),
    (8, "perfect", 2.0, 420, "cycle"),
    (8, "interrupted", 0.5, 220, "constant"),
)
EXCLUDED_V21_ACCESSIONS = (
    "GCF_009493705.1", "GCF_009494035.1", "GCF_019127365.1",
    "GCF_019249755.2", "GCF_019249765.2", "GCF_024329865.1",
    "GCF_024329925.1", "GCF_026015265.1", "GCF_026015505.1",
    "GCF_026095235.1", "GCF_027664145.1", "GCF_032450655.1",
    "GCF_032452695.1", "GCF_032490555.1", "GCF_036938015.1",
    "GCF_036938395.1", "GCF_040097505.1", "GCF_050314935.1",
    "GCF_051861795.1", "GCF_052064705.1", "GCF_052117545.1",
    "GCF_949820605.1", "GCF_949820615.1", "GCF_949820655.1",
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _minimal_period(word: str) -> int:
    for period in range(1, len(word) + 1):
        if all(word[index] == word[index % period] for index in range(len(word))):
            return period
    return len(word)


def _choose_loci(sequence: str, accession: str) -> list[dict]:
    rng = np.random.default_rng(
        int.from_bytes(hashlib.sha256(f"{SEED}:{accession}:loci".encode()).digest()[:8], "big")
    )
    output: list[dict] = []
    occupied: list[int] = []
    for position in rng.permutation(np.arange(5000, len(sequence) - 5000, 1291)):
        if len(output) == 2:
            break
        start = int(position) - LOCAL_LENGTH // 2
        local = sequence[start : start + LOCAL_LENGTH]
        motif_bases = (6, 10)[len(output)]
        motif = local[200 : 200 + motif_bases]
        entrance = local[PATH_START : PATH_START + 20]
        exit_node = local[PATH_END - 20 : PATH_END]
        if len(local) != LOCAL_LENGTH or set(local) - set("ACGT"):
            continue
        if _minimal_period(motif) != motif_bases:
            continue
        if sequence.count(entrance) != 1 or sequence.count(exit_node) != 1:
            continue
        if any(abs(start - previous) < 3000 for previous in occupied):
            continue
        occupied.append(start)
        output.append({
            "locus_id": f"{accession}_v21f4t_{len(output) + 1}",
            "contig_start": start,
            "local_sha256": text_sha256(local),
            "motif_bases": motif_bases,
            "motif_sha256": text_sha256(motif),
            "entrance_sha256": text_sha256(entrance),
            "exit_sha256": text_sha256(exit_node),
        })
    if len(output) != 2:
        raise RuntimeError(f"unable to select two loci for {accession}")
    return output


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["sample_type"],
        row.get("copies", "none"), row.get("topology", "none"),
        row.get("alternate_depth", 0), row["insert_mean"],
        row["quality_profile"], row["technical_seed"], "v21f4t",
    )
    return ":".join(map(str, values))


def prepare_contract() -> dict:
    s_result = json.loads(v21f4s.DEVELOPMENT.read_text())
    v21b = json.loads(V21B_CONTRACT.read_text())
    if not s_result["passed"] or not s_result["fresh_locus_validation_authorized"]:
        raise RuntimeError("V21f4s did not authorize fresh-locus validation")
    if set(ACCESSIONS) & set(EXCLUDED_V21_ACCESSIONS):
        raise RuntimeError("V21f4t accession overlaps prior V21 outcomes")
    reserved = {
        row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
    }
    if set(ACCESSIONS) & reserved:
        raise RuntimeError("V21f4t accession overlaps sealed V21g panel")

    panel = []
    cells = []
    for accession in ACCESSIONS:
        path = v21f4q._fasta_path(accession)
        sequence = v21f4q._load_longest(path)
        loci = _choose_loci(sequence, accession)
        panel.append({
            "accession": accession,
            "fasta_path": str(path),
            "fasta_sha256": sha256(path),
            "longest_contig_sha256": text_sha256(sequence),
            "loci": loci,
        })
        for locus in loci:
            for copies, topology, depth, insert, quality in POSITIVE_SCREEN:
                for technical_seed in TECHNICAL_SEEDS:
                    row = {
                        "accession": accession,
                        "locus_id": locus["locus_id"],
                        "sample_type": "two_strain",
                        "copies": copies,
                        "topology": topology,
                        "alternate_depth": depth,
                        "insert_mean": insert,
                        "quality_profile": quality,
                        "technical_seed": technical_seed,
                    }
                    row["cell_id"] = _cell_id(row)
                    cells.append(row)
            for insert, quality in ((220, "constant"), (420, "cycle")):
                for technical_seed in TECHNICAL_SEEDS:
                    row = {
                        "accession": accession,
                        "locus_id": locus["locus_id"],
                        "sample_type": "no_target",
                        "insert_mean": insert,
                        "quality_profile": quality,
                        "technical_seed": technical_seed,
                    }
                    row["cell_id"] = _cell_id(row)
                    cells.append(row)
            for sample_type, insert, quality in (
                ("systematic_error", 220, "constant"),
                ("chimera", 420, "cycle"),
            ):
                for technical_seed in TECHNICAL_SEEDS:
                    row = {
                        "accession": accession,
                        "locus_id": locus["locus_id"],
                        "sample_type": sample_type,
                        "insert_mean": insert,
                        "quality_profile": quality,
                        "technical_seed": technical_seed,
                    }
                    row["cell_id"] = _cell_id(row)
                    cells.append(row)
    cells.sort(key=lambda row: hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest())
    counts = {
        kind: sum(row["sample_type"] == kind for row in cells)
        for kind in ("two_strain", "no_target", "systematic_error", "chimera")
    }
    initial, expanded = v21f4s._frontier_configs()
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4t_fresh_locus_validation",
        "status": "frozen_before_caller_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "genome by locus; factor cells and seeds are nested",
        "panel_selection": {
            "accession_order_key": "sha256(2026082101:v21f4t:accession:<accession>)",
            "excluded_v21_accessions": list(EXCLUDED_V21_ACCESSIONS),
            "selected_accessions": list(ACCESSIONS),
            "caller_outcomes_used_for_selection": False,
        },
        "panel": panel,
        "cells": cells,
        "counts": {
            "genomes": len(panel),
            "genome_loci": sum(len(row["loci"]) for row in panel),
            **counts,
        },
        "positive_screen": [
            {
                "copies": copies, "topology": topology, "alternate_depth": depth,
                "insert_mean": insert, "quality_profile": quality,
            }
            for copies, topology, depth, insert, quality in POSITIVE_SCREEN
        ],
        "fixed_stack": {
            "proposal": "V21f4s saturation-triggered fragment-aware frontier",
            "initial_frontier": initial.__dict__,
            "expanded_frontier": expanded.__dict__,
            "presence": "V21f4r artifact-aware coordinate and cycle replication",
            "identity": "V21f4p block-aware classes plus H0-inclusive component set",
            "artifact_presence": v21f4s._artifact_config().__dict__,
            "likelihood_ratio_floor": LIKELIHOOD_RATIO_FLOOR,
            "reference_candidates": 0,
        },
        "evaluation": {
            "primary_condition": "all_truth_edges_observed",
            "primary_aggregation": "mean of genome-locus rates",
            "technical_rows_are_not_independent_replicates": True,
            "identity_is_conditional_on_artifact_aware_h1": True,
        },
        "gates": {
            "minimum_complete_genome_loci": 6,
            "minimum_unit_macro_proposal_recall": 0.90,
            "minimum_unit_macro_h1_coverage": 0.50,
            "maximum_unit_macro_ambiguous_rate": 0.50,
            "minimum_unit_macro_h1_truth_in_component_set": 0.95,
            "minimum_per_genome_proposal_recall": 0.50,
            "maximum_no_target_h1": 0,
            "maximum_systematic_error_h1": 0,
            "maximum_chimera_h1": 0,
            "maximum_control_false_unique": 0,
            "maximum_median_h1_component_count": 6,
            "maximum_unsaturated_expansions": 0,
            "maximum_saturated_nonexpansions": 0,
            "maximum_selected_beam_width": expanded.portfolio_beam_width,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True,
            "deterministic": True,
        },
        "caller_input_excludes": [
            "truth_sequence", "source_label", "sample_type", "fragment_start",
            "realized_insert", "observability", "reference_candidate_sequences",
            "permutation_null",
        ],
        "sealed_reserved_heldout_accessions": sorted(reserved),
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/fragment_frontier.py": sha256(Path("helixatlas_path/fragment_frontier.py")),
            "helixatlas_path/artifact_presence.py": sha256(Path("helixatlas_path/artifact_presence.py")),
            "helixatlas_path/residual_blocks.py": sha256(Path("helixatlas_path/residual_blocks.py")),
            "helixatlas_path/block_classes.py": sha256(Path("helixatlas_path/block_classes.py")),
            "kmer_sphere_v21f4n_repeat_generalization.py": sha256(Path("kmer_sphere_v21f4n_repeat_generalization.py")),
            "kmer_sphere_v21f4q_fresh_validation.py": sha256(Path("kmer_sphere_v21f4q_fresh_validation.py")),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(v21f4s.CONTRACT): sha256(v21f4s.CONTRACT),
            str(v21f4s.DEVELOPMENT): sha256(v21f4s.DEVELOPMENT),
        },
        "stopping_rule": (
            "any failed conjunctive gate freezes V21f4t without threshold repair; "
            "pass authorizes only V21g design finalization"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _materialize_cell(row: dict, local: str, motif_bases: int):
    seed = int.from_bytes(hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest()[:8], "big")
    rng = np.random.default_rng(seed)
    pairs = v21f4q._simulate_pairs(
        local, 10.0, row["insert_mean"], row["quality_profile"], rng, "major"
    )
    alternate = None
    if row["sample_type"] == "two_strain":
        alternate, _ = v21f4q._construct_alternate(
            local, motif_bases, row["copies"], row["topology"]
        )
        pairs += v21f4q._simulate_pairs(
            alternate, row["alternate_depth"], row["insert_mean"],
            row["quality_profile"], rng, "alternate",
        )
    pairs = v21f4q._opaque_shuffle(pairs, rng)
    if row["sample_type"] == "systematic_error":
        pairs = v21f4q._systematic_cycle_errors(pairs, rng)
    elif row["sample_type"] == "chimera":
        pairs = v21f4q._heterogeneous_chimeras(pairs, rng)
    return pairs, alternate


def _run_cell(row: dict, local: str, motif_bases: int) -> dict:
    started = time.perf_counter()
    pairs, alternate = _materialize_cell(row, local, motif_bases)
    truth = alternate[PATH_START:PATH_END] if alternate else None
    visible = observability(pairs, truth, 21) if truth else None
    initial, expanded = v21f4s._frontier_configs()
    proposal = propose_adaptive_fragment_frontier(
        pairs,
        local[PATH_START : PATH_START + 20],
        local[PATH_END - 20 : PATH_END],
        v21f4q._residual_config(),
        initial,
        expanded,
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
    else:
        block = {"status": "non_identifiable", "rows": [], "reference_candidate_count": 0}
    artifact = score_artifact_aware_presence(block, v21f4s._artifact_config())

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
    top = ranked.get("top_evidence_set") if ranked else None
    return {
        **row,
        "pair_count": len(pairs),
        "pair_multiset_sha256": v21f4q._pairs_sha256(pairs),
        "all_truth_edges_observed": visible["all_truth_edges_observed"] if visible else None,
        "truth_edge_observable_fraction": visible["truth_edge_observable_fraction"] if visible else None,
        "truth_in_proposal": (
            major == truth or truth in [item["sequence"] for item in frontier_rows]
            if truth else None
        ),
        "major_is_truth": major == truth if truth else None,
        "frontier_paths": len(frontier_rows),
        "artifact_presence_status": artifact["status"],
        "artifact_presence_reason": artifact["reason"],
        "artifact_eligible_paths": artifact["eligible_paths"],
        "class_status": ranked["status"] if ranked else None,
        "top_set_member_count": top["member_count"] if top else None,
        "alternate_representative_is_truth": (
            top["representative_sequence_sha256"] == truth_hash if top and truth_hash else None
        ),
        "component_status": components["status"],
        "component_count": components["component_count"],
        "truth_in_component_set": (
            truth_hash in components["component_sequence_sha256"] if truth_hash else None
        ),
        "initial_portfolio_peak_states": proposal["initial_portfolio_peak_states"],
        "portfolio_peak_states": proposal["portfolio_peak_states"],
        "adaptive_expanded": proposal["adaptive_expanded"],
        "selected_beam_width": proposal["selected_beam_width"],
        "expanded_states": proposal["expanded_states"],
        "reference_candidate_count": (
            proposal["reference_candidate_count"]
            + block["reference_candidate_count"]
            + artifact["reference_candidate_count"]
            + components["reference_candidate_count"]
        ),
        "runtime_seconds": time.perf_counter() - started,
    }


def _mean(values: list[float]) -> float:
    return float(np.mean(values)) if values else 0.0


def _aggregate(rows: list[dict], contract: dict) -> tuple[dict, dict]:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    complete = [row for row in positives if row["all_truth_edges_observed"]]
    controls = {
        kind: [row for row in rows if row["sample_type"] == kind]
        for kind in ("no_target", "systematic_error", "chimera")
    }
    by_unit: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in complete:
        by_unit[(row["accession"], row["locus_id"])].append(row)
    unit_rows = []
    for (accession, locus_id), values in sorted(by_unit.items()):
        h1 = [row for row in values if row["artifact_presence_status"] == "h1_added"]
        unit_rows.append({
            "accession": accession,
            "locus_id": locus_id,
            "complete_cells": len(values),
            "h1_cells": len(h1),
            "proposal_recall": sum(row["truth_in_proposal"] is True for row in values) / len(values),
            "h1_coverage": len(h1) / len(values),
            "ambiguous_rate": sum(
                row["artifact_presence_status"] == "molecule_or_cycle_ambiguous"
                for row in values
            ) / len(values),
            "h1_truth_in_component_set": (
                sum(row["truth_in_component_set"] is True for row in h1) / len(h1)
                if h1 else 0.0
            ),
            "h1_alternate_exact_representative": (
                sum(row["alternate_representative_is_truth"] is True for row in h1) / len(h1)
                if h1 else 0.0
            ),
        })
    by_genome = defaultdict(list)
    for row in unit_rows:
        by_genome[row["accession"]].append(row["proposal_recall"])
    complete_h1 = [row for row in complete if row["artifact_presence_status"] == "h1_added"]
    control_false_unique = sum(
        row["artifact_presence_status"] == "h1_added" and row["class_status"] == "resolved"
        for values in controls.values() for row in values
    )
    initial_width = contract["fixed_stack"]["initial_frontier"]["portfolio_beam_width"]
    metrics = {
        "positive_cells": len(positives),
        "complete_observable_cells": len(complete),
        "complete_genome_loci": len(unit_rows),
        "unit_macro_proposal_recall": _mean([row["proposal_recall"] for row in unit_rows]),
        "unit_macro_h1_coverage": _mean([row["h1_coverage"] for row in unit_rows]),
        "unit_macro_ambiguous_rate": _mean([row["ambiguous_rate"] for row in unit_rows]),
        "unit_macro_h1_truth_in_component_set": _mean([
            row["h1_truth_in_component_set"] for row in unit_rows
        ]),
        "unit_macro_h1_alternate_exact_representative": _mean([
            row["h1_alternate_exact_representative"] for row in unit_rows
        ]),
        "per_genome_proposal_recall": {
            accession: _mean(values) for accession, values in sorted(by_genome.items())
        },
        "natural_proposal_recall": sum(row["truth_in_proposal"] is True for row in positives) / len(positives),
        "natural_h1_coverage": sum(row["artifact_presence_status"] == "h1_added" for row in positives) / len(positives),
        "natural_h1_truth_in_component_set": (
            sum(row["truth_in_component_set"] is True for row in complete_h1) / len(complete_h1)
            if complete_h1 else 0.0
        ),
        "no_target_h1": sum(row["artifact_presence_status"] == "h1_added" for row in controls["no_target"]),
        "systematic_error_h1": sum(row["artifact_presence_status"] == "h1_added" for row in controls["systematic_error"]),
        "chimera_h1": sum(row["artifact_presence_status"] == "h1_added" for row in controls["chimera"]),
        "control_false_unique": control_false_unique,
        "median_h1_component_count": (
            float(np.median([row["component_count"] for row in complete_h1]))
            if complete_h1 else math.inf
        ),
        "maximum_h1_component_count": max(
            (row["component_count"] for row in complete_h1), default=0
        ),
        "adaptive_expansions": sum(row["adaptive_expanded"] for row in rows),
        "unsaturated_expansions": sum(
            row["adaptive_expanded"] and row["initial_portfolio_peak_states"] < initial_width
            for row in rows
        ),
        "saturated_nonexpansions": sum(
            not row["adaptive_expanded"] and row["initial_portfolio_peak_states"] >= initial_width
            for row in rows
        ),
        "maximum_selected_beam_width": max(row["selected_beam_width"] for row in rows),
        "expanded_states_total": sum(row["expanded_states"] for row in rows),
        "runtime_seconds_total": sum(row["runtime_seconds"] for row in rows),
        "runtime_seconds_median": float(np.median([row["runtime_seconds"] for row in rows])),
        "runtime_seconds_maximum": max(row["runtime_seconds"] for row in rows),
    }
    gates = contract["gates"]
    checks = {
        "complete_genome_loci": metrics["complete_genome_loci"] >= gates["minimum_complete_genome_loci"],
        "unit_macro_proposal_recall": metrics["unit_macro_proposal_recall"] >= gates["minimum_unit_macro_proposal_recall"],
        "unit_macro_h1_coverage": metrics["unit_macro_h1_coverage"] >= gates["minimum_unit_macro_h1_coverage"],
        "unit_macro_ambiguous_rate": metrics["unit_macro_ambiguous_rate"] <= gates["maximum_unit_macro_ambiguous_rate"],
        "unit_macro_h1_truth_in_component_set": metrics["unit_macro_h1_truth_in_component_set"] >= gates["minimum_unit_macro_h1_truth_in_component_set"],
        "per_genome_proposal_recall": (
            len(metrics["per_genome_proposal_recall"]) == len(ACCESSIONS)
            and min(metrics["per_genome_proposal_recall"].values())
            >= gates["minimum_per_genome_proposal_recall"]
        ),
        "no_target_h1": metrics["no_target_h1"] <= gates["maximum_no_target_h1"],
        "systematic_error_h1": metrics["systematic_error_h1"] <= gates["maximum_systematic_error_h1"],
        "chimera_h1": metrics["chimera_h1"] <= gates["maximum_chimera_h1"],
        "control_false_unique": metrics["control_false_unique"] <= gates["maximum_control_false_unique"],
        "h1_component_width": metrics["median_h1_component_count"] <= gates["maximum_median_h1_component_count"],
        "unsaturated_expansions": metrics["unsaturated_expansions"] <= gates["maximum_unsaturated_expansions"],
        "saturated_nonexpansions": metrics["saturated_nonexpansions"] <= gates["maximum_saturated_nonexpansions"],
        "selected_beam_width": metrics["maximum_selected_beam_width"] <= gates["maximum_selected_beam_width"],
    }
    return {"metrics": metrics, "unit_rows": unit_rows}, checks


def run_validation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4t contract changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source changed: {path}")
    loci = v21f4q._load_loci(contract)
    rows = []
    for row in contract["cells"]:
        local, motif_bases = loci[row["locus_id"]]
        rows.append(_run_cell(row, local, motif_bases))
    summary, gates = _aggregate(rows, contract)
    first = contract["cells"][0]
    local, motif_bases = loci[first["locus_id"]]
    repeated = _run_cell(first, local, motif_bases)
    deterministic = all(
        repeated[key] == rows[0][key] for key in repeated if key != "runtime_seconds"
    )
    cross_cutting = {
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "deterministic": deterministic,
        "memory": _peak_rss_gib() <= contract["gates"]["maximum_peak_rss_gib"],
        "reserved_heldout_sealed": not any(
            row["accession"] in set(contract["sealed_reserved_heldout_accessions"])
            for row in rows
        ),
    }
    passed = all(gates.values()) and all(cross_cutting.values())
    payload = {
        "experiment": contract["experiment"],
        "stage": "prospective_fresh_genome_locus_validation",
        "contract_sha256": CONTRACT_SHA256,
        "passed": passed,
        "v21g_design_authorized": passed,
        "reserved_heldout_opened": False,
        "summary": summary,
        "gates": gates,
        "cross_cutting": cross_cutting,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rows,
    }
    VALIDATION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--validation", action="store_true")
    arguments = parser.parse_args()
    if arguments.prepare_contract == arguments.validation:
        parser.error("choose exactly one action")
    if arguments.prepare_contract:
        prepare_contract()
    else:
        run_validation()


if __name__ == "__main__":
    main()
