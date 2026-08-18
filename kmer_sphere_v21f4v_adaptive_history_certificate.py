"""Develop, freeze, and confirm V21f4v bounded search stability."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
import time
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path import (
    FragmentFrontierConfig,
    SearchStabilityConfig,
    assemble_component_path_set,
    certify_component_search,
    infer_layered_repeat_state,
    propose_adaptive_fragment_frontier,
    rank_block_aware_classes,
    score_artifact_aware_presence,
    score_residual_path_blocks,
    score_truth_evidence_observability,
)
from helixatlas_path.likelihood import FragmentLikelihoodConfig, _common_scoring_flanks
from helixatlas_path.paired_residual import _unlinked_mates
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4n_repeat_generalization import PATH_END, PATH_START
from kmer_sphere_v21f4o_residual_path_blocks import _block_config
from kmer_sphere_v21f4p_block_aware_classes import LIKELIHOOD_RATIO_FLOOR
import kmer_sphere_v21f4q_fresh_validation as v21f4q
import kmer_sphere_v21f4s_adaptive_frontier as v21f4s
import kmer_sphere_v21f4t_fresh_locus_validation as v21f4t
import kmer_sphere_v21f4u_evidence_observability as v21f4u


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/68"
PREREG = Path("docs/kmer-sphere-v21f4v-adaptive-history-certificate-preregistration.md")
DEVELOPMENT = Path("results/kmer_sphere_v21f4v_adaptive_history_certificate_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4v_adaptive_history_certificate_contract.json")
CONFIRMATION = Path("results/kmer_sphere_v21f4v_adaptive_history_certificate_confirmation.json")
CONTRACT_SHA256 = "44438e9e2fd956fdacd604282505839c1c0ea275ad06e8734dc5c1ee84328136"
SEED = 2026082301
TECHNICAL_SEED = 2026082301
STABILITY_CONFIG = SearchStabilityConfig(
    history_schedule=(3, 6, 8), minimum_stable_terminal_levels=2
)
CONFIRMATION_POSITIVES = v21f4u.CONFIRMATION_POSITIVES


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _frontier_configs(histories: int) -> tuple[FragmentFrontierConfig, FragmentFrontierConfig]:
    common = {
        "maximum_paths": 256,
        "edge_quota_fraction": 0.25,
        "coherence_quota_fraction": 0.50,
        "fragment_coherence_weight": 1.0,
        "minimum_histories_per_node": histories,
    }
    return (
        FragmentFrontierConfig(portfolio_beam_width=512, **common),
        FragmentFrontierConfig(portfolio_beam_width=768, **common),
    )


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["sample_type"],
        row.get("copies", "none"), row.get("topology", "none"),
        row.get("alternate_depth", 0), row["insert_mean"],
        row["quality_profile"], row["technical_seed"], "v21f4v",
    )
    return ":".join(map(str, values))


def _materialize_cell(row: dict, local: str, motif_bases: int):
    cell_seed = int.from_bytes(
        hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest()[:8], "big"
    )
    rng = np.random.default_rng(cell_seed)
    pairs = v21f4q._simulate_pairs(
        local, 10.0, row["insert_mean"], row["quality_profile"], rng, "major"
    )
    alternate = None
    if row["sample_type"] == "two_strain":
        alternate, _ = v21f4q._construct_alternate(
            local, motif_bases, row["copies"], row["topology"]
        )
        pairs += v21f4q._simulate_pairs(
            alternate,
            row["alternate_depth"],
            row["insert_mean"],
            row["quality_profile"],
            rng,
            "alternate",
        )
    pairs = v21f4q._opaque_shuffle(pairs, rng)
    if row["sample_type"] == "systematic_error":
        pairs = v21f4q._systematic_cycle_errors(pairs, rng)
    elif row["sample_type"] == "chimera":
        pairs = v21f4q._heterogeneous_chimeras(pairs, rng)
    return pairs, alternate


def _run_stage(pairs, local: str, insert_mean: int, histories: int) -> dict:
    initial, expanded = _frontier_configs(histories)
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
            pairs, major, frontier_rows, left, right, _block_config(insert_mean)
        )
    else:
        block = {
            "status": "non_identifiable",
            "reason": "no_frontier_rows",
            "rows": [],
            "reference_candidate_count": 0,
        }
    artifact = score_artifact_aware_presence(block, v21f4s._artifact_config())
    ranked = None
    if artifact["status"] == "h1_added":
        eligible = [item for item in artifact["rows"] if item["artifact_eligible"]]
        layered = infer_layered_repeat_state(
            pairs, frontier_rows, major, v21f4q._repeat_config()
        )
        ranked = rank_block_aware_classes(
            eligible,
            layered["denoised"],
            likelihood_ratio_floor=LIKELIHOOD_RATIO_FLOOR,
        )
    components = assemble_component_path_set(major, ranked)
    cycle_rows = [{
        "sequence_sha256": hashlib.sha256(
            item["sequence"].encode("ascii")
        ).hexdigest(),
        "artifact_eligible": item["artifact_eligible"],
        "correlated_cycle_error_compatible": item.get(
            "correlated_cycle_error_compatible", False
        ),
        "maximum_cycle_gain_fraction": item.get("maximum_cycle_gain_fraction"),
        "maximum_cycle_window": item.get("maximum_cycle_window"),
        "positive_cycle_log_gain": item.get("positive_cycle_log_gain", 0.0),
    } for item in artifact["rows"] if item.get("eligible")]
    return {
        "histories_per_node": histories,
        "proposal_status": proposal["status"],
        "major_path": major,
        "frontier_sequences": [item["sequence"] for item in frontier_rows],
        "artifact_presence_status": artifact["status"],
        "artifact_presence_reason": artifact["reason"],
        "correlated_cycle_error_paths": artifact.get(
            "correlated_cycle_error_paths", 0
        ),
        "cycle_gain_rows": cycle_rows,
        "class_status": ranked["status"] if ranked else None,
        "component_sequence_sha256": components["component_sequence_sha256"],
        "component_count": components["component_count"],
        "initial_portfolio_peak_states": proposal.get("initial_portfolio_peak_states", 0),
        "portfolio_peak_states": proposal.get("portfolio_peak_states", 0),
        "selected_beam_width": proposal.get("selected_beam_width", initial.portfolio_beam_width),
        "final_frontier_saturated": proposal.get("final_frontier_saturated", False),
        "completed_path_count_before_limit": proposal.get("completed_path_count_before_limit", 0),
        "path_output_truncated": proposal.get("path_output_truncated", False),
        "maximum_reconverged_nodes": proposal.get("maximum_reconverged_nodes", 0),
        "maximum_node_history_count": proposal.get("maximum_node_history_count", 0),
        "expanded_states": proposal["expanded_states"],
        "reference_candidate_count": (
            proposal["reference_candidate_count"]
            + block["reference_candidate_count"]
            + artifact["reference_candidate_count"]
            + components["reference_candidate_count"]
        ),
    }


def _truth_evidence(pairs, local: str, truth: str, insert_mean: int) -> dict:
    true_major = local[PATH_START:PATH_END]
    flank_config = FragmentLikelihoodConfig(
        mapping_kmer=21, minimum_mapping_kmers=3, scoring_flank_bases=80
    )
    left, right = _common_scoring_flanks(
        _unlinked_mates(pairs), [true_major, truth], flank_config
    )
    return score_truth_evidence_observability(
        pairs,
        true_major,
        truth,
        left,
        right,
        _block_config(insert_mean),
        v21f4s._artifact_config(),
    )


def _run_cell(
    row: dict,
    local: str,
    motif_bases: int,
    *,
    materializer=None,
) -> dict:
    started = time.perf_counter()
    materializer = materializer or _materialize_cell
    pairs, alternate = materializer(row, local, motif_bases)
    truth = alternate[PATH_START:PATH_END] if alternate else None

    stages = [_run_stage(pairs, local, row["insert_mean"], STABILITY_CONFIG.history_schedule[0])]
    first = stages[0]
    local_reconvergence_pressure = (
        first["final_frontier_saturated"]
        and first["maximum_reconverged_nodes"] > 0
    )
    if local_reconvergence_pressure:
        for histories in STABILITY_CONFIG.history_schedule[1:]:
            stages.append(_run_stage(pairs, local, row["insert_mean"], histories))
    certificate = certify_component_search(stages, STABILITY_CONFIG)
    selected = stages[certificate["selected_stage_index"]]

    evidence = _truth_evidence(pairs, local, truth, row["insert_mean"]) if truth else None
    truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest() if truth else None
    reported_components = certificate["reported_component_sequence_sha256"]
    return {
        **row,
        "pair_count": len(pairs),
        "pair_multiset_sha256": v21f4q._pairs_sha256(pairs),
        "path_observable": evidence["path_observable"] if evidence else None,
        "presence_observable": evidence["presence_observable"] if evidence else None,
        "truth_edge_observable_fraction": (
            evidence["truth_edge_observable_fraction"] if evidence else None
        ),
        "truth_supporting_fragments": (
            evidence["truth_supporting_fragments"] if evidence else None
        ),
        "truth_maximum_coordinate_fragments": (
            evidence["truth_maximum_coordinate_fragments"] if evidence else None
        ),
        "truth_in_proposal": (
            selected["major_path"] == truth or truth in selected["frontier_sequences"]
            if truth else None
        ),
        "fixed_three_truth_in_proposal": (
            first["major_path"] == truth or truth in first["frontier_sequences"]
            if truth else None
        ),
        "raw_selected_artifact_presence_status": selected["artifact_presence_status"],
        "artifact_presence_status": certificate["reported_artifact_presence_status"],
        "artifact_presence_reason": certificate["reason"],
        "class_status": selected["class_status"] if certificate["h1_emission_allowed"] else None,
        "component_count": len(reported_components),
        "truth_in_component_set": (
            truth_hash in reported_components if truth_hash else None
        ),
        "raw_selected_truth_in_component_set": (
            truth_hash in selected["component_sequence_sha256"] if truth_hash else None
        ),
        "search_certificate_status": certificate["status"],
        "h1_emission_allowed": certificate["h1_emission_allowed"],
        "formal_global_completeness_claimed": certificate["formal_global_completeness_claimed"],
        "selected_histories_per_node": certificate["selected_histories_per_node"],
        "stable_terminal_levels": certificate["stable_terminal_levels"],
        "history_stage_count": len(stages),
        "local_reconvergence_pressure": local_reconvergence_pressure,
        "initial_portfolio_peak_states": first["initial_portfolio_peak_states"],
        "portfolio_peak_states": selected["portfolio_peak_states"],
        "selected_beam_width": selected["selected_beam_width"],
        "maximum_reconverged_nodes": max(stage["maximum_reconverged_nodes"] for stage in stages),
        "maximum_node_history_count": max(stage["maximum_node_history_count"] for stage in stages),
        "expanded_states": sum(stage["expanded_states"] for stage in stages),
        "fixed_three_expanded_states": first["expanded_states"],
        "reference_candidate_count": sum(stage["reference_candidate_count"] for stage in stages),
        "runtime_seconds": time.perf_counter() - started,
        "certificate": certificate,
        "stages": stages,
    }


def _summarize(rows: list[dict]) -> dict:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    path_observable = [row for row in positives if row["path_observable"]]
    presence_observable = [row for row in positives if row["presence_observable"]]
    h1 = [row for row in positives if row["artifact_presence_status"] == "h1_added"]
    presence_h1 = [
        row for row in presence_observable if row["artifact_presence_status"] == "h1_added"
    ]
    controls = {
        kind: [row for row in rows if row["sample_type"] == kind]
        for kind in ("no_target", "systematic_error", "chimera")
    }
    fixed_hits = [row for row in path_observable if row["fixed_three_truth_in_proposal"]]
    return {
        "cells": len(rows),
        "positive_cells": len(positives),
        "path_observable_cells": len(path_observable),
        "presence_observable_cells": len(presence_observable),
        "path_observable_proposal_recall": (
            sum(row["truth_in_proposal"] is True for row in path_observable)
            / len(path_observable) if path_observable else 0.0
        ),
        "fixed_three_path_observable_proposal_recall": (
            sum(row["fixed_three_truth_in_proposal"] is True for row in path_observable)
            / len(path_observable) if path_observable else 0.0
        ),
        "lost_fixed_three_path_hits": sum(not row["truth_in_proposal"] for row in fixed_hits),
        "presence_observable_h1_coverage": (
            len(presence_h1) / len(presence_observable) if presence_observable else 0.0
        ),
        "presence_observable_h1_conditional_truth_in_component_set": (
            sum(row["truth_in_component_set"] is True for row in presence_h1)
            / len(presence_h1) if presence_h1 else 0.0
        ),
        "presence_unobservable_h1": sum(
            not row["presence_observable"] and row["artifact_presence_status"] == "h1_added"
            for row in positives
        ),
        "h1_bearing_units": len({(row["accession"], row["locus_id"]) for row in h1}),
        "search_complete_within_bounds": sum(
            row["search_certificate_status"] == "search_complete_within_bounds" for row in rows
        ),
        "search_stable_within_schedule": sum(
            row["search_certificate_status"] == "search_stable_within_schedule" for row in rows
        ),
        "search_incomplete_ambiguous": sum(
            row["search_certificate_status"] == "search_incomplete_ambiguous" for row in rows
        ),
        "unstable_raw_h1_suppressed": sum(
            row["search_certificate_status"] == "search_incomplete_ambiguous"
            and row["raw_selected_artifact_presence_status"] == "h1_added"
            for row in rows
        ),
        "uncertified_reported_h1": sum(
            row["artifact_presence_status"] == "h1_added" and not row["h1_emission_allowed"]
            for row in rows
        ),
        "local_history_escalations": sum(row["history_stage_count"] > 1 for row in rows),
        "maximum_selected_histories_per_node": max(
            row["selected_histories_per_node"] for row in rows
        ),
        "no_target_h1": sum(
            row["artifact_presence_status"] == "h1_added" for row in controls["no_target"]
        ),
        "systematic_error_h1": sum(
            row["artifact_presence_status"] == "h1_added" for row in controls["systematic_error"]
        ),
        "chimera_h1": sum(
            row["artifact_presence_status"] == "h1_added" for row in controls["chimera"]
        ),
        "control_false_unique": sum(
            row["artifact_presence_status"] == "h1_added" and row["class_status"] == "resolved"
            for values in controls.values() for row in values
        ),
        "control_status_counts": {
            kind: dict(sorted(Counter(row["artifact_presence_status"] for row in values).items()))
            for kind, values in controls.items()
        },
        "expanded_state_ratio_vs_fixed_three": (
            sum(row["expanded_states"] for row in rows)
            / sum(row["fixed_three_expanded_states"] for row in rows)
        ),
        "expanded_states_total": sum(row["expanded_states"] for row in rows),
        "runtime_seconds_total": sum(row["runtime_seconds"] for row in rows),
        "runtime_seconds_median": float(np.median([row["runtime_seconds"] for row in rows])),
    }


def run_development() -> dict:
    u_contract = json.loads(v21f4u.CONTRACT.read_text())
    u_result = json.loads(v21f4u.CONFIRMATION.read_text())
    loci = v21f4q._load_loci(u_contract)
    rows = []
    for source in u_contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        rows.append(_run_cell(
            source,
            local,
            motif_bases,
            materializer=v21f4u._materialize_cell,
        ))

    t_contract = json.loads(v21f4t.CONTRACT.read_text())
    t_loci = v21f4q._load_loci(t_contract)
    old_miss_id = json.loads(v21f4u.DEVELOPMENT.read_text())["known_miss"]["cell_id"]
    old_source = next(row for row in t_contract["cells"] if row["cell_id"] == old_miss_id)
    local, motif_bases = t_loci[old_source["locus_id"]]
    old_miss = _run_cell(
        old_source, local, motif_bases, materializer=v21f4t._materialize_cell
    )
    fresh_miss_id = next(
        row["cell_id"] for row in u_result["rows"]
        if row["path_observable"] and not row["truth_in_proposal"]
    )
    fresh_miss = next(row for row in rows if row["cell_id"] == fresh_miss_id)
    summary = _summarize(rows)
    payload = {
        "experiment": "kmer_sphere_v21f4v_adaptive_history_certificate_development",
        "stage": "revealed_v21f4u_panel_plus_v21f4t_miss",
        "history_schedule": list(STABILITY_CONFIG.history_schedule),
        "known_misses": [old_miss, fresh_miss],
        "known_misses_recovered": sum(
            row["truth_in_proposal"] is True
            and row["truth_in_component_set"] is True
            and row["artifact_presence_status"] == "h1_added"
            for row in (old_miss, fresh_miss)
        ),
        "known_misses_terminally_stable": sum(
            row["search_certificate_status"] == "search_stable_within_schedule"
            for row in (old_miss, fresh_miss)
        ),
        "summary": summary,
        "v21f4t_reclassified": False,
        "v21f4u_reclassified": False,
        "reserved_heldout_opened": False,
        "rows": rows,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _confirmation_cells(t_contract: dict) -> list[dict]:
    rows = []
    for panel in t_contract["panel"]:
        for locus in panel["loci"]:
            for copies, topology, depth, insert, quality in CONFIRMATION_POSITIVES:
                row = {
                    "accession": panel["accession"],
                    "locus_id": locus["locus_id"],
                    "sample_type": "two_strain",
                    "copies": copies,
                    "topology": topology,
                    "alternate_depth": depth,
                    "insert_mean": insert,
                    "quality_profile": quality,
                    "technical_seed": TECHNICAL_SEED,
                }
                row["cell_id"] = _cell_id(row)
                rows.append(row)
            for sample_type, insert, quality in (
                ("no_target", 220, "constant"),
                ("systematic_error", 220, "constant"),
                ("chimera", 420, "cycle"),
            ):
                row = {
                    "accession": panel["accession"],
                    "locus_id": locus["locus_id"],
                    "sample_type": sample_type,
                    "insert_mean": insert,
                    "quality_profile": quality,
                    "technical_seed": TECHNICAL_SEED,
                }
                row["cell_id"] = _cell_id(row)
                rows.append(row)
    rows.sort(key=lambda row: hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest())
    return rows


def prepare_contract() -> dict:
    development = json.loads(DEVELOPMENT.read_text())
    if development["known_misses_recovered"] != 2:
        raise RuntimeError("bounded stability mechanism did not recover both known misses")
    if development["known_misses_terminally_stable"] != 2:
        raise RuntimeError("known misses did not stabilize at the terminal levels")
    if development["summary"]["lost_fixed_three_path_hits"]:
        raise RuntimeError("adaptive schedule lost a fixed-three truth proposal")
    if any(development["summary"][key] for key in (
        "no_target_h1", "systematic_error_h1", "chimera_h1",
        "control_false_unique", "uncertified_reported_h1",
    )):
        raise RuntimeError("development regressed a control or certification invariant")

    t_contract = json.loads(v21f4t.CONTRACT.read_text())
    rows = _confirmation_cells(t_contract)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4v_adaptive_history_certificate_confirmation",
        "status": "frozen_before_fresh_seed_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "genome by locus; factor cells and technical seed are nested",
        "boundary": {
            "v21f4t_and_v21f4u_are_revealed_development_only": True,
            "prior_failures_reclassified": False,
            "fresh_technical_draws_frozen_before_outcomes": True,
            "reserved_heldout_opened": False,
        },
        "panel": t_contract["panel"],
        "cells": rows,
        "counts": {
            "genomes": len(t_contract["panel"]),
            "genome_loci": sum(len(row["loci"]) for row in t_contract["panel"]),
            "two_strain": sum(row["sample_type"] == "two_strain" for row in rows),
            "no_target": sum(row["sample_type"] == "no_target" for row in rows),
            "systematic_error": sum(row["sample_type"] == "systematic_error" for row in rows),
            "chimera": sum(row["sample_type"] == "chimera" for row in rows),
        },
        "fixed_stack": {
            "history_schedule": list(STABILITY_CONFIG.history_schedule),
            "minimum_stable_terminal_levels": STABILITY_CONFIG.minimum_stable_terminal_levels,
            "escalation_trigger": "final frontier saturation plus observed node reconvergence",
            "certificate_scope": "bounded search stability, not formal global completeness",
            "initial_beam_width": 512,
            "expanded_beam_width": 768,
            "maximum_paths": 256,
            "artifact_presence": v21f4s._artifact_config().__dict__,
            "likelihood_ratio_floor": LIKELIHOOD_RATIO_FLOOR,
        },
        "evaluation": {
            "path_observable": "all truth-specific k-mer edges observed",
            "presence_observable": "truth path passes frozen residual-block and artifact-aware evidence rule",
            "truth_labels_are_evaluation_only": True,
            "reported_h1_requires_unpruned_or_terminally_stable_certificate": True,
            "unstable_identity_maps_to": "search_incomplete_ambiguous",
        },
        "gates": {
            "minimum_path_observable_cells": 6,
            "minimum_presence_observable_cells": 4,
            "minimum_path_observable_proposal_recall": 0.90,
            "maximum_lost_fixed_three_path_hits": 0,
            "minimum_presence_observable_h1_coverage": 0.80,
            "minimum_presence_observable_h1_conditional_truth_in_component_set": 0.95,
            "maximum_presence_unobservable_h1": 0,
            "minimum_h1_bearing_units": 4,
            "maximum_uncertified_reported_h1": 0,
            "maximum_no_target_h1": 0,
            "maximum_systematic_error_h1": 0,
            "maximum_chimera_h1": 0,
            "maximum_control_false_unique": 0,
            "maximum_selected_histories_per_node": 8,
            "maximum_expanded_state_ratio_vs_fixed_three": 2.0,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True,
            "deterministic": True,
        },
        "caller_input_excludes": [
            "truth_sequence", "path_observable", "presence_observable", "source_label",
            "sample_type", "fragment_start", "realized_insert", "reference_candidates",
            "permutation_null",
        ],
        "sealed_reserved_heldout_accessions": t_contract["sealed_reserved_heldout_accessions"],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/fragment_frontier.py": sha256(Path("helixatlas_path/fragment_frontier.py")),
            "helixatlas_path/search_certificate.py": sha256(Path("helixatlas_path/search_certificate.py")),
            "helixatlas_path/evidence_observability.py": sha256(Path("helixatlas_path/evidence_observability.py")),
            "helixatlas_path/artifact_presence.py": sha256(Path("helixatlas_path/artifact_presence.py")),
            "helixatlas_path/residual_blocks.py": sha256(Path("helixatlas_path/residual_blocks.py")),
            str(DEVELOPMENT): sha256(DEVELOPMENT),
            str(v21f4u.CONTRACT): sha256(v21f4u.CONTRACT),
            str(v21f4u.CONFIRMATION): sha256(v21f4u.CONFIRMATION),
        },
        "stopping_rule": (
            "any failed gate freezes V21f4v without threshold repair; a pass authorizes "
            "only a separately preregistered fresh-locus validation and never opens V21g directly"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run_confirmation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4v contract changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source changed: {path}")
    loci = v21f4q._load_loci(contract)
    rows = []
    for row in contract["cells"]:
        local, motif_bases = loci[row["locus_id"]]
        rows.append(_run_cell(row, local, motif_bases))
    summary = _summarize(rows)
    gates = contract["gates"]
    checks = {
        "path_observable_cells": summary["path_observable_cells"] >= gates["minimum_path_observable_cells"],
        "presence_observable_cells": summary["presence_observable_cells"] >= gates["minimum_presence_observable_cells"],
        "path_observable_proposal_recall": summary["path_observable_proposal_recall"] >= gates["minimum_path_observable_proposal_recall"],
        "lost_fixed_three_path_hits": summary["lost_fixed_three_path_hits"] <= gates["maximum_lost_fixed_three_path_hits"],
        "presence_observable_h1_coverage": summary["presence_observable_h1_coverage"] >= gates["minimum_presence_observable_h1_coverage"],
        "presence_observable_h1_conditional_truth_in_component_set": summary["presence_observable_h1_conditional_truth_in_component_set"] >= gates["minimum_presence_observable_h1_conditional_truth_in_component_set"],
        "presence_unobservable_h1": summary["presence_unobservable_h1"] <= gates["maximum_presence_unobservable_h1"],
        "h1_bearing_units": summary["h1_bearing_units"] >= gates["minimum_h1_bearing_units"],
        "uncertified_reported_h1": summary["uncertified_reported_h1"] <= gates["maximum_uncertified_reported_h1"],
        "no_target_h1": summary["no_target_h1"] <= gates["maximum_no_target_h1"],
        "systematic_error_h1": summary["systematic_error_h1"] <= gates["maximum_systematic_error_h1"],
        "chimera_h1": summary["chimera_h1"] <= gates["maximum_chimera_h1"],
        "control_false_unique": summary["control_false_unique"] <= gates["maximum_control_false_unique"],
        "selected_histories_per_node": summary["maximum_selected_histories_per_node"] <= gates["maximum_selected_histories_per_node"],
        "expanded_state_ratio_vs_fixed_three": summary["expanded_state_ratio_vs_fixed_three"] <= gates["maximum_expanded_state_ratio_vs_fixed_three"],
    }
    first = contract["cells"][0]
    local, motif_bases = loci[first["locus_id"]]
    repeated = _run_cell(first, local, motif_bases)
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
        "stage": "fresh_technical_seed_bounded_stability_confirmation",
        "contract_sha256": CONTRACT_SHA256,
        "passed": passed,
        "fresh_locus_validation_authorized": passed,
        "v21g_authorized": False,
        "prior_failures_reclassified": False,
        "reserved_heldout_opened": False,
        "summary": summary,
        "gates": checks,
        "cross_cutting": cross_cutting,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rows,
    }
    CONFIRMATION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--development", action="store_true")
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--confirmation", action="store_true")
    arguments = parser.parse_args()
    if sum((arguments.development, arguments.prepare_contract, arguments.confirmation)) != 1:
        parser.error("choose exactly one action")
    if arguments.development:
        run_development()
    elif arguments.prepare_contract:
        prepare_contract()
    else:
        run_confirmation()


if __name__ == "__main__":
    main()
