"""Develop, freeze, and confirm V21f4u evidence observability and node histories."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import resource
import time
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path import (
    FragmentFrontierConfig,
    assemble_component_path_set,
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
from kmer_sphere_v21f4t_fresh_locus_validation_attribution import ATTRIBUTION as V21F4T_ATTRIBUTION


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/66"
PREREG = Path("docs/kmer-sphere-v21f4u-evidence-observability-preregistration.md")
DEVELOPMENT = Path("results/kmer_sphere_v21f4u_evidence_observability_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4u_evidence_observability_contract.json")
CONFIRMATION = Path("results/kmer_sphere_v21f4u_evidence_observability_confirmation.json")
CONTRACT_SHA256 = "a044f235b62c0449c63057f97e81c95ef489f3db4c551f0ab0ffa4634152cd99"
SEED = 2026082201
TECHNICAL_SEED = 2026082201
HISTORIES_PER_NODE = 3
CONFIRMATION_POSITIVES = (
    (3, "perfect", 0.5, 220, "cycle"),
    (3, "interrupted", 2.0, 420, "constant"),
    (8, "interrupted", 0.5, 220, "constant"),
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _frontier_configs(histories: int = HISTORIES_PER_NODE):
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
        row["quality_profile"], row["technical_seed"], "v21f4u",
    )
    return ":".join(map(str, values))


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


def _run_cell(
    row: dict,
    local: str,
    motif_bases: int,
    *,
    histories: int = HISTORIES_PER_NODE,
    materializer=None,
) -> dict:
    started = time.perf_counter()
    materializer = materializer or _materialize_cell
    pairs, alternate = materializer(row, local, motif_bases)
    truth = alternate[PATH_START:PATH_END] if alternate else None
    true_major = local[PATH_START:PATH_END]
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
            pairs, major, frontier_rows, left, right, _block_config(row["insert_mean"])
        )
    else:
        block = {"status": "non_identifiable", "rows": [], "reference_candidate_count": 0}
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
    truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest() if truth else None

    evidence = None
    if truth:
        eval_flank_config = FragmentLikelihoodConfig(
            mapping_kmer=21, minimum_mapping_kmers=3, scoring_flank_bases=80
        )
        eval_left, eval_right = _common_scoring_flanks(
            _unlinked_mates(pairs), [true_major, truth], eval_flank_config
        )
        evidence = score_truth_evidence_observability(
            pairs,
            true_major,
            truth,
            eval_left,
            eval_right,
            _block_config(row["insert_mean"]),
            v21f4s._artifact_config(),
        )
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
        "truth_cycle_diverse_event_positions": (
            evidence["truth_cycle_diverse_event_positions"] if evidence else None
        ),
        "truth_in_proposal": (
            major == truth or truth in [item["sequence"] for item in frontier_rows]
            if truth else None
        ),
        "artifact_presence_status": artifact["status"],
        "artifact_presence_reason": artifact["reason"],
        "class_status": ranked["status"] if ranked else None,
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
            + (evidence["reference_candidate_count"] if evidence else 0)
        ),
        "runtime_seconds": time.perf_counter() - started,
    }


def _summarize(rows: list[dict], baseline_by_id: dict[str, dict] | None = None) -> dict:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    path_observable = [row for row in positives if row["path_observable"]]
    presence_observable = [row for row in positives if row["presence_observable"]]
    h1 = [row for row in positives if row["artifact_presence_status"] == "h1_added"]
    presence_h1 = [
        row for row in presence_observable if row["artifact_presence_status"] == "h1_added"
    ]
    presence_unobservable_h1 = [
        row for row in positives
        if not row["presence_observable"]
        and row["artifact_presence_status"] == "h1_added"
    ]
    controls = {
        kind: [row for row in rows if row["sample_type"] == kind]
        for kind in ("no_target", "systematic_error", "chimera")
    }
    baseline_path_hits = []
    lost_baseline_hits = []
    if baseline_by_id is not None:
        baseline_path_hits = [
            row for row in path_observable
            if baseline_by_id[row["cell_id"]].get("truth_in_proposal") is True
        ]
        lost_baseline_hits = [row for row in baseline_path_hits if not row["truth_in_proposal"]]
    new_h1 = [
        row for row in h1
        if baseline_by_id is not None
        and baseline_by_id[row["cell_id"]].get("artifact_presence_status") != "h1_added"
    ]
    initial_width = 512
    return {
        "cells": len(rows),
        "positive_cells": len(positives),
        "path_observable_cells": len(path_observable),
        "presence_observable_cells": len(presence_observable),
        "path_observable_proposal_recall": (
            sum(row["truth_in_proposal"] is True for row in path_observable)
            / len(path_observable) if path_observable else 0.0
        ),
        "presence_observable_h1_coverage": (
            sum(row["artifact_presence_status"] == "h1_added" for row in presence_observable)
            / len(presence_observable) if presence_observable else 0.0
        ),
        "path_observable_presence_unobservable_cells": sum(
            row["path_observable"] and not row["presence_observable"] for row in positives
        ),
        "presence_unobservable_ambiguous": sum(
            not row["presence_observable"]
            and row["artifact_presence_status"] == "molecule_or_cycle_ambiguous"
            for row in positives
        ),
        "h1_calls": len(h1),
        "all_h1_conditional_truth_in_component_set": (
            sum(row["truth_in_component_set"] is True for row in h1) / len(h1)
            if h1 else 0.0
        ),
        "presence_observable_h1_calls": len(presence_h1),
        "presence_observable_h1_conditional_truth_in_component_set": (
            sum(row["truth_in_component_set"] is True for row in presence_h1)
            / len(presence_h1) if presence_h1 else 0.0
        ),
        "presence_unobservable_h1": len(presence_unobservable_h1),
        "h1_bearing_units": len({
            (row["accession"], row["locus_id"]) for row in h1
        }),
        "baseline_path_hits": len(baseline_path_hits),
        "lost_baseline_path_hits": len(lost_baseline_hits),
        "new_h1_calls": len(new_h1),
        "new_h1_truth_retained": sum(
            row["truth_in_component_set"] is True for row in new_h1
        ),
        "new_false_h1_identity": sum(
            row["truth_in_component_set"] is not True for row in new_h1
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
        "adaptive_expansions": sum(row["adaptive_expanded"] for row in rows),
        "unsaturated_expansions": sum(
            row["adaptive_expanded"] and row["initial_portfolio_peak_states"] < initial_width
            for row in rows
        ),
        "saturated_nonexpansions": sum(
            not row["adaptive_expanded"]
            and row["initial_portfolio_peak_states"] >= initial_width
            for row in rows
        ),
        "maximum_selected_beam_width": max(row["selected_beam_width"] for row in rows),
        "expanded_states_total": sum(row["expanded_states"] for row in rows),
        "runtime_seconds_total": sum(row["runtime_seconds"] for row in rows),
        "runtime_seconds_median": float(np.median([row["runtime_seconds"] for row in rows])),
    }


def run_development() -> dict:
    t_contract = json.loads(v21f4t.CONTRACT.read_text())
    t_result = json.loads(v21f4t.VALIDATION.read_text())
    attribution = json.loads(V21F4T_ATTRIBUTION.read_text())
    loci = v21f4q._load_loci(t_contract)
    baseline_by_id = {row["cell_id"]: row for row in t_result["rows"]}
    rows = []
    for row in t_contract["cells"]:
        local, motif_bases = loci[row["locus_id"]]
        rows.append(_run_cell(
            row,
            local,
            motif_bases,
            materializer=v21f4t._materialize_cell,
        ))
    summary = _summarize(rows, baseline_by_id)
    miss_id = attribution["proposal"]["frozen_miss"]["cell_id"]
    miss = next(row for row in rows if row["cell_id"] == miss_id)
    payload = {
        "experiment": "kmer_sphere_v21f4u_evidence_observability_development",
        "stage": "revealed_v21f4t_development_and_regression_audit",
        "selected_histories_per_node": HISTORIES_PER_NODE,
        "known_miss_recovered": miss["truth_in_proposal"],
        "known_miss": miss,
        "summary": summary,
        "v21f4t_reclassified": False,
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
    t_contract = json.loads(v21f4t.CONTRACT.read_text())
    if not development["known_miss_recovered"]:
        raise RuntimeError("three-history mechanism did not recover the known miss")
    if development["summary"]["lost_baseline_path_hits"]:
        raise RuntimeError("three-history mechanism regressed a baseline truth proposal")
    if development["summary"]["new_false_h1_identity"]:
        raise RuntimeError("three-history mechanism introduced a false H1 identity")
    if any(development["summary"][key] for key in (
        "no_target_h1", "systematic_error_h1", "chimera_h1", "control_false_unique"
    )):
        raise RuntimeError("three-history development regressed artifact controls")
    rows = _confirmation_cells(t_contract)
    initial, expanded = _frontier_configs()
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4u_evidence_observability_confirmation",
        "status": "frozen_before_fresh_seed_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "genome by locus; factor cells are nested",
        "boundary": {
            "v21f4t_is_revealed_development_only": True,
            "v21f4t_reclassified": False,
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
            "initial_frontier": initial.__dict__,
            "expanded_frontier": expanded.__dict__,
            "histories_per_node": HISTORIES_PER_NODE,
            "artifact_presence": v21f4s._artifact_config().__dict__,
            "likelihood_ratio_floor": LIKELIHOOD_RATIO_FLOOR,
        },
        "evaluation": {
            "path_observable": "all truth-specific k-mer edges observed",
            "presence_observable": (
                "truth path passes frozen residual-block and artifact-aware evidence rule"
            ),
            "truth_labels_are_evaluation_only": True,
            "conditional_identity_denominator": "presence-observable emitted H1 calls only",
            "zero_h1_units_contribute_only_to_coverage": True,
            "presence_unobservable_h1_is_a_separate_false_selective_call": True,
        },
        "gates": {
            "minimum_path_observable_cells": 6,
            "minimum_presence_observable_cells": 4,
            "minimum_path_observable_proposal_recall": 0.90,
            "maximum_lost_baseline_path_hits": 0,
            "minimum_presence_observable_h1_coverage": 0.80,
            "minimum_presence_observable_h1_conditional_truth_in_component_set": 0.95,
            "maximum_presence_unobservable_h1": 0,
            "minimum_h1_bearing_units": 4,
            "maximum_no_target_h1": 0,
            "maximum_systematic_error_h1": 0,
            "maximum_chimera_h1": 0,
            "maximum_control_false_unique": 0,
            "maximum_unsaturated_expansions": 0,
            "maximum_saturated_nonexpansions": 0,
            "maximum_selected_beam_width": 768,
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
            "helixatlas_path/evidence_observability.py": sha256(Path("helixatlas_path/evidence_observability.py")),
            "helixatlas_path/artifact_presence.py": sha256(Path("helixatlas_path/artifact_presence.py")),
            "helixatlas_path/residual_blocks.py": sha256(Path("helixatlas_path/residual_blocks.py")),
            str(DEVELOPMENT): sha256(DEVELOPMENT),
            str(v21f4t.CONTRACT): sha256(v21f4t.CONTRACT),
            str(v21f4t.VALIDATION): sha256(v21f4t.VALIDATION),
            str(V21F4T_ATTRIBUTION): sha256(V21F4T_ATTRIBUTION),
        },
        "stopping_rule": (
            "any failed gate freezes V21f4u without threshold repair; pass authorizes "
            "only a separately frozen fresh-locus validation with corrected estimands"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run_confirmation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4u contract changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source changed: {path}")
    loci = v21f4q._load_loci(contract)
    rows = []
    baseline_rows = []
    for row in contract["cells"]:
        local, motif_bases = loci[row["locus_id"]]
        rows.append(_run_cell(row, local, motif_bases))
        baseline_rows.append(_run_cell(row, local, motif_bases, histories=0))
    baseline_by_id = {row["cell_id"]: row for row in baseline_rows}
    summary = _summarize(rows, baseline_by_id)
    gates = contract["gates"]
    checks = {
        "path_observable_cells": summary["path_observable_cells"] >= gates["minimum_path_observable_cells"],
        "presence_observable_cells": summary["presence_observable_cells"] >= gates["minimum_presence_observable_cells"],
        "path_observable_proposal_recall": summary["path_observable_proposal_recall"] >= gates["minimum_path_observable_proposal_recall"],
        "lost_baseline_path_hits": summary["lost_baseline_path_hits"] <= gates["maximum_lost_baseline_path_hits"],
        "presence_observable_h1_coverage": summary["presence_observable_h1_coverage"] >= gates["minimum_presence_observable_h1_coverage"],
        "presence_observable_h1_conditional_truth_in_component_set": summary["presence_observable_h1_conditional_truth_in_component_set"] >= gates["minimum_presence_observable_h1_conditional_truth_in_component_set"],
        "presence_unobservable_h1": summary["presence_unobservable_h1"] <= gates["maximum_presence_unobservable_h1"],
        "h1_bearing_units": summary["h1_bearing_units"] >= gates["minimum_h1_bearing_units"],
        "no_target_h1": summary["no_target_h1"] <= gates["maximum_no_target_h1"],
        "systematic_error_h1": summary["systematic_error_h1"] <= gates["maximum_systematic_error_h1"],
        "chimera_h1": summary["chimera_h1"] <= gates["maximum_chimera_h1"],
        "control_false_unique": summary["control_false_unique"] <= gates["maximum_control_false_unique"],
        "unsaturated_expansions": summary["unsaturated_expansions"] <= gates["maximum_unsaturated_expansions"],
        "saturated_nonexpansions": summary["saturated_nonexpansions"] <= gates["maximum_saturated_nonexpansions"],
        "selected_beam_width": summary["maximum_selected_beam_width"] <= gates["maximum_selected_beam_width"],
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
        "stage": "fresh_technical_seed_mechanism_confirmation",
        "contract_sha256": CONTRACT_SHA256,
        "passed": passed,
        "fresh_locus_validation_authorized": passed,
        "v21g_authorized": False,
        "v21f4t_reclassified": False,
        "reserved_heldout_opened": False,
        "summary": summary,
        "gates": checks,
        "cross_cutting": cross_cutting,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rows,
        "baseline_rows": baseline_rows,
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
