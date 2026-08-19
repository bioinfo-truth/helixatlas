"""Run the V21i pair-independent E0 development replay."""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import time
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path

import kmer_sphere_v21f3_pair_constraints as f3
from helixatlas_path import (
    SphereEvidenceConfig,
    build_pair_independent_e0,
    contract_e0_with_paired_links,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _load_panel, _truth
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f6g_long_path_calibration import _peak_rss_gib

CONTRACT = Path("results/kmer_sphere_v21i_pair_independent_development_contract.json")
RESULT = Path("results/kmer_sphere_v21i_pair_independent_development.json")
V21B = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21H_CONTRACT = Path("results/kmer_sphere_v21h_plugin_merge_audit_contract.json")
PILOT = Path("results/kmer_sphere_v21i_symbolic_path_automaton_pilot.json")


def _macro_rate(rows: list[dict], field: str) -> float:
    grouped: dict[str, list[bool]] = defaultdict(list)
    for row in rows:
        grouped[row["accession"]].append(bool(row[field]))
    if not grouped:
        return 0.0
    return float(
        sum(sum(values) / len(values) for values in grouped.values()) / len(grouped)
    )


def prepare_contract() -> dict:
    previous = json.loads(V21H_CONTRACT.read_text())
    config = SphereEvidenceConfig()
    payload = {
        "schema_version": 1,
        "experiment": "v21i_pair_independent_e0_development_replay",
        "issue": "https://github.com/bioinfo-truth/helixatlas/issues/107",
        "status": "recorded_after_exploratory_wiring_before_reproducible_replay",
        "inference_class": "development_not_outcome_blind_not_heldout",
        "outcome_visibility": {
            "architecture_pilot_seen": True,
            "one_full_development_wiring_pass_seen": True,
            "parameter_grid_searched": False,
            "independent_confirmation_claimed": False,
        },
        "experimental_unit": "source genome",
        "nesting": "locus/context, geometry, sample type, and arm are nested within genome",
        "within_cell_control": "correct versus deterministic half-rotation of complete R2 records",
        "blocking": ["source genome", "context", "library geometry", "sample type"],
        "technical_seed": previous["locked_slice"]["technical_seed"],
        "development_accessions": previous["development_accessions"],
        "reserved_heldout_accessions": previous["reserved_heldout_accessions"],
        "geometries": previous["locked_slice"]["geometries"],
        "contexts": previous["locked_slice"]["contexts"],
        "sample_types": previous["locked_slice"]["sample_types"],
        "path_carrier": asdict(config),
        "caller": {
            "e0_input": "ungrouped R1 plus orientation-normalized R2 read multiset",
            "local_presence": "all read-replicated non-major edges must coexist on one E0 path",
            "denoise": "edge support counts distinct reads, never repeated traversal within one read",
            "paired_selection": "only event-bearing fragments with two replicated supported segments",
            "paired_role": "one same-snapshot symbolic intersection opinion; never path creation",
            "major_context_role": "declared H0 scaffold used only to identify non-major local edges",
            "concrete_path_output": "disabled during inference",
            "exact_identity_output": "disabled in this development replay",
        },
        "gates": {
            "minimum_wide_pairing_gain": 0.05,
            "minimum_narrow_pairing_gain": 0.05,
            "minimum_context_pairing_delta": 0.0,
            "maximum_no_target_h1_rate": 0.02,
            "maximum_chimera_h1_rate": 0.02,
            "maximum_wrong_exact_calls": 0,
            "maximum_resource_unresolved_arms": 0,
            "maximum_source_reuse_violations": 0,
            "maximum_rank_pruning": 0,
            "maximum_reference_candidates": 0,
            "maximum_cell_runtime_seconds": 10.0,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifact_sha256": {
            "helixatlas_path/sphere_automaton.py": sha256(
                Path("helixatlas_path/sphere_automaton.py")
            ),
            "helixatlas_path/sphere_evidence.py": sha256(
                Path("helixatlas_path/sphere_evidence.py")
            ),
            str(V21B): sha256(V21B),
            str(f3.CONTRACT): sha256(f3.CONTRACT),
            "kmer_sphere_v21f3_pair_constraints.py": sha256(
                Path("kmer_sphere_v21f3_pair_constraints.py")
            ),
            str(PILOT): sha256(PILOT),
        },
        "caller_input_excludes": [
            "truth_sequence",
            "sample_type",
            "source_strain_label",
            "fragment_origin",
            "reference_candidate_sequences",
            "reserved_heldout_genomes",
        ],
        "stopping_rule": (
            "publish every failed gate without changing thresholds; this replay can "
            "complete the development contract but cannot establish heldout performance"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _run_arm(
    cell: dict,
    evidence,
    pairs,
    truth: str | None,
    arm: str,
    config: SphereEvidenceConfig,
    e0_build_seconds: float,
) -> dict:
    started = time.perf_counter()
    contraction = contract_e0_with_paired_links(
        evidence,
        pairs,
        cell["insert_mean"],
        cell["insert_sd"],
        config,
    )
    compatibility = contraction.audit["compatibility"]
    local_compatibility = evidence.audit["compatibility"]
    local_h1 = bool(
        evidence.replicated_specific_edges and local_compatibility["compatible"] is True
    )
    paired_informative = bool(contraction.constraints)
    truth_after_e0 = evidence.language.accepts_sequence(truth) if truth else None
    truth_after_pair = contraction.language.accepts_sequence(truth) if truth else None
    recovered = bool(
        truth
        and local_h1
        and paired_informative
        and compatibility["compatible"] is True
        and truth_after_pair
    )
    source_ids = [
        source_id
        for constraint in contraction.constraints
        for source_id in constraint.source_ids
    ]
    return {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "locus_id": cell["locus_id"],
        "context": cell["context"],
        "geometry": cell["geometry"],
        "sample_type": cell["sample_type"],
        "arm": arm,
        "pair_count": len(pairs),
        "base_graph_states": evidence.base_language.state_count,
        "base_graph_edges": evidence.base_language.edge_count,
        "bridge_walk_count": evidence.audit["maximum_factor_bridge_walks"],
        "bridge_status": evidence.audit["bridge"]["status"],
        "replicated_specific_edge_count": len(evidence.replicated_specific_edges),
        "local_factor_count": len(evidence.factors),
        "e0_alternative_count": len(evidence.language.alternatives),
        "e0_membership_sha256": evidence.language.membership_sha256,
        "e0_state_sha256": evidence.language.state_sha256,
        "e0_status": evidence.audit["status"],
        "e0_truth_accepted": truth_after_e0,
        "local_h1": local_h1,
        "paired_constraint_count": len(contraction.constraints),
        "pair_witness_width": contraction.audit["pair_witness_width"],
        "candidate_pair_witnesses": compatibility["candidate_pair_witnesses"],
        "tested_pair_witnesses": compatibility["tested_pair_witnesses"],
        "paired_output_alternative_count": len(contraction.language.alternatives),
        "paired_informative": paired_informative,
        "paired_opinion_status": contraction.audit["opinion_status"],
        "paired_compatible": compatibility["compatible"],
        "truth_after_pair": truth_after_pair,
        "recovered": recovered,
        "h1_emitted": local_h1,
        "identity_status": "conditional_path_equivalence" if local_h1 else "h0",
        "exact_sequence_emitted": False,
        "wrong_exact_call": False,
        "output_is_input_subset": contraction.merge.output_is_input_subset,
        "graph_state_count_unchanged": (
            contraction.merge.graph_state_count_before
            == contraction.merge.graph_state_count_after
        ),
        "paths_materialized": contraction.merge.paths_materialized,
        "visited_filter_states": compatibility["visited_filter_states"],
        "peak_frontier_states": compatibility["peak_frontier_states"],
        "resource_unresolved": bool(
            local_compatibility["compatible"] is None
            or compatibility["compatible"] is None
        ),
        "source_reuse_violations": len(source_ids) - len(set(source_ids)),
        "rank_pruning_used": False,
        "reference_candidate_count": 0,
        "elapsed_seconds": e0_build_seconds + time.perf_counter() - started,
    }


def _geometry_summary(rows: list[dict], geometry: str, contexts: list[str]) -> dict:
    selected = [row for row in rows if row["geometry"] == geometry]
    correct = [
        row
        for row in selected
        if row["arm"] == "correct" and row["sample_type"] == "two_strain"
    ]
    broken = [
        row
        for row in selected
        if row["arm"] == "broken" and row["sample_type"] == "two_strain"
    ]
    no_target = [
        row
        for row in selected
        if row["arm"] == "correct" and row["sample_type"] == "no_target"
    ]
    chimera = [
        row
        for row in selected
        if row["arm"] == "broken" and row["sample_type"] == "no_target"
    ]
    context_rows = {}
    for context in contexts:
        left = [row for row in correct if row["context"] == context]
        right = [row for row in broken if row["context"] == context]
        correct_rate = _macro_rate(left, "recovered")
        broken_rate = _macro_rate(right, "recovered")
        context_rows[context] = {
            "correct_recovery": correct_rate,
            "broken_recovery": broken_rate,
            "delta": correct_rate - broken_rate,
        }
    correct_rate = _macro_rate(correct, "recovered")
    broken_rate = _macro_rate(broken, "recovered")
    observable_correct = [row for row in correct if row["e0_truth_accepted"]]
    observable_broken = [row for row in broken if row["e0_truth_accepted"]]
    return {
        "correct_recovery": correct_rate,
        "broken_recovery": broken_rate,
        "delta": correct_rate - broken_rate,
        "contexts": context_rows,
        "e0_truth_observable_cells": len(observable_correct),
        "observable_correct_recovery": _macro_rate(observable_correct, "recovered"),
        "observable_broken_recovery": _macro_rate(observable_broken, "recovered"),
        "no_target_h1_rate": _macro_rate(no_target, "h1_emitted"),
        "chimera_h1_rate": _macro_rate(chimera, "h1_emitted"),
        "resource_unresolved_arms": sum(row["resource_unresolved"] for row in selected),
        "status_counts": dict(
            sorted(Counter(row["paired_opinion_status"] for row in selected).items())
        ),
    }


def run(contract_path: Path = CONTRACT) -> dict:
    contract = json.loads(contract_path.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"recorded source drift: {name}")
    pilot = json.loads(PILOT.read_text())
    if pilot["status"] != "pilot_pass":
        raise RuntimeError("V21i architecture pilot is not passing")

    config = SphereEvidenceConfig(**contract["path_carrier"])
    source = json.loads(V21B.read_text())
    panel, sequences = _load_panel(source)
    reserved = set(contract["reserved_heldout_accessions"])
    if any(genome["accession"] in reserved for genome in panel):
        raise RuntimeError("reserved heldout genome entered V21i development panel")
    lookup = {
        (genome["accession"], locus["locus_id"]): (genome, locus)
        for genome in panel
        for locus in genome["loci"]
    }
    generator_contract = copy.deepcopy(json.loads(f3.CONTRACT.read_text()))
    generator_contract["strata"]["long_pair_geometry_identifiable"][
        "technical_seeds"
    ] = [contract["technical_seed"]]
    cells = [
        cell
        for cell in f3._long_cells(generator_contract, source)
        if cell["geometry"] in set(contract["geometries"])
    ]

    rows = []
    e0_audits = []
    for index, cell in enumerate(cells, 1):
        genome, locus = lookup[(cell["accession"], cell["locus_id"])]
        local, alternate, _ = _truth(genome, locus, sequences, source)
        truth = (
            alternate[config.path_start : config.path_end]
            if cell["sample_type"] == "two_strain"
            else None
        )
        started = time.perf_counter()
        evidence = build_pair_independent_e0(cell["pairs"], local, config)
        e0_seconds = time.perf_counter() - started
        broken_pairs = _broken_links(cell["pairs"])
        broken_e0 = build_pair_independent_e0(broken_pairs, local, config)
        reversed_e0 = build_pair_independent_e0(
            list(reversed(cell["pairs"])), local, config
        )
        e0_audits.append(
            {
                "cell_id": cell["cell_id"],
                "correct_broken_membership_match": (
                    evidence.language.membership_sha256
                    == broken_e0.language.membership_sha256
                ),
                "correct_broken_state_match": (
                    evidence.language.state_sha256 == broken_e0.language.state_sha256
                ),
                "read_order_membership_match": (
                    evidence.language.membership_sha256
                    == reversed_e0.language.membership_sha256
                ),
                "read_order_state_match": (
                    evidence.language.state_sha256 == reversed_e0.language.state_sha256
                ),
            }
        )
        rows.append(
            _run_arm(
                cell,
                evidence,
                cell["pairs"],
                truth,
                "correct",
                config,
                e0_seconds,
            )
        )
        rows.append(
            _run_arm(
                cell,
                evidence,
                broken_pairs,
                truth,
                "broken",
                config,
                e0_seconds,
            )
        )
        print(f"V21i cell {index}/{len(cells)}", flush=True)

    contexts = contract["contexts"]
    narrow = _geometry_summary(rows, "gapped_narrow", contexts)
    wide = _geometry_summary(rows, "gapped_wide", contexts)
    positive = [row for row in rows if row["sample_type"] == "two_strain"]
    summary = {
        "cells": len(cells),
        "rows": len(rows),
        "narrow": narrow,
        "wide": wide,
        "positive_e0_truth_accepted_arms": sum(
            row["e0_truth_accepted"] is True for row in positive
        ),
        "positive_e0_truth_absent_arms": sum(
            row["e0_truth_accepted"] is False for row in positive
        ),
        "e0_status_counts": dict(
            sorted(
                Counter(
                    row["e0_status"] for row in rows if row["arm"] == "correct"
                ).items()
            )
        ),
        "pair_independent_hashes": all(
            row["correct_broken_membership_match"] and row["correct_broken_state_match"]
            for row in e0_audits
        ),
        "read_order_invariant": all(
            row["read_order_membership_match"] and row["read_order_state_match"]
            for row in e0_audits
        ),
        "resource_unresolved_arms": sum(row["resource_unresolved"] for row in rows),
        "source_reuse_violations": sum(row["source_reuse_violations"] for row in rows),
        "wrong_exact_calls": sum(row["wrong_exact_call"] for row in rows),
        "rank_pruning": sum(row["rank_pruning_used"] for row in rows),
        "reference_candidate_count": sum(
            row["reference_candidate_count"] for row in rows
        ),
        "maximum_cell_runtime_seconds": max(row["elapsed_seconds"] for row in rows),
        "peak_rss_gib": _peak_rss_gib(),
        "maximum_visited_filter_states": max(
            row["visited_filter_states"] for row in rows
        ),
        "maximum_peak_frontier_states": max(
            row["peak_frontier_states"] for row in rows
        ),
        "maximum_base_graph_states": max(row["base_graph_states"] for row in rows),
        "maximum_base_graph_edges": max(row["base_graph_edges"] for row in rows),
        "maximum_bridge_walks": max(row["bridge_walk_count"] for row in rows),
        "maximum_paired_constraints": max(
            row["paired_constraint_count"] for row in rows
        ),
        "maximum_local_factors": max(row["local_factor_count"] for row in rows),
        "maximum_e0_alternatives": max(row["e0_alternative_count"] for row in rows),
        "maximum_candidate_pair_witnesses": max(
            row["candidate_pair_witnesses"] for row in rows
        ),
        "maximum_paired_output_alternatives": max(
            row["paired_output_alternative_count"] for row in rows
        ),
    }
    gates = contract["gates"]
    checks = {
        "architecture_pilot": pilot["status"] == "pilot_pass",
        "pair_independent_e0_hash": summary["pair_independent_hashes"],
        "read_order_invariant": summary["read_order_invariant"],
        "merged_outputs_are_subsets": all(
            row["output_is_input_subset"] for row in rows
        ),
        "constraints_do_not_expand_graph": all(
            row["graph_state_count_unchanged"] for row in rows
        ),
        "no_paths_materialized": not any(row["paths_materialized"] for row in rows),
        "wide_pairing_gain": wide["delta"] >= gates["minimum_wide_pairing_gain"],
        "wide_context_nonregression": min(
            row["delta"] for row in wide["contexts"].values()
        )
        >= gates["minimum_context_pairing_delta"],
        "narrow_pairing_gain": narrow["delta"] >= gates["minimum_narrow_pairing_gain"],
        "narrow_context_nonregression": min(
            row["delta"] for row in narrow["contexts"].values()
        )
        >= gates["minimum_context_pairing_delta"],
        "no_target_safety": max(narrow["no_target_h1_rate"], wide["no_target_h1_rate"])
        <= gates["maximum_no_target_h1_rate"],
        "chimera_safety": max(narrow["chimera_h1_rate"], wide["chimera_h1_rate"])
        <= gates["maximum_chimera_h1_rate"],
        "no_wrong_exact_calls": summary["wrong_exact_calls"]
        <= gates["maximum_wrong_exact_calls"],
        "no_resource_unresolved": summary["resource_unresolved_arms"]
        <= gates["maximum_resource_unresolved_arms"],
        "no_source_reuse": summary["source_reuse_violations"]
        <= gates["maximum_source_reuse_violations"],
        "no_rank_pruning": summary["rank_pruning"] <= gates["maximum_rank_pruning"],
        "zero_reference_candidates": summary["reference_candidate_count"]
        <= gates["maximum_reference_candidates"],
        "runtime": summary["maximum_cell_runtime_seconds"]
        <= gates["maximum_cell_runtime_seconds"],
        "rss": summary["peak_rss_gib"] < gates["maximum_peak_rss_gib"],
        "reserved_heldout_sealed": not any(
            row["accession"] in reserved for row in rows
        ),
    }
    semantic_rows = [
        {key: value for key, value in row.items() if key != "elapsed_seconds"}
        for row in rows
    ]
    return {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "issue": contract["issue"],
        "status": "completed_development_replay",
        "inference_class": contract["inference_class"],
        "contract_sha256": sha256(contract_path),
        "passed": all(checks.values()),
        "checks": checks,
        "summary": summary,
        "row_count": len(rows),
        "semantic_rows_sha256": hashlib.sha256(
            json.dumps(semantic_rows, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
        "rows": rows,
        "reserved_heldout_opened": False,
        "decision": (
            "development_contract_passed_design_new_disjoint_requalification"
            if all(checks.values())
            else "retain_v19_and_publish_v21i_failure"
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    if args.prepare_contract:
        payload = prepare_contract()
    else:
        payload = run()
        RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
