"""Freeze and run the V21j3 complete development replay."""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import kmer_sphere_v21f3_pair_constraints as f3
import kmer_sphere_v21i_pair_independent_development as v21i
from helixatlas_path import (
    SphereEvidenceConfig,
    build_pair_independent_e0,
    build_resolution_equivalence,
    late_bound_accepts_sequence,
    refine_resolution_with_paired_links,
    resolution_accepts_sequence,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _load_panel, _truth
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f6g_long_path_calibration import _peak_rss_gib

CONTRACT = Path("results/kmer_sphere_v21j3_full_development_contract.json")
RESULT = Path("results/kmer_sphere_v21j3_full_development.json")
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21j3-full-development-preregistration.md"
)
V21I3_CONTRACT = Path(
    "results/kmer_sphere_v21i3_factor_scoped_consensus_contract.json"
)
V21I3_RESULT = Path(
    "results/kmer_sphere_v21i3_factor_scoped_consensus_development.json"
)
V21J2_CONTRACT = Path("results/kmer_sphere_v21j2_symbolic_factor_contract.json")
V21J2_RESULT = Path("results/kmer_sphere_v21j2_symbolic_factor_development.json")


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
    baseline_contract = json.loads(V21I3_CONTRACT.read_text())
    baseline = json.loads(V21I3_RESULT.read_text())
    mechanism = json.loads(V21J2_RESULT.read_text())
    if not baseline["passed"] or not mechanism["passed"]:
        raise RuntimeError("V21i3/V21j2 qualification boundary drift")
    gates = baseline_contract["gates"]
    payload = {
        "schema_version": 1,
        "experiment": "v21j3_resolution_first_full_development_replay",
        "issue": "https://github.com/bioinfo-truth/helixatlas/issues/107",
        "status": "frozen_after_v21j2_mechanism_pass_before_full_replay",
        "inference_class": "complete_revealed_development_replay_not_heldout",
        "outcome_visibility": {
            "v21i3_full_development_seen": True,
            "v21j2_targeted_mechanism_seen": True,
            "v21j3_full_development_seen": False,
            "parameter_grid_searched": False,
            "independent_confirmation_claimed": False,
        },
        "experimental_unit": "source genome",
        "nesting": baseline_contract["nesting"],
        "within_cell_control": baseline_contract["within_cell_control"],
        "blocking": baseline_contract["blocking"],
        "technical_seed": baseline_contract["technical_seed"],
        "development_accessions": baseline_contract["development_accessions"],
        "reserved_heldout_accessions": baseline_contract[
            "reserved_heldout_accessions"
        ],
        "geometries": baseline_contract["geometries"],
        "contexts": baseline_contract["contexts"],
        "sample_types": baseline_contract["sample_types"],
        "path_carrier": baseline_contract["path_carrier"],
        "caller": {
            "e0": "pair-independent relative-position cross k-mer DAG",
            "local_factor": "streaming symbolic sphere-edge satisfaction bit mask",
            "transition": "bounded 8-21-edge unresolved carrier; interior non-evidential",
            "paired_role": "late-bound independent pathlet-fragment partition opinion",
            "merge": "one common refinement returning a subset of E0",
            "paired_consensus": "at least two and at least 80 percent",
            "complete_path_materialization": False,
            "exact_identity_output": False,
        },
        "gates": {
            "minimum_e0_truth_observable_cells": 25,
            "minimum_narrow_correct_recovery": gates[
                "minimum_narrow_correct_recovery"
            ],
            "minimum_wide_correct_recovery": gates[
                "minimum_wide_correct_recovery"
            ],
            "minimum_narrow_pairing_delta": gates[
                "minimum_narrow_pairing_delta"
            ],
            "minimum_wide_pairing_delta": gates["minimum_wide_pairing_delta"],
            "minimum_context_pairing_delta": gates[
                "minimum_context_pairing_delta"
            ],
            "minimum_observable_correct_recovery": 1.0,
            "maximum_no_target_h1_rate": gates["maximum_no_target_h1_rate"],
            "maximum_chimera_h1_rate": gates["maximum_chimera_h1_rate"],
            "maximum_resource_unresolved_arms": 0,
            "maximum_source_reuse_violations": 0,
            "maximum_wrong_exact_calls": 0,
            "maximum_rank_pruning": 0,
            "maximum_reference_candidates": 0,
            "maximum_stored_state_count": 47_152,
            "maximum_visited_filter_states": 200_000,
            "maximum_cell_runtime_seconds": 10.0,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifact_sha256": {
            "helixatlas_path/resolution_equivalence.py": sha256(
                Path("helixatlas_path/resolution_equivalence.py")
            ),
            "helixatlas_path/sphere_evidence.py": sha256(
                Path("helixatlas_path/sphere_evidence.py")
            ),
            "helixatlas_path/sphere_automaton.py": sha256(
                Path("helixatlas_path/sphere_automaton.py")
            ),
            "kmer_sphere_v21j3_full_development.py": sha256(
                Path("kmer_sphere_v21j3_full_development.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(V21I3_CONTRACT): sha256(V21I3_CONTRACT),
            str(V21I3_RESULT): sha256(V21I3_RESULT),
            str(V21J2_CONTRACT): sha256(V21J2_CONTRACT),
            str(V21J2_RESULT): sha256(V21J2_RESULT),
            str(v21i.V21B): sha256(v21i.V21B),
            str(f3.CONTRACT): sha256(f3.CONTRACT),
        },
        "caller_input_excludes": baseline_contract["caller_input_excludes"],
        "stopping_rule": (
            "publish every failed gate without changing the algorithm, panel, "
            "thresholds, or exclusions; reserved heldout accessions remain sealed"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _development_cells(contract: dict) -> tuple[list[dict], dict, dict, dict]:
    source = json.loads(v21i.V21B.read_text())
    panel, sequences = _load_panel(source)
    reserved = set(contract["reserved_heldout_accessions"])
    if any(genome["accession"] in reserved for genome in panel):
        raise RuntimeError("reserved heldout genome entered V21j3 panel")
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
    return cells, source, sequences, lookup


def _run_arm(
    cell: dict,
    equivalence,
    evidence,
    pairs,
    truth: str | None,
    arm: str,
    config: SphereEvidenceConfig,
    build_seconds: float,
    build_audit: dict,
) -> dict:
    started = time.perf_counter()
    result = refine_resolution_with_paired_links(
        equivalence,
        evidence,
        pairs,
        cell["insert_mean"],
        cell["insert_sd"],
        config,
    )
    local_h1 = any(row.compatible for row in equivalence.factor_classes)
    truth_e0 = resolution_accepts_sequence(equivalence, truth) if truth else None
    truth_after_pair = late_bound_accepts_sequence(result, truth) if truth else None
    source_ids = [opinion.constraint_id for opinion in result.opinions]
    return {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "locus_id": cell["locus_id"],
        "context": cell["context"],
        "geometry": cell["geometry"],
        "sample_type": cell["sample_type"],
        "arm": arm,
        "pair_count": len(pairs),
        "lifted_node_count": len(equivalence.nodes),
        "observed_edge_count": len(equivalence.observed_edges),
        "observed_block_count": len(equivalence.blocks),
        "transition_class_count": len(equivalence.transitions),
        "transition_path_multiplicity": sum(
            row.path_multiplicity for row in equivalence.transitions
        ),
        "stored_state_count": equivalence.stored_state_count,
        "local_factor_count": len(equivalence.factor_classes),
        "compatible_factor_count": sum(
            row.compatible for row in equivalence.factor_classes
        ),
        "local_h1": local_h1,
        "e0_truth_accepted": truth_e0,
        "pair_opinion_count": len(result.opinions),
        "opinions_with_members": result.audit["opinions_with_members"],
        "paired_output_factor_count": len(result.output_factor_ids),
        "paired_informative": bool(result.opinions),
        "paired_status": result.audit["status"],
        "truth_after_pair": truth_after_pair,
        "recovered": bool(truth and truth_e0 and truth_after_pair),
        "h1_emitted": local_h1,
        "identity_status": "conditional_path_equivalence" if local_h1 else "h0",
        "exact_sequence_emitted": False,
        "wrong_exact_call": False,
        "output_is_input_subset": result.output_is_input_subset,
        "carrier_changed_by_pair_plugin": result.audit[
            "carrier_changed_by_pair_plugin"
        ],
        "paths_materialized": result.paths_materialized,
        "visited_local_filter_states": build_audit[
            "visited_local_filter_states"
        ],
        "peak_local_frontier_states": build_audit[
            "peak_local_frontier_states"
        ],
        "visited_filter_states": result.audit["visited_filter_states"],
        "peak_path_frontier_states": result.audit[
            "peak_path_frontier_states"
        ],
        "peak_requirement_frontier_maps": result.audit[
            "peak_requirement_frontier_maps"
        ],
        "compatibility_cache_hits": result.audit["compatibility_cache_hits"],
        "compatibility_cache_misses": result.audit["compatibility_cache_misses"],
        "suffix_cache_hits": result.audit["suffix_cache_hits"],
        "suffix_cache_misses": result.audit["suffix_cache_misses"],
        "resource_unresolved": result.audit["status"] == "resource_unresolved",
        "source_reuse_violations": len(source_ids) - len(set(source_ids)),
        "rank_pruning_used": False,
        "reference_candidate_count": 0,
        "elapsed_seconds": build_seconds + time.perf_counter() - started,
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
        "observable_correct_recovery": _macro_rate(
            observable_correct, "recovered"
        ),
        "observable_broken_recovery": _macro_rate(
            observable_broken, "recovered"
        ),
        "no_target_h1_rate": _macro_rate(no_target, "h1_emitted"),
        "chimera_h1_rate": _macro_rate(chimera, "h1_emitted"),
        "resource_unresolved_arms": sum(
            row["resource_unresolved"] for row in selected
        ),
        "status_counts": dict(
            sorted(Counter(row["paired_status"] for row in selected).items())
        ),
    }


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"recorded source drift: {name}")
    config = SphereEvidenceConfig(**contract["path_carrier"])
    cells, source, sequences, lookup = _development_cells(contract)
    rows = []
    build_audits = []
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
        equivalence, build_audit = build_resolution_equivalence(
            evidence, local, config
        )
        build_seconds = time.perf_counter() - started
        build_audits.append({"cell_id": cell["cell_id"], **build_audit})
        for arm, pairs in (
            ("correct", cell["pairs"]),
            ("broken", _broken_links(cell["pairs"])),
        ):
            rows.append(
                _run_arm(
                    cell,
                    equivalence,
                    evidence,
                    pairs,
                    truth,
                    arm,
                    config,
                    build_seconds,
                    build_audit,
                )
            )
        print(f"V21j3 cell {index}/{len(cells)}", flush=True)

    narrow = _geometry_summary(rows, "gapped_narrow", contract["contexts"])
    wide = _geometry_summary(rows, "gapped_wide", contract["contexts"])
    positive = [row for row in rows if row["sample_type"] == "two_strain"]
    correct_positive = [row for row in positive if row["arm"] == "correct"]
    summary = {
        "cells": len(cells),
        "rows": len(rows),
        "narrow": narrow,
        "wide": wide,
        "e0_truth_observable_cells": sum(
            row["e0_truth_accepted"] is True for row in correct_positive
        ),
        "positive_e0_truth_accepted_arms": sum(
            row["e0_truth_accepted"] is True for row in positive
        ),
        "positive_e0_truth_absent_arms": sum(
            row["e0_truth_accepted"] is False for row in positive
        ),
        "resource_unresolved_arms": sum(row["resource_unresolved"] for row in rows),
        "source_reuse_violations": sum(
            row["source_reuse_violations"] for row in rows
        ),
        "wrong_exact_calls": sum(row["wrong_exact_call"] for row in rows),
        "rank_pruning": sum(row["rank_pruning_used"] for row in rows),
        "reference_candidate_count": sum(
            row["reference_candidate_count"] for row in rows
        ),
        "maximum_cell_runtime_seconds": max(row["elapsed_seconds"] for row in rows),
        "peak_rss_gib": _peak_rss_gib(),
        "maximum_stored_state_count": max(row["stored_state_count"] for row in rows),
        "maximum_lifted_nodes": max(row["lifted_node_count"] for row in rows),
        "maximum_observed_edges": max(row["observed_edge_count"] for row in rows),
        "maximum_transition_classes": max(
            row["transition_class_count"] for row in rows
        ),
        "maximum_observed_blocks": max(row["observed_block_count"] for row in rows),
        "maximum_visited_local_filter_states": max(
            row["visited_local_filter_states"] for row in rows
        ),
        "maximum_peak_local_frontier_states": max(
            row["peak_local_frontier_states"] for row in rows
        ),
        "maximum_visited_filter_states": max(
            row["visited_filter_states"] for row in rows
        ),
        "maximum_peak_path_frontier_states": max(
            row["peak_path_frontier_states"] for row in rows
        ),
        "maximum_peak_requirement_frontier_maps": max(
            row["peak_requirement_frontier_maps"] for row in rows
        ),
        "maximum_compatibility_cache_hits": max(
            row["compatibility_cache_hits"] for row in rows
        ),
        "total_compatibility_cache_hits": sum(
            row["compatibility_cache_hits"] for row in rows
        ),
        "total_compatibility_cache_misses": sum(
            row["compatibility_cache_misses"] for row in rows
        ),
        "maximum_suffix_cache_hits": max(row["suffix_cache_hits"] for row in rows),
        "total_suffix_cache_hits": sum(row["suffix_cache_hits"] for row in rows),
        "total_suffix_cache_misses": sum(
            row["suffix_cache_misses"] for row in rows
        ),
        "maximum_pair_opinions": max(row["pair_opinion_count"] for row in rows),
        "maximum_local_factors": max(row["local_factor_count"] for row in rows),
    }
    gates = contract["gates"]
    checks = {
        "e0_observability": summary["e0_truth_observable_cells"]
        >= gates["minimum_e0_truth_observable_cells"],
        "narrow_correct_recovery": narrow["correct_recovery"]
        >= gates["minimum_narrow_correct_recovery"],
        "wide_correct_recovery": wide["correct_recovery"]
        >= gates["minimum_wide_correct_recovery"],
        "narrow_pairing_delta": narrow["delta"]
        >= gates["minimum_narrow_pairing_delta"],
        "wide_pairing_delta": wide["delta"]
        >= gates["minimum_wide_pairing_delta"],
        "context_nonregression": min(
            row["delta"]
            for geometry in (narrow, wide)
            for row in geometry["contexts"].values()
        )
        >= gates["minimum_context_pairing_delta"],
        "observable_correct_recovery": min(
            narrow["observable_correct_recovery"],
            wide["observable_correct_recovery"],
        )
        >= gates["minimum_observable_correct_recovery"],
        "no_target_safety": max(
            narrow["no_target_h1_rate"], wide["no_target_h1_rate"]
        )
        <= gates["maximum_no_target_h1_rate"],
        "chimera_safety": max(narrow["chimera_h1_rate"], wide["chimera_h1_rate"])
        <= gates["maximum_chimera_h1_rate"],
        "no_resource_unresolved": summary["resource_unresolved_arms"]
        <= gates["maximum_resource_unresolved_arms"],
        "no_source_reuse": summary["source_reuse_violations"]
        <= gates["maximum_source_reuse_violations"],
        "no_wrong_exact_calls": summary["wrong_exact_calls"]
        <= gates["maximum_wrong_exact_calls"],
        "no_rank_pruning": summary["rank_pruning"]
        <= gates["maximum_rank_pruning"],
        "zero_reference_candidates": summary["reference_candidate_count"]
        <= gates["maximum_reference_candidates"],
        "all_outputs_are_subsets": all(row["output_is_input_subset"] for row in rows),
        "pair_plugins_do_not_change_carrier": not any(
            row["carrier_changed_by_pair_plugin"] for row in rows
        ),
        "no_paths_materialized": not any(row["paths_materialized"] for row in rows),
        "stored_state_bound": summary["maximum_stored_state_count"]
        <= gates["maximum_stored_state_count"],
        "filter_state_bound": summary["maximum_visited_filter_states"]
        <= gates["maximum_visited_filter_states"],
        "runtime": summary["maximum_cell_runtime_seconds"]
        <= gates["maximum_cell_runtime_seconds"],
        "rss": summary["peak_rss_gib"] < gates["maximum_peak_rss_gib"],
        "reserved_heldout_sealed": not any(
            row["accession"] in set(contract["reserved_heldout_accessions"])
            for row in rows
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
        "status": "completed_full_development_replay",
        "inference_class": contract["inference_class"],
        "contract_sha256": sha256(CONTRACT),
        "passed": all(checks.values()),
        "checks": checks,
        "summary": summary,
        "row_count": len(rows),
        "semantic_rows_sha256": hashlib.sha256(
            json.dumps(semantic_rows, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
        "rows": rows,
        "build_audits": build_audits,
        "reserved_heldout_opened": False,
        "decision": (
            "advance_resolution_first_to_genome_disjoint_qualification"
            if all(checks.values())
            else "retain_v21i3_and_publish_v21j3_boundary"
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    payload = prepare_contract() if args.prepare_contract else run()
    if not args.prepare_contract:
        RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
