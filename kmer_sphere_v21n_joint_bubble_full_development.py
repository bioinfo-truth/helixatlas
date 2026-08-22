"""Freeze and run the V21n joint-bubble full development replay."""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from dataclasses import asdict
from itertools import pairwise
from pathlib import Path

import kmer_sphere_v21j3_full_development as v21j3
import kmer_sphere_v21j4_feasibility_cache as v21j4
import kmer_sphere_v21j5_suffix_oracle as v21j5
from helixatlas_path import (
    BubbleExtractionConfig,
    PairObservation,
    SphereBubbleExtractionResult,
    SphereEvidenceConfig,
    build_pair_independent_e0,
    build_resolution_equivalence,
    extract_sphere_bubble_evidence,
    infer_joint_bubble_explanations,
    merge_bubble_presence_opinions,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _truth
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f6g_long_path_calibration import _peak_rss_gib


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/114"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21n-joint-bubble-full-development-preregistration.md"
)
CONTRACT = Path("results/kmer_sphere_v21n_joint_bubble_full_development_contract.json")
RESULT = Path("results/kmer_sphere_v21n_joint_bubble_full_development.json")
V21J5_CONTRACT = v21j5.CONTRACT
V21J5_RESULT = v21j5.RESULT
V21M_RESULT = Path("results/kmer_sphere_v21m_real_e0_bubble_extraction.json")
V21M2_RESULT = Path("results/kmer_sphere_v21m2_audit_representation_repair.json")


def _digest(value: object) -> str:
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":"), default=str).encode()
    ).hexdigest()


def _path_state_digest(evidence, equivalence) -> str:
    return _digest(
        {
            "e0_membership": evidence.language.membership_sha256,
            "e0_state": evidence.language.state_sha256,
            "nodes": equivalence.nodes,
            "edges": equivalence.observed_edges,
            "transitions": equivalence.transitions,
            "factors": equivalence.factor_classes,
        }
    )


def _local_semantic(extraction: SphereBubbleExtractionResult) -> str:
    return _digest(
        {
            "events": extraction.events,
            "local_relations": extraction.local_relations,
            "abstained": extraction.abstained_factors,
        }
    )


def _renamed_pairs(pairs: list[PairObservation]) -> list[PairObservation]:
    return [
        PairObservation(f"renamed:{index}", row.r1, row.r2, row.q1, row.q2)
        for index, row in enumerate(pairs)
    ]


def _joint_for_factors(extraction, factor_ids):
    selected_events = tuple(
        row.sphere_event()
        for row in extraction.events
        if row.factor_id in factor_ids and row.joint_likelihood_eligible
    )
    event_ids = {row.event_id for row in selected_events}
    selected_relations = tuple(
        row.sphere_relation()
        for row in (*extraction.local_relations, *extraction.paired_relations)
        if set(row.event_ids) <= event_ids
    )
    return infer_joint_bubble_explanations(
        tuple(sorted(selected_events)), tuple(sorted(selected_relations))
    )


def prepare_contract() -> dict:
    baseline_contract = json.loads(V21J5_CONTRACT.read_text())
    baseline = json.loads(V21J5_RESULT.read_text())
    v21m = json.loads(V21M_RESULT.read_text())
    v21m2 = json.loads(V21M2_RESULT.read_text())
    if not baseline["passed"] or v21m["passed"] or not v21m2["passed"]:
        raise RuntimeError("V21j5/V21m/V21m2 boundary drift")
    extraction = BubbleExtractionConfig()
    payload = {
        "schema_version": 1,
        "experiment": "v21n_joint_bubble_full_development_replay",
        "issue": ISSUE,
        "status": "frozen_before_full_development_replay",
        "inference_class": "revealed_full_development_replay_not_qualification",
        "experimental_unit": "source genome",
        "nesting": baseline_contract["nesting"],
        "blocking": baseline_contract["blocking"],
        "within_cell_control": baseline_contract["within_cell_control"],
        "development_accessions": baseline_contract["development_accessions"],
        "reserved_heldout_accessions": baseline_contract[
            "reserved_heldout_accessions"
        ],
        "technical_seed": baseline_contract["technical_seed"],
        "geometries": baseline_contract["geometries"],
        "contexts": baseline_contract["contexts"],
        "sample_types": baseline_contract["sample_types"],
        "path_carrier": baseline_contract["path_carrier"],
        "extraction_config": asdict(extraction),
        "baseline": {
            "decision_sha256": baseline["summary"]["decision_sha256"],
            "narrow": baseline["summary"]["narrow"],
            "wide": baseline["summary"]["wide"],
            "recovered_arm_ids": sorted(
                f'{row["cell_id"]}:{row["arm"]}'
                for row in baseline["rows"]
                if row["recovered"]
            ),
            "row_count": baseline["row_count"],
        },
        "gates": {
            "maximum_no_target_h1_rate": 0.0,
            "maximum_chimera_h1_rate": 0.0,
            "maximum_compatible_factor_extraction_abstentions": 0,
            "maximum_resource_unresolved_arms": 0,
            "maximum_visited_filter_states": 200_000,
            "maximum_cell_runtime_seconds": 10.0,
            "maximum_peak_rss_gib": 2.0,
            "maximum_events_per_arm": extraction.maximum_events,
            "maximum_relations_per_arm": extraction.maximum_relations,
            "maximum_observation_states_per_arm": extraction.maximum_observation_states,
            "minimum_compound_passthrough_factors": 1,
            "maximum_wrong_exact_calls": 0,
            "maximum_source_reuse_violations": 0,
            "maximum_rank_pruning": 0,
            "maximum_reference_candidates": 0,
        },
        "source_artifact_sha256": {
            "helixatlas_path/bubble_presence.py": sha256(
                Path("helixatlas_path/bubble_presence.py")
            ),
            "helixatlas_path/sphere_bubble_extraction.py": sha256(
                Path("helixatlas_path/sphere_bubble_extraction.py")
            ),
            "helixatlas_path/sphere_joint_denoise.py": sha256(
                Path("helixatlas_path/sphere_joint_denoise.py")
            ),
            "kmer_sphere_v21n_joint_bubble_full_development.py": sha256(
                Path("kmer_sphere_v21n_joint_bubble_full_development.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(V21J5_CONTRACT): sha256(V21J5_CONTRACT),
            str(V21J5_RESULT): sha256(V21J5_RESULT),
            str(V21M_RESULT): sha256(V21M_RESULT),
            str(V21M2_RESULT): sha256(V21M2_RESULT),
            str(v21j3.v21i.V21B): sha256(v21j3.v21i.V21B),
            str(v21j3.f3.CONTRACT): sha256(v21j3.f3.CONTRACT),
        },
        "stopping_rule": (
            "run once and publish every failed gate without threshold, fixture, "
            "or algorithm repair; any anomaly stops for discussion"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"source drift: {name}")
    baseline = json.loads(V21J5_RESULT.read_text())
    config = SphereEvidenceConfig(**contract["path_carrier"])
    extraction_config = BubbleExtractionConfig(**contract["extraction_config"])
    cells, source, sequences, lookup = v21j3._development_cells(contract)
    rows = []
    path_rows = []
    build_audits = []
    for index, cell in enumerate(cells, 1):
        genome, locus = lookup[(cell["accession"], cell["locus_id"])]
        local, alternate, _ = _truth(genome, locus, sequences, source)
        truth = (
            alternate[config.path_start : config.path_end]
            if cell["sample_type"] == "two_strain"
            else None
        )
        build_started = time.perf_counter()
        evidence = build_pair_independent_e0(cell["pairs"], local, config)
        equivalence, build_audit = build_resolution_equivalence(evidence, local, config)
        build_seconds = time.perf_counter() - build_started
        build_audits.append({"cell_id": cell["cell_id"], **build_audit})
        state_before = _path_state_digest(evidence, equivalence)
        for arm, pairs in (
            ("correct", cell["pairs"]),
            ("broken", _broken_links(cell["pairs"])),
        ):
            arm_started = time.perf_counter()
            path_row = v21j3._run_arm(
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
            path_rows.append(path_row)
            extraction = extract_sphere_bubble_evidence(
                evidence, pairs, local, config, extraction_config
            )
            reversed_extraction = extract_sphere_bubble_evidence(
                evidence, list(reversed(pairs)), local, config, extraction_config
            )
            renamed_extraction = extract_sphere_bubble_evidence(
                evidence, _renamed_pairs(pairs), local, config, extraction_config
            )
            compatible_ids = tuple(
                sorted(
                    row.factor_id for row in equivalence.factor_classes if row.compatible
                )
            )
            joint = _joint_for_factors(extraction, set(compatible_ids))
            merge = merge_bubble_presence_opinions(
                compatible_ids, extraction, joint
            )
            state_after = _path_state_digest(evidence, equivalence)
            integrated = dict(path_row)
            integrated.update(
                {
                    "baseline_h1_emitted": path_row["h1_emitted"],
                    "baseline_recovered": path_row["recovered"],
                    "h1_emitted": merge.h1_emitted,
                    "recovered": bool(path_row["recovered"] and merge.h1_emitted),
                    "identity_status": (
                        "conditional_path_equivalence"
                        if merge.h1_emitted
                        else "abstain"
                        if merge.abstained_factor_ids
                        else "ambiguous"
                        if compatible_ids
                        else "h0"
                    ),
                    "presence_status": merge.presence_status,
                    "presence_retained_factor_count": len(
                        merge.retained_factor_ids
                    ),
                    "presence_suppressed_factor_count": len(
                        merge.suppressed_factor_ids
                    ),
                    "compound_passthrough_factor_count": len(
                        merge.compound_passthrough_factor_ids
                    ),
                    "biological_factor_count": len(merge.biological_factor_ids),
                    "presence_abstained_factor_count": len(
                        merge.abstained_factor_ids
                    ),
                    "extracted_event_count": len(extraction.events),
                    "extracted_local_relation_count": len(
                        extraction.local_relations
                    ),
                    "extracted_paired_relation_count": len(
                        extraction.paired_relations
                    ),
                    "extraction_abstained_factor_count": len(
                        extraction.abstained_factors
                    ),
                    "extraction_observation_states": extraction.audit[
                        "stored_observation_states"
                    ],
                    "extraction_input_order_invariant": (
                        extraction.semantic_sha256
                        == reversed_extraction.semantic_sha256
                    ),
                    "extraction_pair_label_invariant": (
                        extraction.semantic_sha256
                        == renamed_extraction.semantic_sha256
                    ),
                    "pair_independent_local_semantic_sha256": _local_semantic(
                        extraction
                    ),
                    "path_state_unchanged": state_before == state_after,
                    "presence_output_is_input_subset": merge.output_is_input_subset,
                    "presence_paths_created": merge.paths_created,
                    "presence_rank_pruning": merge.audit["rank_pruning_used"],
                    "presence_reference_candidates": merge.audit[
                        "reference_candidate_count"
                    ],
                    "pair_identity_used_for_event_proposal": extraction.audit[
                        "pair_identity_used_for_event_proposal"
                    ],
                    "resource_unresolved": (
                        path_row["resource_unresolved"]
                        or bool(merge.abstained_factor_ids)
                    ),
                    "elapsed_seconds": build_seconds
                    + time.perf_counter()
                    - arm_started,
                }
            )
            rows.append(integrated)
        correct_row, broken_row = rows[-2:]
        pair_independent_match = (
            correct_row["pair_independent_local_semantic_sha256"]
            == broken_row["pair_independent_local_semantic_sha256"]
        )
        correct_row["correct_broken_local_semantics_equal"] = pair_independent_match
        broken_row["correct_broken_local_semantics_equal"] = pair_independent_match
        print(f"V21n cell {index}/{len(cells)}", flush=True)

    path_digest = v21j4._digest(v21j4._decision_rows(path_rows))
    narrow = v21j3._geometry_summary(rows, "gapped_narrow", contract["contexts"])
    wide = v21j3._geometry_summary(rows, "gapped_wide", contract["contexts"])
    recovered_ids = sorted(
        f'{row["cell_id"]}:{row["arm"]}' for row in rows if row["recovered"]
    )
    baseline_recovered = set(contract["baseline"]["recovered_arm_ids"])
    summary = {
        "cells": len(cells),
        "rows": len(rows),
        "narrow": narrow,
        "wide": wide,
        "recovered_arm_ids": recovered_ids,
        "lost_baseline_recovered_arm_ids": sorted(
            baseline_recovered - set(recovered_ids)
        ),
        "new_recovered_arm_ids": sorted(set(recovered_ids) - baseline_recovered),
        "baseline_h1_arms": sum(row["baseline_h1_emitted"] for row in rows),
        "integrated_h1_arms": sum(row["h1_emitted"] for row in rows),
        "suppressed_presence_arms": sum(
            row["baseline_h1_emitted"] and not row["h1_emitted"] for row in rows
        ),
        "compound_passthrough_factors": sum(
            row["compound_passthrough_factor_count"] for row in rows
        ),
        "biological_factors": sum(row["biological_factor_count"] for row in rows),
        "suppressed_factors": sum(
            row["presence_suppressed_factor_count"] for row in rows
        ),
        "compatible_factor_extraction_abstentions": sum(
            row["presence_abstained_factor_count"] for row in rows
        ),
        "resource_unresolved_arms": sum(row["resource_unresolved"] for row in rows),
        "maximum_events_per_arm": max(row["extracted_event_count"] for row in rows),
        "maximum_relations_per_arm": max(
            row["extracted_local_relation_count"]
            + row["extracted_paired_relation_count"]
            for row in rows
        ),
        "maximum_observation_states_per_arm": max(
            row["extraction_observation_states"] for row in rows
        ),
        "maximum_visited_filter_states": max(
            row["visited_filter_states"] for row in rows
        ),
        "maximum_cell_runtime_seconds": max(row["elapsed_seconds"] for row in rows),
        "peak_rss_gib": _peak_rss_gib(),
        "source_reuse_violations": sum(
            row["source_reuse_violations"] for row in rows
        ),
        "wrong_exact_calls": sum(row["wrong_exact_call"] for row in rows),
        "rank_pruning": sum(
            row["rank_pruning_used"] + row["presence_rank_pruning"] for row in rows
        ),
        "reference_candidate_count": sum(
            row["reference_candidate_count"]
            + row["presence_reference_candidates"]
            for row in rows
        ),
        "path_decision_sha256": path_digest,
    }
    gates = contract["gates"]
    checks = {
        "path_decision_equivalence": path_digest
        == contract["baseline"]["decision_sha256"],
        "path_state_unchanged": all(row["path_state_unchanged"] for row in rows),
        "baseline_recovery_nonregression": not summary[
            "lost_baseline_recovered_arm_ids"
        ],
        "no_new_path_recovery": not summary["new_recovered_arm_ids"],
        "narrow_correct_recovery_nonregression": narrow["correct_recovery"]
        >= contract["baseline"]["narrow"]["correct_recovery"],
        "wide_correct_recovery_nonregression": wide["correct_recovery"]
        >= contract["baseline"]["wide"]["correct_recovery"],
        "narrow_pairing_delta_nonregression": narrow["delta"]
        >= contract["baseline"]["narrow"]["delta"],
        "wide_pairing_delta_nonregression": wide["delta"]
        >= contract["baseline"]["wide"]["delta"],
        "no_target_safety": max(
            narrow["no_target_h1_rate"], wide["no_target_h1_rate"]
        )
        <= gates["maximum_no_target_h1_rate"],
        "chimera_safety": max(narrow["chimera_h1_rate"], wide["chimera_h1_rate"])
        <= gates["maximum_chimera_h1_rate"],
        "v21m_false_controls_preserved": (
            not json.loads(V21M_RESULT.read_text())["passed"]
            and json.loads(V21M2_RESULT.read_text())["passed"]
        ),
        "compound_passthrough_exercised": summary["compound_passthrough_factors"]
        >= gates["minimum_compound_passthrough_factors"],
        "zero_compatible_factor_extraction_abstentions": summary[
            "compatible_factor_extraction_abstentions"
        ]
        <= gates["maximum_compatible_factor_extraction_abstentions"],
        "input_order_invariant": all(
            row["extraction_input_order_invariant"] for row in rows
        ),
        "pair_label_invariant": all(
            row["extraction_pair_label_invariant"] for row in rows
        ),
        "correct_broken_local_semantics_equal": all(
            row["correct_broken_local_semantics_equal"] for row in rows
        ),
        "pair_independent_event_proposal": not any(
            row["pair_identity_used_for_event_proposal"] for row in rows
        ),
        "all_presence_outputs_are_subsets": all(
            row["presence_output_is_input_subset"] for row in rows
        ),
        "no_paths_materialized": not any(
            row["paths_materialized"] or row["presence_paths_created"] for row in rows
        ),
        "no_resource_unresolved": summary["resource_unresolved_arms"]
        <= gates["maximum_resource_unresolved_arms"],
        "event_bound": summary["maximum_events_per_arm"]
        <= gates["maximum_events_per_arm"],
        "relation_bound": summary["maximum_relations_per_arm"]
        <= gates["maximum_relations_per_arm"],
        "observation_state_bound": summary["maximum_observation_states_per_arm"]
        <= gates["maximum_observation_states_per_arm"],
        "filter_state_bound": summary["maximum_visited_filter_states"]
        <= gates["maximum_visited_filter_states"],
        "runtime": summary["maximum_cell_runtime_seconds"]
        <= gates["maximum_cell_runtime_seconds"],
        "rss": summary["peak_rss_gib"] <= gates["maximum_peak_rss_gib"],
        "no_source_reuse": summary["source_reuse_violations"]
        <= gates["maximum_source_reuse_violations"],
        "no_wrong_exact_calls": summary["wrong_exact_calls"]
        <= gates["maximum_wrong_exact_calls"],
        "no_rank_pruning": summary["rank_pruning"]
        <= gates["maximum_rank_pruning"],
        "zero_reference_candidates": summary["reference_candidate_count"]
        <= gates["maximum_reference_candidates"],
        "reserved_heldout_sealed": not any(
            row["accession"] in set(contract["reserved_heldout_accessions"])
            for row in rows
        ),
        "complete_panel_shape": len(cells) == 72 and len(rows) == 144,
    }
    passed = all(checks.values())
    return {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "status": "full_development_replay_complete",
        "inference_class": contract["inference_class"],
        "contract_sha256": sha256(CONTRACT),
        "passed": passed,
        "checks": checks,
        "summary": summary,
        "rows": rows,
        "build_audits": build_audits,
        "reserved_heldout_opened": False,
        "decision": (
            "authorize_new_genome_disjoint_qualification_design"
            if passed
            else "stop_automatic_issue_chain_and_discuss_anomaly"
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
