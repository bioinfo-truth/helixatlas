"""Run the frozen V21j resolution-first, late-bound paired-link audit."""

from __future__ import annotations

import argparse
import copy
import json
import time
from dataclasses import asdict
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

CONTRACT = Path("results/kmer_sphere_v21j_resolution_late_binding_contract.json")
RESULT = Path("results/kmer_sphere_v21j_resolution_late_binding_development.json")
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21j-resolution-late-binding-preregistration.md"
)

POSITIVE_TARGETS = {
    ("GCF_019249765.2", "donor_segment", "gapped_wide"),
    ("GCF_032450655.1", "tandem_repeat", "gapped_narrow"),
    ("GCF_051861795.1", "substitution", "gapped_wide"),
}
ARTIFACT_TARGET = ("GCF_949820605.1", "substitution", "gapped_narrow")
RESOURCE_UNITS = {
    ("GCF_026015265.1", "tandem_repeat", "gapped_narrow"),
    ("GCF_009493705.1", "tandem_repeat", "gapped_wide"),
    ("GCF_032450655.1", "tandem_repeat", "gapped_wide"),
    ("GCF_051861795.1", "tandem_repeat", "gapped_wide"),
}
NO_TARGET_MATCHES = POSITIVE_TARGETS | {ARTIFACT_TARGET}


def prepare_contract() -> dict:
    baseline_contract = json.loads(v21i.CONTRACT.read_text())
    baseline_result = json.loads(
        Path("results/kmer_sphere_v21i5_factor_scoped_bridge_development.json").read_text()
    )
    if baseline_result["passed"]:
        raise RuntimeError("V21i5 resource-failure boundary drift")
    config = SphereEvidenceConfig(**baseline_contract["path_carrier"])
    payload = {
        "schema_version": 1,
        "experiment": "v21j_resolution_first_late_bound_paired_link_audit",
        "issue": "https://github.com/bioinfo-truth/helixatlas/issues/107",
        "status": "frozen_after_implementation_fixtures_before_targeted_outcome",
        "inference_class": "revealed_mechanism_audit_not_heldout",
        "experimental_unit": "source genome",
        "outcome_visibility": {
            "v21i4_v21i6_outcomes_seen": True,
            "target_cells_mechanism_selected": True,
            "v21j_fixture_outcomes_seen": True,
            "v21j_targeted_panel_seen": False,
            "parameter_grid_searched": False,
            "independent_confirmation_claimed": False,
        },
        "path_carrier": asdict(config),
        "positive_targets": sorted(POSITIVE_TARGETS),
        "artifact_target": ARTIFACT_TARGET,
        "resource_units": sorted(RESOURCE_UNITS),
        "no_target_matches": sorted(NO_TARGET_MATCHES),
        "representation": {
            "state": "relative_position_cross_kmer",
            "local_resolution": "maximal_nonbranching_observed_blocks",
            "unresolved_transition": "endpoint_distance_and_path_multiplicity",
            "pair_timing": "late_bound_after_pair_independent_E0",
            "pair_output": "independent_partition_opinion",
            "merge": "common_refinement_subset_of_E0",
            "complete_path_materialization": False,
        },
        "gates": {
            "minimum_positive_truth_e0": 3,
            "minimum_positive_correct_truth_after_pair": 3,
            "maximum_artifact_truth_e0": 0,
            "maximum_no_target_h1": 0,
            "maximum_resource_unresolved_arms": 0,
            "maximum_broken_minus_correct_recovery": 0,
            "maximum_stored_state_count": 47_152,
            "maximum_arm_runtime_seconds": 10.0,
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
            "kmer_sphere_v21j_resolution_late_binding.py": sha256(
                Path("kmer_sphere_v21j_resolution_late_binding.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(v21i.CONTRACT): sha256(v21i.CONTRACT),
            str(f3.CONTRACT): sha256(f3.CONTRACT),
        },
        "caller_input_excludes": baseline_contract["caller_input_excludes"],
        "stopping_rule": (
            "publish the fixed targeted panel once without changing thresholds, "
            "targets, resource units, or gates"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _selected_cells(contract: dict) -> tuple[list[dict], dict, dict, dict]:
    source = json.loads(v21i.V21B.read_text())
    panel, sequences = _load_panel(source)
    lookup = {
        (genome["accession"], locus["locus_id"]): (genome, locus)
        for genome in panel
        for locus in genome["loci"]
    }
    generator_contract = copy.deepcopy(json.loads(f3.CONTRACT.read_text()))
    # The seed is owned by the V21i contract, not SphereEvidenceConfig.
    generator_contract["strata"]["long_pair_geometry_identifiable"][
        "technical_seeds"
    ] = [json.loads(v21i.CONTRACT.read_text())["technical_seed"]]
    all_cells = f3._long_cells(generator_contract, source)
    selected = []
    for cell in all_cells:
        key = (cell["accession"], cell["context"], cell["geometry"])
        if cell["sample_type"] == "two_strain" and key in (
            POSITIVE_TARGETS | {ARTIFACT_TARGET} | RESOURCE_UNITS
        ):
            selected.append(cell)
        elif cell["sample_type"] == "no_target" and key in NO_TARGET_MATCHES:
            selected.append(cell)
    return selected, source, sequences, lookup


def _run_arm(
    cell: dict,
    equivalence,
    evidence,
    pairs,
    truth: str | None,
    arm: str,
    config: SphereEvidenceConfig,
    build_seconds: float,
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
    return {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "locus_id": cell["locus_id"],
        "context": cell["context"],
        "geometry": cell["geometry"],
        "sample_type": cell["sample_type"],
        "arm": arm,
        "target_role": (
            "matched_no_target"
            if cell["sample_type"] == "no_target"
            else "positive"
            if (cell["accession"], cell["context"], cell["geometry"])
            in POSITIVE_TARGETS
            else "artifact"
            if (cell["accession"], cell["context"], cell["geometry"])
            == ARTIFACT_TARGET
            else "resource"
        ),
        "pair_count": len(pairs),
        "lifted_node_count": len(equivalence.nodes),
        "observed_edge_count": len(equivalence.observed_edges),
        "observed_block_count": len(equivalence.blocks),
        "transition_class_count": len(equivalence.transitions),
        "stored_state_count": equivalence.stored_state_count,
        "local_factor_count": len(equivalence.factor_classes),
        "compatible_factor_count": sum(
            row.compatible for row in equivalence.factor_classes
        ),
        "local_h1": local_h1,
        "truth_e0": truth_e0,
        "pair_opinion_count": len(result.opinions),
        "opinions_with_members": result.audit["opinions_with_members"],
        "output_factor_count": len(result.output_factor_ids),
        "truth_after_pair": truth_after_pair,
        "recovered": bool(truth and truth_e0 and truth_after_pair),
        "output_is_input_subset": result.output_is_input_subset,
        "carrier_changed_by_pair_plugin": result.audit[
            "carrier_changed_by_pair_plugin"
        ],
        "paths_materialized": result.paths_materialized,
        "resource_unresolved": result.audit["status"] == "resource_unresolved",
        "elapsed_seconds": build_seconds + time.perf_counter() - started,
    }


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"recorded source drift: {name}")
    config = SphereEvidenceConfig(**contract["path_carrier"])
    cells, source, sequences, lookup = _selected_cells(contract)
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
        equivalence, audit = build_resolution_equivalence(evidence, local, config)
        build_seconds = time.perf_counter() - started
        build_audits.append({"cell_id": cell["cell_id"], **audit})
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
                )
            )
        print(f"V21j cell {index}/{len(cells)}", flush=True)

    positive = [row for row in rows if row["target_role"] == "positive"]
    artifact = [row for row in rows if row["target_role"] == "artifact"]
    no_target = [row for row in rows if row["target_role"] == "matched_no_target"]
    resource = [row for row in rows if row["target_role"] == "resource"]
    positive_correct = [row for row in positive if row["arm"] == "correct"]
    positive_broken = [row for row in positive if row["arm"] == "broken"]
    summary = {
        "cell_count": len(cells),
        "arm_count": len(rows),
        "positive_truth_e0": sum(row["truth_e0"] is True for row in positive_correct),
        "positive_correct_truth_after_pair": sum(
            row["truth_after_pair"] is True for row in positive_correct
        ),
        "positive_broken_truth_after_pair": sum(
            row["truth_after_pair"] is True for row in positive_broken
        ),
        "artifact_truth_e0": sum(row["truth_e0"] is True for row in artifact),
        "no_target_h1": sum(row["local_h1"] for row in no_target),
        "resource_unresolved_arms": sum(
            row["resource_unresolved"] for row in resource
        ),
        "maximum_stored_state_count": max(row["stored_state_count"] for row in rows),
        "maximum_transition_classes": max(
            row["transition_class_count"] for row in rows
        ),
        "maximum_observed_blocks": max(row["observed_block_count"] for row in rows),
        "maximum_arm_runtime_seconds": max(row["elapsed_seconds"] for row in rows),
    }
    gates = contract["gates"]
    checks = {
        "positive_truth_e0": summary["positive_truth_e0"]
        >= gates["minimum_positive_truth_e0"],
        "positive_correct_truth_after_pair": summary[
            "positive_correct_truth_after_pair"
        ]
        >= gates["minimum_positive_correct_truth_after_pair"],
        "artifact_excluded": summary["artifact_truth_e0"]
        <= gates["maximum_artifact_truth_e0"],
        "no_target_safety": summary["no_target_h1"]
        <= gates["maximum_no_target_h1"],
        "resource_failures_resolved": summary["resource_unresolved_arms"]
        <= gates["maximum_resource_unresolved_arms"],
        "correct_not_worse_than_broken": summary[
            "positive_broken_truth_after_pair"
        ]
        - summary["positive_correct_truth_after_pair"]
        <= gates["maximum_broken_minus_correct_recovery"],
        "stored_state_bound": summary["maximum_stored_state_count"]
        <= gates["maximum_stored_state_count"],
        "runtime": summary["maximum_arm_runtime_seconds"]
        <= gates["maximum_arm_runtime_seconds"],
        "all_outputs_are_subsets": all(row["output_is_input_subset"] for row in rows),
        "pair_plugins_do_not_change_carrier": not any(
            row["carrier_changed_by_pair_plugin"] for row in rows
        ),
        "no_paths_materialized": not any(row["paths_materialized"] for row in rows),
    }
    return {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "issue": contract["issue"],
        "status": "completed_revealed_mechanism_audit",
        "inference_class": contract["inference_class"],
        "contract_sha256": sha256(CONTRACT),
        "passed": all(checks.values()),
        "checks": checks,
        "summary": summary,
        "rows": rows,
        "build_audits": build_audits,
        "reserved_heldout_opened": False,
        "decision": (
            "advance_resolution_first_late_binding_to_full_development_replay"
            if all(checks.values())
            else "retain_v21i3_and_publish_v21j_boundary"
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
