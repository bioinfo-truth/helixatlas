"""Freeze and run the V21o observed path-cover mechanism study."""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from dataclasses import asdict, replace
from itertools import pairwise
from pathlib import Path

import kmer_sphere_v21j3_full_development as v21j3
import kmer_sphere_v21j5_suffix_oracle as v21j5
import kmer_sphere_v21m_real_e0_bubble_extraction as v21m
from helixatlas_path import (
    BubbleExtractionConfig,
    ObservedFactorPathlet,
    PairObservation,
    SphereEvidenceConfig,
    build_observed_factor_cover_classes,
    build_pair_independent_e0,
    build_resolution_equivalence,
    compile_observed_factor_cover_class,
    extract_sphere_bubble_evidence,
    infer_joint_bubble_explanations,
    joint_inputs_from_extraction,
)
from helixatlas_path.sphere_automaton import sequence_to_kmer_walk
from helixatlas_path.sphere_bubble_extraction import (
    _linear_factor_walk,
    _occurrences,
    _read_rows,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _truth
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f6g_long_path_calibration import _peak_rss_gib
from pilot import reverse_complement


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/115"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21o-observed-path-cover-preregistration.md"
)
CONTRACT = Path("results/kmer_sphere_v21o_observed_path_cover_contract.json")
RESULT = Path("results/kmer_sphere_v21o_observed_path_cover.json")

TARGETS = {
    "donor_narrow_gcf009": (
        "GCF_009493705.1:GCF_009493705.1_donor_segment:"
        "gapped_narrow:two_strain:2026081917"
    ),
    "donor_narrow_gcf051": (
        "GCF_051861795.1:GCF_051861795.1_donor_segment:"
        "gapped_narrow:two_strain:2026081917"
    ),
    "substitution_narrow_gcf009": (
        "GCF_009493705.1:GCF_009493705.1_substitution:"
        "gapped_narrow:two_strain:2026081917"
    ),
    "substitution_wide_gcf949": (
        "GCF_949820605.1:GCF_949820605.1_substitution:"
        "gapped_wide:two_strain:2026081917"
    ),
}
BOUNDARY = (
    "GCF_026015265.1:GCF_026015265.1_tandem_repeat:"
    "gapped_narrow:two_strain:2026081917"
)
EXPECTED_FACTOR_EDGES = {
    "donor_narrow_gcf009": [70],
    "donor_narrow_gcf051": [70],
    "substitution_narrow_gcf009": [50],
    "substitution_wide_gcf949": [50],
}


def _digest(value: object) -> str:
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":"), default=str).encode()
    ).hexdigest()


def _renamed_pairs(pairs: list[PairObservation]) -> list[PairObservation]:
    return [
        PairObservation(f"renamed:{index}", row.r1, row.r2, row.q1, row.q2)
        for index, row in enumerate(pairs)
    ]


def _local_semantic(extraction) -> str:
    return _digest(
        {
            "events": extraction.events,
            "local_relations": extraction.local_relations,
            "abstained": extraction.abstained_factors,
            "cover_status": extraction.audit["factor_cover_status_counts"],
            "stored_pathlet_states": extraction.audit["stored_pathlet_states"],
        }
    )


def _selected_cells(contract: dict):
    cells, source, sequences, lookup = v21j3._development_cells(contract)
    wanted = {**{cell_id: label for label, cell_id in TARGETS.items()}, BOUNDARY: "boundary"}
    selected = {}
    for cell in cells:
        label = wanted.get(cell["cell_id"])
        if label is None:
            continue
        genome, locus = lookup[(cell["accession"], cell["locus_id"])]
        major, _alternate, truth = _truth(genome, locus, sequences, source)
        selected[label] = (cell, major, truth)
    if set(selected) != {*TARGETS, "boundary"}:
        raise RuntimeError("frozen V21o target missing")
    return selected


def _drop_midpoint_observers(pairs, factor, kmer):
    walk = _linear_factor_walk(factor.edges)
    if walk is None:
        raise ValueError("gap control requires a linear factor")
    midpoint = tuple(pairwise(walk))[len(factor.edges) // 2]
    retained = []
    for pair in pairs:
        oriented = (pair.r1, reverse_complement(pair.r2))
        if any(
            midpoint in set(pairwise(sequence_to_kmer_walk(sequence, kmer)))
            for sequence in oriented
        ):
            continue
        retained.append(pair)
    return retained, midpoint


def prepare_contract() -> dict:
    baseline = json.loads(v21j5.RESULT.read_text())
    v21n = json.loads(
        Path("results/kmer_sphere_v21n_joint_bubble_full_development.json").read_text()
    )
    if not baseline["passed"] or v21n["passed"]:
        raise RuntimeError("V21j5/V21n boundary drift")
    config = BubbleExtractionConfig(
        maximum_events=64,
        maximum_relations=128,
        maximum_observation_states=512,
    )
    payload = {
        "schema_version": 1,
        "experiment": "v21o_observed_path_cover",
        "issue": ISSUE,
        "status": "frozen_before_targeted_outcomes",
        "pre_outcome_audit_repair": {
            "original_freeze_commit": "ef0908c",
            "failure": "ObservedFactorPathlet JSON serialization",
            "target_outcomes_reached": False,
            "algorithm_or_gate_changed": False,
        },
        "inference_class": "revealed_targeted_mechanism_study_not_qualification",
        "experimental_unit": "frozen local E0 factor component",
        "nested_observations": ["unique oriented reads", "factor edges"],
        "blocking": ["biological context", "fragment geometry"],
        "target_cells": TARGETS,
        "nonlinear_boundary_cell": BOUNDARY,
        "expected_factor_edge_counts": EXPECTED_FACTOR_EDGES,
        "path_carrier": json.loads(v21j5.CONTRACT.read_text())["path_carrier"],
        "extraction_config": asdict(config),
        "gates": {
            "minimum_positive_components": 4,
            "minimum_distinct_read_support_per_edge": 2,
            "maximum_complete_spanning_reads": 0,
            "maximum_positive_cover_extraction_abstentions": 0,
            "maximum_stored_pathlet_states": 256,
            "maximum_case_seconds": 10.0,
            "maximum_peak_rss_gib": 2.0,
            "maximum_paths_materialized": 0,
            "maximum_rank_pruning": 0,
            "maximum_reference_candidates": 0,
        },
        "source_artifact_sha256": {
            "helixatlas_path/sphere_bubble_extraction.py": sha256(
                Path("helixatlas_path/sphere_bubble_extraction.py")
            ),
            "helixatlas_path/resolution_equivalence.py": sha256(
                Path("helixatlas_path/resolution_equivalence.py")
            ),
            "kmer_sphere_v21o_observed_path_cover.py": sha256(
                Path("kmer_sphere_v21o_observed_path_cover.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(v21j5.CONTRACT): sha256(v21j5.CONTRACT),
            str(v21j5.RESULT): sha256(v21j5.RESULT),
            "results/kmer_sphere_v21n_joint_bubble_full_development.json": sha256(
                Path("results/kmer_sphere_v21n_joint_bubble_full_development.json")
            ),
            str(v21m.CONTRACT): sha256(v21m.CONTRACT),
            str(v21m.RESULT): sha256(v21m.RESULT),
        },
        "stopping_rule": (
            "run once and publish every failed gate; any algorithm, resource, "
            "or scientific anomaly stops for discussion"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run() -> dict:
    frozen = json.loads(CONTRACT.read_text())
    for name, expected in frozen["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"source drift: {name}")
    sphere_config = SphereEvidenceConfig(**frozen["path_carrier"])
    extraction_config = BubbleExtractionConfig(**frozen["extraction_config"])
    selected = _selected_cells(json.loads(v21j5.CONTRACT.read_text()))
    rows = []
    gap_row = None
    for label in TARGETS:
        cell, major, _truth_path = selected[label]
        started = time.perf_counter()
        evidence = build_pair_independent_e0(cell["pairs"], major, sphere_config)
        equivalence, _build_audit = build_resolution_equivalence(
            evidence, major, sphere_config
        )
        covers, cover_audit = build_observed_factor_cover_classes(
            evidence,
            cell["pairs"],
            major,
            sphere_config,
            extraction_config,
            equivalence,
        )
        extraction = extract_sphere_bubble_evidence(
            evidence,
            cell["pairs"],
            major,
            sphere_config,
            extraction_config,
            equivalence,
        )
        reversed_result = extract_sphere_bubble_evidence(
            evidence,
            list(reversed(cell["pairs"])),
            major,
            sphere_config,
            extraction_config,
            equivalence,
        )
        renamed_result = extract_sphere_bubble_evidence(
            evidence,
            _renamed_pairs(cell["pairs"]),
            major,
            sphere_config,
            extraction_config,
            equivalence,
        )
        duplicate_result = extract_sphere_bubble_evidence(
            evidence,
            [*cell["pairs"], replace(cell["pairs"][0], pair_id="exact-duplicate")],
            major,
            sphere_config,
            extraction_config,
            equivalence,
        )
        broken_result = extract_sphere_bubble_evidence(
            evidence,
            _broken_links(cell["pairs"]),
            major,
            sphere_config,
            extraction_config,
            equivalence,
        )
        reads, _fragments, _audit = _read_rows(
            cell["pairs"],
            major,
            sphere_config.kmer,
            extraction_config,
        )
        complete_spanning = sum(
            bool(_occurrences(walk, read.walk))
            for factor in evidence.factors
            if (walk := _linear_factor_walk(factor.edges)) is not None
            for read in reads
        )
        rows.append(
            {
                "case": label,
                "cell_id": cell["cell_id"],
                "factor_edge_counts": [len(row.edges) for row in evidence.factors],
                "cover_statuses": [row.status for row in covers],
                "minimum_edge_read_support": min(
                    support
                    for row in covers
                    for cover in row.complete_alternatives
                    for support in cover.edge_read_support
                ),
                "complete_spanning_read_count": complete_spanning,
                "event_count": len(extraction.events),
                "abstained_factors": [asdict(row) for row in extraction.abstained_factors],
                "stored_pathlet_states": cover_audit["stored_pathlet_states"],
                "input_order_invariant": (
                    _local_semantic(extraction) == _local_semantic(reversed_result)
                ),
                "pair_label_invariant": (
                    _local_semantic(extraction) == _local_semantic(renamed_result)
                ),
                "exact_duplicate_invariant": (
                    _local_semantic(extraction) == _local_semantic(duplicate_result)
                ),
                "correct_broken_local_invariant": (
                    _local_semantic(extraction) == _local_semantic(broken_result)
                ),
                "pair_identity_used": cover_audit["pair_identity_used"],
                "paths_materialized": cover_audit["paths_materialized"],
                "rank_pruning_used": cover_audit["rank_pruning_used"],
                "reference_candidate_count": cover_audit["reference_candidate_count"],
                "elapsed_seconds": time.perf_counter() - started,
            }
        )
        if gap_row is None:
            dropped, midpoint = _drop_midpoint_observers(
                cell["pairs"], evidence.factors[0], sphere_config.kmer
            )
            gap_covers, _gap_audit = build_observed_factor_cover_classes(
                evidence,
                dropped,
                major,
                sphere_config,
                extraction_config,
                equivalence,
            )
            gap_extraction = extract_sphere_bubble_evidence(
                evidence,
                dropped,
                major,
                sphere_config,
                extraction_config,
                equivalence,
            )
            gap_row = {
                "source_case": label,
                "removed_pair_count": len(cell["pairs"]) - len(dropped),
                "midpoint_edge_sha256": _digest(midpoint),
                "cover_statuses": [row.status for row in gap_covers],
                "event_count": len(gap_extraction.events),
                "abstention_reasons": [
                    row.reason for row in gap_extraction.abstained_factors
                ],
            }

    boundary_cell, boundary_major, _truth_path = selected["boundary"]
    boundary_evidence = build_pair_independent_e0(
        boundary_cell["pairs"], boundary_major, sphere_config
    )
    boundary_equivalence, _audit = build_resolution_equivalence(
        boundary_evidence, boundary_major, sphere_config
    )
    boundary_covers, boundary_audit = build_observed_factor_cover_classes(
        boundary_evidence,
        boundary_cell["pairs"],
        boundary_major,
        sphere_config,
        extraction_config,
        boundary_equivalence,
    )
    conflict = compile_observed_factor_cover_class(
        "synthetic-coordinate-conflict",
        3,
        tuple(
            ObservedFactorPathlet(
                f"source:{coordinate}:{replicate}", 0, 3, 0, coordinate
            )
            for coordinate in (100, 120)
            for replicate in range(2)
        ),
    )

    v21m_contract, v21m_cells = v21m._target_cells()
    error_sphere_config = SphereEvidenceConfig(**v21m_contract["path_carrier"])
    error_rows = []
    for label in ("klebsiella_false", "salmonella_false"):
        cell, major, _truth_path = v21m_cells[label]
        evidence = build_pair_independent_e0(
            cell["pairs"], major, error_sphere_config
        )
        equivalence, _audit = build_resolution_equivalence(
            evidence, major, error_sphere_config
        )
        extraction = extract_sphere_bubble_evidence(
            evidence,
            cell["pairs"],
            major,
            error_sphere_config,
            extraction_config,
            equivalence,
        )
        events, relations = joint_inputs_from_extraction(extraction)
        joint = infer_joint_bubble_explanations(events, relations)
        error_rows.append(
            {
                "case": label,
                "event_opinions": [row.opinion for row in joint.event_opinions],
                "presence_supported_relation_ids": list(
                    joint.presence_supported_relation_ids
                ),
                "abstained_factors": [asdict(row) for row in extraction.abstained_factors],
            }
        )

    gates = frozen["gates"]
    checks = {
        "exact_positive_factor_edges": all(
            row["factor_edge_counts"] == frozen["expected_factor_edge_counts"][row["case"]]
            for row in rows
        ),
        "positive_unique_complete_covers": all(
            set(row["cover_statuses"]) == {"unique_complete_cover"} for row in rows
        ),
        "positive_minimum_edge_support": all(
            row["minimum_edge_read_support"]
            >= gates["minimum_distinct_read_support_per_edge"]
            for row in rows
        ),
        "zero_complete_spanning_reads": all(
            row["complete_spanning_read_count"]
            <= gates["maximum_complete_spanning_reads"]
            for row in rows
        ),
        "positive_extraction_without_abstention": all(
            row["event_count"] == len(row["factor_edge_counts"])
            and not row["abstained_factors"]
            for row in rows
        ),
        "deleted_midpoint_is_incomplete": (
            gap_row is not None
            and gap_row["removed_pair_count"] > 0
            and set(gap_row["cover_statuses"]) == {"incomplete_local_cover"}
            and gap_row["event_count"] == 0
            and set(gap_row["abstention_reasons"])
            == {"incomplete_local_pathlet_cover"}
        ),
        "coordinate_conflict_preserves_two_covers": (
            conflict.status == "multiple_complete_covers"
            and len(conflict.complete_alternatives) == 2
        ),
        "nonlinear_boundary_preserved": (
            set(row.status for row in boundary_covers)
            == {"nonlinear_multi_explanation"}
            and not boundary_audit["paths_materialized"]
        ),
        "input_order_invariant": all(row["input_order_invariant"] for row in rows),
        "pair_label_invariant": all(row["pair_label_invariant"] for row in rows),
        "exact_duplicate_invariant": all(row["exact_duplicate_invariant"] for row in rows),
        "correct_broken_local_invariant": all(
            row["correct_broken_local_invariant"] for row in rows
        ),
        "error_controls_unresolved_without_presence": all(
            set(row["event_opinions"]) == {"unresolved"}
            and not row["presence_supported_relation_ids"]
            and not row["abstained_factors"]
            for row in error_rows
        ),
        "pair_independent_local_cover": all(not row["pair_identity_used"] for row in rows),
        "pathlet_state_bound": max(row["stored_pathlet_states"] for row in rows)
        <= gates["maximum_stored_pathlet_states"],
        "runtime_bound": max(row["elapsed_seconds"] for row in rows)
        <= gates["maximum_case_seconds"],
        "rss_bound": _peak_rss_gib() <= gates["maximum_peak_rss_gib"],
        "no_paths_materialized": all(not row["paths_materialized"] for row in rows),
        "no_rank_pruning": all(not row["rank_pruning_used"] for row in rows),
        "zero_reference_candidates": all(
            row["reference_candidate_count"] == 0 for row in rows
        ),
    }
    passed = all(checks.values())
    result = {
        "schema_version": 1,
        "experiment": frozen["experiment"],
        "issue": frozen["issue"],
        "inference_class": frozen["inference_class"],
        "status": "targeted_path_cover_study_complete",
        "passed": passed,
        "decision": (
            "authorize_full_development_integration_design"
            if passed
            else "stop_and_discuss_algorithm_resource_or_scientific_anomaly"
        ),
        "checks": checks,
        "rows": rows,
        "gap_control": gap_row,
        "coordinate_conflict_control": asdict(conflict),
        "nonlinear_boundary": {
            "cell_id": boundary_cell["cell_id"],
            "cover_classes": [asdict(row) for row in boundary_covers],
        },
        "error_controls": error_rows,
        "summary": {
            "positive_component_count": len(rows),
            "positive_complete_cover_count": sum(
                status == "unique_complete_cover"
                for row in rows
                for status in row["cover_statuses"]
            ),
            "positive_complete_spanning_read_count": sum(
                row["complete_spanning_read_count"] for row in rows
            ),
            "maximum_stored_pathlet_states": max(
                row["stored_pathlet_states"] for row in rows
            ),
            "maximum_case_seconds": max(row["elapsed_seconds"] for row in rows),
            "peak_rss_gib": _peak_rss_gib(),
        },
        "contract_sha256": sha256(CONTRACT),
    }
    RESULT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    payload = prepare_contract() if args.prepare_contract else run()
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
