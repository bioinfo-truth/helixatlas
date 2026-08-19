"""Freeze and run the V21m real-E0 bubble extraction audit."""

from __future__ import annotations

import argparse
import copy
import json
import resource
import time
from dataclasses import asdict, replace
from itertools import pairwise
from pathlib import Path

import kmer_sphere_v21f3_pair_constraints as f3
import kmer_sphere_v21k_genome_disjoint_qualification as v21k
from helixatlas_path import (
    BubbleExtractionConfig,
    PairObservation,
    SphereEvidenceConfig,
    build_extracted_bubble_relations,
    build_pair_independent_e0,
    extract_sphere_bubble_evidence,
    infer_joint_bubble_explanations,
    joint_inputs_from_extraction,
)
from helixatlas_path.sphere_automaton import sequence_to_kmer_walk
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _truth


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/112"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21m-real-e0-bubble-extraction-preregistration.md"
)
CONTRACT = Path("results/kmer_sphere_v21m_real_e0_bubble_extraction_contract.json")
RESULT = Path("results/kmer_sphere_v21m_real_e0_bubble_extraction.json")
V21K_ATTRIBUTION = Path("results/kmer_sphere_v21k_failure_attribution.json")

TARGETS = {
    "klebsiella_false": (
        "GCF_000240185.1:GCF_000240185.1_substitution:"
        "gapped_wide:no_target:2026081920"
    ),
    "salmonella_false": (
        "GCF_000006945.2:GCF_000006945.2_tandem_repeat:"
        "gapped_wide:no_target:2026081920"
    ),
    "staphylococcus_positive_component": (
        "GCF_000013425.1:GCF_000013425.1_substitution:"
        "gapped_narrow:two_strain:2026081920"
    ),
}


def _source_context():
    contract = json.loads(v21k.CONTRACT.read_text())
    source = json.loads(v21k.SOURCE_CONTRACT.read_text())
    generator = copy.deepcopy(json.loads(f3.CONTRACT.read_text()))
    generator["strata"]["long_pair_geometry_identifiable"]["technical_seeds"] = [
        contract["technical_seed"]
    ]
    panel, sequences = v21k.v21j3._load_panel(source)
    lookup = {
        (genome["accession"], locus["locus_id"]): (genome, locus)
        for genome in panel
        for locus in genome["loci"]
    }
    return contract, source, generator, sequences, lookup


def _target_cells():
    contract, source, generator, sequences, lookup = _source_context()
    selected = {}
    target_by_id = {cell_id: label for label, cell_id in TARGETS.items()}
    for cell in f3._long_cells(generator, source):
        label = target_by_id.get(cell["cell_id"])
        if label is None:
            continue
        genome, locus = lookup[(cell["accession"], cell["locus_id"])]
        major, _alternate, truth_path = _truth(genome, locus, sequences, source)
        selected[label] = (cell, major, truth_path)
        if len(selected) == len(TARGETS):
            break
    if set(selected) != set(TARGETS):
        raise RuntimeError("frozen V21m cell missing")
    return contract, selected


def _semantic_extract(e0, pairs, major, sphere_config, extraction_config):
    return extract_sphere_bubble_evidence(
        e0, pairs, major, sphere_config, extraction_config
    )


def _renamed_pairs(pairs: list[PairObservation]) -> list[PairObservation]:
    return [
        PairObservation(f"renamed:{index}", row.r1, row.r2, row.q1, row.q2)
        for index, row in enumerate(pairs)
    ]


def _provenance_break(events):
    return tuple(
        replace(
            event,
            supporting_read_ids=tuple(
                f"broken:{event_index}:{read_index}"
                for read_index in range(event.alternate_support)
            ),
        )
        for event_index, event in enumerate(events)
    )


def prepare_contract() -> dict:
    attribution = json.loads(V21K_ATTRIBUTION.read_text())
    if attribution["false_h1_cells"] != 2:
        raise RuntimeError("V21k false-H1 attribution drift")
    extraction_config = BubbleExtractionConfig(
        maximum_events=3,
        maximum_relations=2,
        maximum_observation_states=64,
    )
    payload = {
        "schema_version": 1,
        "experiment": "v21m_real_e0_bubble_extraction",
        "issue": ISSUE,
        "status": "frozen_before_extraction_outcomes",
        "inference_class": "outcome_informed_extraction_audit_not_qualification",
        "experimental_unit": "frozen local E0 component",
        "target_cells": TARGETS,
        "extraction_config": asdict(extraction_config),
        "expected": {
            "klebsiella_false": {
                "event_rows": [[349, 21, 1, 2, 7, [27, 27]]],
                "supporting_source_labels": ["major:9/R2", "major:15/R2"],
            },
            "salmonella_false": {
                "event_rows": [[380, 21, 1, 2, 6, [27, 27]]],
            },
            "staphylococcus_positive_component": {
                "event_rows": [
                    [265, 24, 24, 2, 3, [27, 27]],
                    [292, 16, 23, 2, 4, [27, 27]],
                    [314, 1, 1, 3, 4, [27, 27, 27]],
                ],
                "local_relation_count": 2,
                "joint_likelihood_eligible_event_count": 1,
            },
        },
        "gates": {
            "exact_expected_event_rows": True,
            "exact_false_source_provenance": True,
            "false_joint_unresolved_without_presence": True,
            "positive_component_connected": True,
            "positive_factors_truth_edge_subsets": True,
            "compound_events_preserved_outside_v21l": True,
            "input_order_invariant": True,
            "pair_label_invariant": True,
            "exact_duplicate_invariant": True,
            "provenance_break_removes_local_relations": True,
            "zero_unexpected_abstention": True,
            "zero_paired_relation_in_local_cells": True,
            "maximum_events": 3,
            "maximum_relations": 2,
            "maximum_observation_states": 64,
            "maximum_cell_seconds": 10.0,
            "maximum_peak_rss_gib": 1.0,
            "paths_created": 0,
            "rank_pruning": 0,
            "reference_candidates": 0,
        },
        "source_artifact_sha256": {
            "helixatlas_path/sphere_bubble_extraction.py": sha256(
                Path("helixatlas_path/sphere_bubble_extraction.py")
            ),
            "helixatlas_path/sphere_joint_denoise.py": sha256(
                Path("helixatlas_path/sphere_joint_denoise.py")
            ),
            "kmer_sphere_v21m_real_e0_bubble_extraction.py": sha256(
                Path("kmer_sphere_v21m_real_e0_bubble_extraction.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(V21K_ATTRIBUTION): sha256(V21K_ATTRIBUTION),
            str(v21k.CONTRACT): sha256(v21k.CONTRACT),
            str(v21k.SOURCE_CONTRACT): sha256(v21k.SOURCE_CONTRACT),
        },
        "stopping_rule": (
            "run once; any failed gate stops automatic issue continuation; "
            "otherwise open the full development replay issue"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run() -> dict:
    frozen = json.loads(CONTRACT.read_text())
    for name, expected_hash in frozen["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected_hash:
            raise RuntimeError(f"source drift: {name}")
    v21k_contract, selected = _target_cells()
    sphere_config = SphereEvidenceConfig(**v21k_contract["path_carrier"])
    extraction_config = BubbleExtractionConfig(**frozen["extraction_config"])
    rows = []
    for label in TARGETS:
        cell, major, truth_path = selected[label]
        started = time.perf_counter()
        e0 = build_pair_independent_e0(cell["pairs"], major, sphere_config)
        extraction = _semantic_extract(
            e0, cell["pairs"], major, sphere_config, extraction_config
        )
        elapsed = time.perf_counter() - started
        reversed_result = _semantic_extract(
            e0,
            list(reversed(cell["pairs"])),
            major,
            sphere_config,
            extraction_config,
        )
        renamed_result = _semantic_extract(
            e0,
            _renamed_pairs(cell["pairs"]),
            major,
            sphere_config,
            extraction_config,
        )
        duplicate_result = _semantic_extract(
            e0,
            [*cell["pairs"], replace(cell["pairs"][0], pair_id="exact-duplicate")],
            major,
            sphere_config,
            extraction_config,
        )
        joint_events, joint_relations = joint_inputs_from_extraction(extraction)
        joint = infer_joint_bubble_explanations(joint_events, joint_relations)
        event_rows = [
            [
                event.coordinate_start,
                event.factor_edge_count,
                len(event.divergent_offsets),
                event.alternate_support,
                event.major_support,
                list(event.alternate_phred),
            ]
            for event in sorted(extraction.events, key=lambda row: row.coordinate_start)
        ]
        truth_edges = set(pairwise(sequence_to_kmer_walk(truth_path, sphere_config.kmer)))
        factor_by_id = {factor.factor_id: factor for factor in e0.factors}
        truth_factor_flags = [
            set(factor_by_id[event.factor_id].edges) <= truth_edges
            for event in extraction.events
        ]
        source_labels = sorted(
            label
            for event in extraction.events
            for read_id in event.supporting_read_ids
            for label in extraction.audit["read_provenance"][read_id]
        )
        adjacency = {event.event_id: set() for event in extraction.events}
        for relation in extraction.local_relations:
            left, right = relation.event_ids
            adjacency[left].add(right)
            adjacency[right].add(left)
        visited = set()
        if adjacency:
            stack = [next(iter(adjacency))]
            while stack:
                node = stack.pop()
                if node in visited:
                    continue
                visited.add(node)
                stack.extend(adjacency[node] - visited)
        broken_local, _broken_paired = build_extracted_bubble_relations(
            _provenance_break(extraction.events), ()
        )
        rows.append(
            {
                "case": label,
                "cell_id": cell["cell_id"],
                "event_rows": event_rows,
                "supporting_source_labels": source_labels,
                "local_relation_count": len(extraction.local_relations),
                "paired_relation_count": len(extraction.paired_relations),
                "component_connected": bool(adjacency) and visited == set(adjacency),
                "truth_factor_edge_subset_flags": truth_factor_flags,
                "joint_input_event_count": len(joint_events),
                "joint_input_relation_count": len(joint_relations),
                "joint_event_opinions": {
                    opinion.event_id: opinion.opinion
                    for opinion in joint.event_opinions
                },
                "presence_supported_relation_ids": list(
                    joint.presence_supported_relation_ids
                ),
                "abstained_factors": [
                    asdict(value) for value in extraction.abstained_factors
                ],
                "semantic_sha256": extraction.semantic_sha256,
                "input_order_invariant": (
                    reversed_result.semantic_sha256 == extraction.semantic_sha256
                ),
                "pair_label_invariant": (
                    renamed_result.semantic_sha256 == extraction.semantic_sha256
                ),
                "exact_duplicate_invariant": (
                    duplicate_result.semantic_sha256 == extraction.semantic_sha256
                ),
                "broken_local_relation_count": len(broken_local),
                "elapsed_seconds": elapsed,
                "peak_rss_gib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                / 1024**2,
                "audit": {
                    key: value
                    for key, value in extraction.audit.items()
                    if key != "read_provenance"
                },
            }
        )
    by_case = {row["case"]: row for row in rows}
    expected = frozen["expected"]
    false_rows = [by_case["klebsiella_false"], by_case["salmonella_false"]]
    positive = by_case["staphylococcus_positive_component"]
    checks = {
        "exact_expected_event_rows": all(
            by_case[label]["event_rows"] == values["event_rows"]
            for label, values in expected.items()
        ),
        "exact_false_source_provenance": (
            by_case["klebsiella_false"]["supporting_source_labels"]
            == expected["klebsiella_false"]["supporting_source_labels"]
        ),
        "false_joint_unresolved_without_presence": all(
            set(row["joint_event_opinions"].values()) == {"unresolved"}
            and not row["presence_supported_relation_ids"]
            for row in false_rows
        ),
        "positive_component_connected": (
            positive["component_connected"]
            and positive["local_relation_count"]
            == expected["staphylococcus_positive_component"]["local_relation_count"]
        ),
        "positive_factors_truth_edge_subsets": all(
            positive["truth_factor_edge_subset_flags"]
        ),
        "compound_events_preserved_outside_v21l": (
            positive["audit"]["event_count"] == 3
            and positive["joint_input_event_count"]
            == expected["staphylococcus_positive_component"][
                "joint_likelihood_eligible_event_count"
            ]
            and set(positive["joint_event_opinions"].values()) == {"unresolved"}
            and not positive["presence_supported_relation_ids"]
        ),
        "input_order_invariant": all(row["input_order_invariant"] for row in rows),
        "pair_label_invariant": all(row["pair_label_invariant"] for row in rows),
        "exact_duplicate_invariant": all(
            row["exact_duplicate_invariant"] for row in rows
        ),
        "provenance_break_removes_local_relations": (
            positive["broken_local_relation_count"] == 0
        ),
        "zero_unexpected_abstention": not any(
            row["abstained_factors"] for row in rows
        ),
        "zero_paired_relation_in_local_cells": not any(
            row["paired_relation_count"] for row in rows
        ),
        "event_bound": max(row["audit"]["event_count"] for row in rows)
        <= frozen["gates"]["maximum_events"],
        "relation_bound": max(
            row["audit"]["local_relation_count"]
            + row["audit"]["paired_relation_count"]
            for row in rows
        )
        <= frozen["gates"]["maximum_relations"],
        "observation_state_bound": max(
            row["audit"]["stored_observation_states"] for row in rows
        )
        <= frozen["gates"]["maximum_observation_states"],
        "runtime": max(row["elapsed_seconds"] for row in rows)
        <= frozen["gates"]["maximum_cell_seconds"],
        "rss": max(row["peak_rss_gib"] for row in rows)
        <= frozen["gates"]["maximum_peak_rss_gib"],
        "no_paths_created": not any(
            row["audit"]["paths_materialized"] for row in rows
        ),
        "no_rank_pruning": not any(
            row["audit"]["rank_pruning_used"] for row in rows
        ),
        "zero_reference_candidates": not any(
            row["audit"]["reference_candidate_count"] for row in rows
        ),
        "pair_independent_event_proposal": not any(
            row["audit"]["pair_identity_used_for_event_proposal"] for row in rows
        ),
    }
    passed = all(checks.values())
    return {
        "schema_version": 1,
        "experiment": frozen["experiment"],
        "issue": ISSUE,
        "status": "real_e0_extraction_audit_complete",
        "inference_class": frozen["inference_class"],
        "contract_sha256": sha256(CONTRACT),
        "passed": passed,
        "checks": checks,
        "rows": rows,
        "decision": (
            "authorize_full_development_replay_issue"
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
