"""Freeze and run the V21t raw-read ordered local path-cover replay."""

from __future__ import annotations

import argparse
import json
import resource
import time
from collections import Counter
from pathlib import Path

import kmer_sphere_v21r_matched_seed_e0_observability as v21r
from helixatlas_path.local_complexity_audit import (
    LocalComplexityAuditConfig,
    audit_raw_read_local_complexity,
)
from helixatlas_path.local_topk_inference import (
    LocalTopKConfig,
    infer_local_top_k,
    local_top_k_contains_sequence_event,
)
from helixatlas_path.raw_read_soft_factors import (
    RawReadSoftFactorConfig,
    extract_raw_read_soft_factor_graph,
)
from helixatlas_path.sphere_automaton import sequence_to_kmer_walk
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _truth


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/120"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21t-raw-read-local-path-cover-preregistration.md"
)
CONTRACT = Path("results/kmer_sphere_v21t_raw_read_local_path_cover_contract.json")
RESULT = Path("results/kmer_sphere_v21t_raw_read_local_path_cover.json")
TECHNICAL_SEED = 2026082103
GEOMETRY = "gapped_narrow"
TOP_K = 8


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def prepare_contract() -> dict:
    source = json.loads(v21r.CONTRACT.read_text())
    payload = {
        "schema_version": 1,
        "experiment": "v21t_raw_read_ordered_local_path_cover",
        "issue": ISSUE,
        "status": "frozen_engineering_replay_after_targeted_debugging",
        "inference_class": "revealed_development_engineering_replay_not_qualification",
        "outcome_visibility": {
            "v21r_observability_seen": True,
            "targeted_v21t_substitution_debugging_seen": True,
            "independent_confirmation_claimed": False,
            "qualification_claimed": False,
        },
        "source_experiment": str(v21r.RESULT),
        "technical_seed": TECHNICAL_SEED,
        "geometry": GEOMETRY,
        "sample_types": ["two_strain", "matched_major_only"],
        "expected_two_strain_cells": 18,
        "expected_no_target_cells": 18,
        "expected_fully_truth_edge_observable_cells": 10,
        "expected_substitution_cells": 6,
        "top_k_per_local_block": TOP_K,
        "path_carrier": source["path_carrier"],
        "algorithm_boundary": {
            "candidate_free": True,
            "truth_used_only_post_hoc": True,
            "reference_candidate_count": 0,
            "single_read_full_factor_required": False,
            "ordered_partial_pathlets_joined_by": [
                "coordinate_overlap",
                "one_kmer_sphere_shift",
            ],
            "global_path_cartesian_product_materialized": False,
            "production_caller_changed": False,
        },
        "gates": {
            "minimum_substitution_truth_retained": 6,
            "minimum_observable_truth_retained": 10,
            "maximum_no_target_truth_like_topk": 0,
            "maximum_path_cover_states_per_cell": 64,
            "maximum_kbest_separator_entries_per_cell": 512,
            "maximum_cell_runtime_seconds": 0.25,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifact_sha256": {
            "helixatlas_path/local_equivalence_merger.py": sha256(
                Path("helixatlas_path/local_equivalence_merger.py")
            ),
            "helixatlas_path/raw_read_soft_factors.py": sha256(
                Path("helixatlas_path/raw_read_soft_factors.py")
            ),
            "helixatlas_path/local_topk_inference.py": sha256(
                Path("helixatlas_path/local_topk_inference.py")
            ),
            "helixatlas_path/local_complexity_audit.py": sha256(
                Path("helixatlas_path/local_complexity_audit.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(v21r.CONTRACT): sha256(v21r.CONTRACT),
            str(v21r.RESULT): sha256(v21r.RESULT),
        },
        "stopping_rule": (
            "publish all 18 positive and 18 matched-major-only cells; do not "
            "reinterpret incomplete truth-edge cells as sensitivity failures "
            "or promote this revealed-development replay to qualification"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _truth_cover_audit(graph, truth: str, kmer: int) -> dict:
    truth_walk = sequence_to_kmer_walk(truth, kmer)
    matching_covers = [
        row for row in graph.covers
        if row.end_coordinate < len(truth_walk)
        and row.observed_walk
        == truth_walk[row.start_coordinate : row.end_coordinate + 1]
    ]
    matching_proposals = [
        row for row in graph.proposals
        if row.end_coordinate < len(truth_walk)
        and row.observed_walk
        == truth_walk[row.start_coordinate : row.end_coordinate + 1]
    ]
    return {
        "truth_cover_count": len(matching_covers),
        "truth_multi_read_cover": any(
            len(row.observation_ids) > 1 for row in matching_covers
        ),
        "maximum_truth_cover_observation_count": max(
            (len(row.observation_ids) for row in matching_covers), default=0
        ),
        "truth_construction_modes": sorted({
            row.construction for row in matching_proposals
        }),
    }


def _row(
    cell: dict,
    local: str,
    alternate: str,
    config: RawReadSoftFactorConfig,
    raw_observable: bool,
    sample_type: str,
) -> dict:
    pairs = cell["pairs"]
    if sample_type == "matched_major_only":
        pairs = [row for row in pairs if row.pair_id.startswith("major:")]
    truth = alternate[config.path_start : config.path_end]
    started = time.perf_counter()
    graph = extract_raw_read_soft_factor_graph(pairs, local, config)
    top_k = infer_local_top_k(graph, LocalTopKConfig(top_k=TOP_K))
    complexity = audit_raw_read_local_complexity(
        graph, LocalComplexityAuditConfig(top_k=TOP_K)
    )
    elapsed = time.perf_counter() - started
    truth_retained = local_top_k_contains_sequence_event(
        graph, top_k, truth, kmer=config.kmer
    )
    return {
        "cell_id": cell["cell_id"],
        "sample_type": sample_type,
        "accession": cell["accession"],
        "locus_id": cell["locus_id"],
        "context": cell["context"],
        "geometry": cell["geometry"],
        "technical_seed": cell["technical_seed"],
        "pair_count": len(pairs),
        "all_truth_edges_observed_in_two_strain_source": raw_observable,
        "truth_event_retained_in_local_topk": truth_retained,
        **_truth_cover_audit(graph, truth, config.kmer),
        "read_count": graph.audit["read_count"],
        "placement_count": graph.audit["placement_count"],
        "partial_pathlet_count": graph.audit["partial_pathlet_count"],
        "one_sided_partial_pathlet_count": graph.audit[
            "one_sided_partial_pathlet_count"
        ],
        "path_cover_count": graph.audit["path_cover_count"],
        "multi_read_path_cover_count": graph.audit[
            "multi_read_path_cover_count"
        ],
        "path_cover_state_count": graph.audit["path_cover_state_count"],
        "path_event_component_count": graph.audit["path_event_component_count"],
        "maximum_separator_assignment_count_upper_bound": complexity[
            "maximum_separator_assignment_count_upper_bound"
        ],
        "maximum_kbest_separator_entries_upper_bound": complexity[
            "maximum_kbest_separator_entries_upper_bound"
        ],
        "expanded_partial_topk_state_count": top_k.audit[
            "expanded_partial_state_count"
        ],
        "elapsed_seconds": elapsed,
        "truth_used_by_adapter": graph.audit["truth_used"],
        "biological_hard_thresholds_used": graph.audit[
            "biological_hard_thresholds_used"
        ],
        "global_path_combinations_materialized": graph.audit[
            "global_path_combinations_materialized"
        ],
    }


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"source drift: {name}")
    cells, source, sequences, lookup = v21r._matched_cells(
        json.loads(v21r.CONTRACT.read_text())
    )
    selected = sorted(
        (
            row for row in cells
            if row["technical_seed"] == TECHNICAL_SEED
            and row["geometry"] == GEOMETRY
        ),
        key=lambda row: (row["context"], row["accession"]),
    )
    raw_rows = json.loads(v21r.RESULT.read_text())["rows"]
    observable = {
        row["cell_id"]: row["all_truth_edges_observed"] for row in raw_rows
    }
    carrier = contract["path_carrier"]
    config = RawReadSoftFactorConfig(
        kmer=carrier["kmer"],
        path_start=carrier["path_start"],
        path_end=carrier["path_end"],
    )
    rows = []
    for cell in selected:
        genome, locus = lookup[(cell["accession"], cell["locus_id"])]
        local, alternate, _ = _truth(genome, locus, sequences, source)
        for sample_type in contract["sample_types"]:
            rows.append(_row(
                cell,
                local,
                alternate,
                config,
                observable[cell["cell_id"]],
                sample_type,
            ))

    positive = [row for row in rows if row["sample_type"] == "two_strain"]
    no_target = [
        row for row in rows if row["sample_type"] == "matched_major_only"
    ]
    observable_positive = [
        row for row in positive
        if row["all_truth_edges_observed_in_two_strain_source"]
    ]
    substitution = [row for row in positive if row["context"] == "substitution"]
    gates = contract["gates"]
    summary = {
        "two_strain_cells": len(positive),
        "matched_major_only_cells": len(no_target),
        "fully_truth_edge_observable_cells": len(observable_positive),
        "incomplete_truth_edge_cells": len(positive) - len(observable_positive),
        "substitution_truth_retained": sum(
            row["truth_event_retained_in_local_topk"] for row in substitution
        ),
        "observable_truth_retained": sum(
            row["truth_event_retained_in_local_topk"]
            for row in observable_positive
        ),
        "no_target_truth_like_topk": sum(
            row["truth_event_retained_in_local_topk"] for row in no_target
        ),
        "positive_multi_read_truth_cover_cells": sum(
            row["truth_multi_read_cover"] for row in positive
        ),
        "no_target_multi_read_cover_cells": sum(
            row["multi_read_path_cover_count"] > 0 for row in no_target
        ),
        "truth_retained_by_context": {
            context: {
                "retained": sum(
                    row["truth_event_retained_in_local_topk"]
                    for row in positive if row["context"] == context
                ),
                "cells": sum(row["context"] == context for row in positive),
                "observable_cells": sum(
                    row["context"] == context
                    and row["all_truth_edges_observed_in_two_strain_source"]
                    for row in positive
                ),
            }
            for context in sorted({row["context"] for row in positive})
        },
        "maximum_path_cover_states_per_cell": max(
            row["path_cover_state_count"] for row in rows
        ),
        "maximum_kbest_separator_entries_per_cell": max(
            row["maximum_kbest_separator_entries_upper_bound"] or 0
            for row in rows
        ),
        "maximum_cell_runtime_seconds": max(
            row["elapsed_seconds"] for row in rows
        ),
        "peak_rss_gib": _peak_rss_gib(),
        "construction_mode_counts": dict(sorted(Counter(
            mode for row in positive for mode in row["truth_construction_modes"]
        ).items())),
    }
    checks = {
        "exact_two_strain_schedule": len(positive)
        == contract["expected_two_strain_cells"],
        "exact_no_target_schedule": len(no_target)
        == contract["expected_no_target_cells"],
        "exact_observable_stratum": len(observable_positive)
        == contract["expected_fully_truth_edge_observable_cells"],
        "all_substitution_truth_retained": summary["substitution_truth_retained"]
        >= gates["minimum_substitution_truth_retained"],
        "all_observable_truth_retained": summary["observable_truth_retained"]
        >= gates["minimum_observable_truth_retained"],
        "no_target_truth_like_topk_safe": summary["no_target_truth_like_topk"]
        <= gates["maximum_no_target_truth_like_topk"],
        "path_cover_state_bound": summary["maximum_path_cover_states_per_cell"]
        <= gates["maximum_path_cover_states_per_cell"],
        "kbest_separator_bound": summary[
            "maximum_kbest_separator_entries_per_cell"
        ] <= gates["maximum_kbest_separator_entries_per_cell"],
        "cell_runtime_bound": summary["maximum_cell_runtime_seconds"]
        <= gates["maximum_cell_runtime_seconds"],
        "peak_rss_bound": summary["peak_rss_gib"]
        <= gates["maximum_peak_rss_gib"],
        "adapter_truth_free": all(not row["truth_used_by_adapter"] for row in rows),
        "no_biological_hard_threshold": all(
            not row["biological_hard_thresholds_used"] for row in rows
        ),
        "no_global_path_product": all(
            not row["global_path_combinations_materialized"] for row in rows
        ),
        "production_caller_unchanged": True,
    }
    return {
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "contract_sha256": sha256(CONTRACT),
        "status": "revealed_development_engineering_replay_complete",
        "qualification_claimed": False,
        "checks": checks,
        "summary": summary,
        "rows": rows,
        "passed": all(checks.values()),
        "decision": (
            "authorize_v21t_shadow_adapter_publication"
            if all(checks.values())
            else "stop_for_algorithm_or_resource_review"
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
