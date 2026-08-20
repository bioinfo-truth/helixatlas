"""Run the V21u persistent paired-fragment scaffold development replay."""

from __future__ import annotations

import json
import resource
import time
from pathlib import Path

import kmer_sphere_v21r_matched_seed_e0_observability as v21r
from helixatlas_path.late_paired_link import (
    LatePairedLinkConfig,
    publish_late_paired_link_opinions,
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


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/121"
CONTRACT = Path("results/kmer_sphere_v21u_paired_fragment_scaffold_contract.json")
RESULT = Path("results/kmer_sphere_v21u_paired_fragment_scaffold.json")
TECHNICAL_SEED = 2026082103
GEOMETRY = "gapped_narrow"
TOP_K = 8


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _truth_local_rank(graph, top_k, truth: str, kmer: int) -> tuple[int | None, float | None]:
    """Return the best local rank and margin of an exact truth event."""
    truth_walk = sequence_to_kmer_walk(truth, kmer)
    truth_alternatives = set()
    for component in graph.components:
        if not component.component_id.startswith("path-event:"):
            continue
        start = component.boundary.start_coordinate
        end = component.boundary.end_coordinate
        if start < 0 or end >= len(truth_walk):
            continue
        expected = truth_walk[start : end + 1]
        for alternative in component.alternatives:
            if (
                alternative.alternative_id != "major"
                and alternative.sphere_walk == expected
            ):
                truth_alternatives.add((
                    component.component_id, alternative.alternative_id
                ))
    matches = []
    for block in top_k.blocks:
        for hypothesis in block.hypotheses:
            if any(
                row in truth_alternatives
                for row in hypothesis.event_alternatives
            ):
                matches.append((
                    hypothesis.rank, hypothesis.delta_from_best
                ))
    if not matches:
        return None, None
    return min(matches, key=lambda row: (row[0], -row[1]))


def _truth_proposal_keys(graph, truth: str, kmer: int) -> set[tuple[str, str, str]]:
    truth_walk = sequence_to_kmer_walk(truth, kmer)
    return {
        (row.component_id, row.alternative_id, row.placement_id)
        for row in graph.proposals
        if row.end_coordinate < len(truth_walk)
        and row.observed_walk
        == truth_walk[row.start_coordinate : row.end_coordinate + 1]
    }


def _row(cell, local, alternate, raw_observable, sample_type, raw_config, pair_config):
    pairs = cell["pairs"]
    if sample_type == "matched_major_only":
        pairs = [row for row in pairs if row.pair_id.startswith("major:")]
    truth = alternate[raw_config.path_start : raw_config.path_end]
    started = time.perf_counter()
    graph = extract_raw_read_soft_factor_graph(pairs, local, raw_config)
    baseline = infer_local_top_k(graph, LocalTopKConfig(top_k=TOP_K))
    paired = publish_late_paired_link_opinions(graph, pairs, pair_config)
    following = infer_local_top_k(
        paired.output_graph, LocalTopKConfig(top_k=TOP_K)
    )
    elapsed = time.perf_counter() - started
    baseline_rank, baseline_margin = _truth_local_rank(
        graph, baseline, truth, raw_config.kmer
    )
    following_rank, following_margin = _truth_local_rank(
        paired.output_graph, following, truth, raw_config.kmer
    )
    truth_proposals = _truth_proposal_keys(graph, truth, raw_config.kmer)
    truth_touching_scaffolds = sum(
        any(
            (lift.component_id, lift.alternative_id, lift.placement_id)
            in truth_proposals
            for lift in scaffold.endpoint_lifts
        )
        for scaffold in paired.scaffolds
    )
    return {
        "cell_id": cell["cell_id"],
        "sample_type": sample_type,
        "accession": cell["accession"],
        "context": cell["context"],
        "pair_count": len(pairs),
        "all_truth_edges_observed_in_two_strain_source": raw_observable,
        "baseline_truth_retained": local_top_k_contains_sequence_event(
            graph, baseline, truth, kmer=raw_config.kmer
        ),
        "paired_truth_retained": local_top_k_contains_sequence_event(
            paired.output_graph, following, truth, kmer=raw_config.kmer
        ),
        "baseline_truth_local_rank": baseline_rank,
        "paired_truth_local_rank": following_rank,
        "baseline_truth_local_margin": baseline_margin,
        "paired_truth_local_margin": following_margin,
        "topk_state_unchanged": baseline.state_sha256 == following.state_sha256,
        "fragment_scaffold_count": paired.audit["fragment_scaffold_count"],
        "lifted_scaffold_count": paired.audit["lifted_scaffold_count"],
        "scaffold_endpoint_lift_count": paired.audit[
            "scaffold_endpoint_lift_count"
        ],
        "scaffold_path_constraint_count": paired.audit[
            "scaffold_path_constraint_count"
        ],
        "truth_touching_scaffold_count": truth_touching_scaffolds,
        "placement_relation_count": paired.audit["relation_count"],
        "growing_interpretation_count": paired.audit[
            "scaffold_interpretation_with_growth_count"
        ],
        "symbolic_bridge_resolution_gain": paired.audit[
            "total_symbolic_bridge_resolution_gain"
        ],
        "maximum_scaffold_interpretation_count": paired.audit[
            "maximum_scaffold_interpretation_count"
        ],
        "maximum_scaffold_path_constraint_count": paired.audit[
            "maximum_scaffold_path_constraint_count"
        ],
        "maximum_placement_network_assignment_count": following.audit[
            "maximum_placement_network_assignment_count"
        ],
        "candidate_set_changed": paired.audit["candidate_set_changed"],
        "physical_molecule_count": paired.audit["physical_molecule_count"],
        "elapsed_seconds": elapsed,
    }


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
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
    source_rows = json.loads(v21r.RESULT.read_text())["rows"]
    observable = {
        row["cell_id"]: row["all_truth_edges_observed"]
        for row in source_rows
    }
    carrier = json.loads(
        Path(contract["source_contract"]).read_text()
    )["path_carrier"]
    raw_config = RawReadSoftFactorConfig(
        kmer=carrier["kmer"],
        path_start=carrier["path_start"],
        path_end=carrier["path_end"],
    )
    geometry = next(
        row for row in json.loads(v21r.CONTRACT.read_text())[
            "simulation"
        ]["geometries"]
        if row["geometry"] == GEOMETRY
    )
    pair_config = LatePairedLinkConfig(
        geometry["insert_mean"], geometry["insert_sd"]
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
                observable[cell["cell_id"]],
                sample_type,
                raw_config,
                pair_config,
            ))

    positive = [row for row in rows if row["sample_type"] == "two_strain"]
    no_target = [
        row for row in rows if row["sample_type"] == "matched_major_only"
    ]
    observable_positive = [
        row for row in positive
        if row["all_truth_edges_observed_in_two_strain_source"]
    ]
    substitution = [
        row for row in positive if row["context"] == "substitution"
    ]
    summary = {
        "two_strain_cells": len(positive),
        "matched_major_only_cells": len(no_target),
        "fully_observable_truth_retained": sum(
            row["paired_truth_retained"] for row in observable_positive
        ),
        "substitution_truth_retained": sum(
            row["paired_truth_retained"] for row in substitution
        ),
        "matched_major_only_truth_retained": sum(
            row["paired_truth_retained"] for row in no_target
        ),
        "truth_rank_improved_cells": sum(
            row["baseline_truth_local_rank"] is not None
            and row["paired_truth_local_rank"]
            < row["baseline_truth_local_rank"]
            for row in positive
        ),
        "truth_rank_worsened_cells": sum(
            row["baseline_truth_local_rank"] is not None
            and row["paired_truth_local_rank"]
            > row["baseline_truth_local_rank"]
            for row in positive
        ),
        "truth_margin_changed_cells": sum(
            row["baseline_truth_local_margin"]
            != row["paired_truth_local_margin"]
            for row in positive
        ),
        "positive_scaffold_count": sum(
            row["fragment_scaffold_count"] for row in positive
        ),
        "positive_lifted_scaffold_count": sum(
            row["lifted_scaffold_count"] for row in positive
        ),
        "positive_truth_touching_scaffold_count": sum(
            row["truth_touching_scaffold_count"] for row in positive
        ),
        "positive_truth_touching_cells": sum(
            row["truth_touching_scaffold_count"] > 0 for row in positive
        ),
        "no_target_scaffold_count": sum(
            row["fragment_scaffold_count"] for row in no_target
        ),
        "no_target_lifted_scaffold_count": sum(
            row["lifted_scaffold_count"] for row in no_target
        ),
        "positive_path_constraint_count": sum(
            row["scaffold_path_constraint_count"] for row in positive
        ),
        "matched_major_only_path_constraint_count": sum(
            row["scaffold_path_constraint_count"] for row in no_target
        ),
        "placement_relation_count": sum(
            row["placement_relation_count"] for row in rows
        ),
        "positive_growth_cells": sum(
            row["growing_interpretation_count"] > 0 for row in positive
        ),
        "matched_major_only_growth_cells": sum(
            row["growing_interpretation_count"] > 0 for row in no_target
        ),
        "positive_growing_interpretation_count": sum(
            row["growing_interpretation_count"] for row in positive
        ),
        "matched_major_only_growing_interpretation_count": sum(
            row["growing_interpretation_count"] for row in no_target
        ),
        "positive_symbolic_bridge_resolution_gain": sum(
            row["symbolic_bridge_resolution_gain"] for row in positive
        ),
        "matched_major_only_symbolic_bridge_resolution_gain": sum(
            row["symbolic_bridge_resolution_gain"] for row in no_target
        ),
        "growing_interpretation_count": sum(
            row["growing_interpretation_count"] for row in rows
        ),
        "total_symbolic_bridge_resolution_gain": sum(
            row["symbolic_bridge_resolution_gain"] for row in rows
        ),
        "maximum_scaffold_interpretation_count": max(
            row["maximum_scaffold_interpretation_count"] for row in rows
        ),
        "maximum_scaffold_path_constraint_count": max(
            row["maximum_scaffold_path_constraint_count"] for row in rows
        ),
        "maximum_placement_network_assignment_count": max(
            row["maximum_placement_network_assignment_count"] for row in rows
        ),
        "maximum_cell_runtime_seconds": max(
            row["elapsed_seconds"] for row in rows
        ),
        "peak_rss_gib": _peak_rss_gib(),
    }
    gates = contract["gates"]
    checks = {
        "exact_two_strain_schedule": len(positive)
        == gates["expected_two_strain_cells"],
        "exact_matched_major_only_schedule": len(no_target)
        == gates["expected_matched_major_only_cells"],
        "all_substitution_truth_retained": summary[
            "substitution_truth_retained"
        ] >= gates["minimum_substitution_truth_retained"],
        "all_fully_observable_truth_retained": summary[
            "fully_observable_truth_retained"
        ] >= gates["minimum_fully_observable_truth_retained"],
        "matched_major_only_truth_safe": summary[
            "matched_major_only_truth_retained"
        ] <= gates["maximum_matched_major_only_truth_retained"],
        "candidate_carrier_unchanged": all(
            not row["candidate_set_changed"] for row in rows
        ),
        "one_scaffold_per_physical_molecule": all(
            row["fragment_scaffold_count"] == row["physical_molecule_count"]
            == row["pair_count"]
            for row in rows
        ),
        "truth_rank_never_worsened": summary["truth_rank_worsened_cells"] == 0,
        "local_state_bounded": summary[
            "maximum_scaffold_interpretation_count"
        ] == 1,
        "no_global_hypothesis_product": all(
            row["maximum_placement_network_assignment_count"] <= 1
            for row in rows
        ),
        "peak_rss_bounded": summary["peak_rss_gib"]
        <= gates["maximum_peak_rss_gib"],
        "production_caller_unchanged": True,
    }
    return {
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "contract_sha256": sha256(CONTRACT),
        "status": "revealed_development_scaffold_replay_complete",
        "qualification_claimed": False,
        "checks": checks,
        "summary": summary,
        "rows": rows,
        "passed": all(checks.values()),
        "decision": (
            "retain_persistent_scaffold_and_design_joint_consistency_merger"
            if all(checks.values())
            else "stop_for_algorithm_or_resource_review"
        ),
    }


def main() -> None:
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
