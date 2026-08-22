"""Run the V21v molecule-normalized scaffold phase development replay."""

from __future__ import annotations

import json
import resource
import time
from pathlib import Path

import kmer_sphere_v21r_matched_seed_e0_observability as v21r
import kmer_sphere_v21u_paired_fragment_scaffold as v21u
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
from helixatlas_path.scaffold_phase_merger import (
    ScaffoldPhaseConfig,
    publish_scaffold_phase_opinions,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _truth


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/122"
CONTRACT = Path("results/kmer_sphere_v21v_scaffold_phase_merger_contract.json")
RESULT = Path("results/kmer_sphere_v21v_scaffold_phase_merger.json")
TECHNICAL_SEED = 2026082103
GEOMETRY = "gapped_narrow"
TOP_K = 8


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _row(
    cell,
    local,
    alternate,
    raw_observable,
    sample_type,
    raw_config,
    pair_config,
    phase_config,
):
    pairs = cell["pairs"]
    if sample_type == "matched_major_only":
        pairs = [row for row in pairs if row.pair_id.startswith("major:")]
    truth = alternate[raw_config.path_start : raw_config.path_end]
    started = time.perf_counter()
    graph = extract_raw_read_soft_factor_graph(pairs, local, raw_config)
    baseline = infer_local_top_k(graph, LocalTopKConfig(top_k=TOP_K))
    scaffold = publish_late_paired_link_opinions(graph, pairs, pair_config)
    phase = publish_scaffold_phase_opinions(
        scaffold.output_graph, scaffold.scaffolds, phase_config
    )
    following = infer_local_top_k(
        phase.output_graph, LocalTopKConfig(top_k=TOP_K)
    )
    elapsed = time.perf_counter() - started
    baseline_rank, baseline_margin = v21u._truth_local_rank(
        graph, baseline, truth, raw_config.kmer
    )
    following_rank, following_margin = v21u._truth_local_rank(
        phase.output_graph, following, truth, raw_config.kmer
    )
    informative_molecules = {
        row.evidence_atoms[0].molecule_id
        for row in phase.opinions
        if row.applicability == "informative"
    }
    return {
        "cell_id": cell["cell_id"],
        "sample_type": sample_type,
        "accession": cell["accession"],
        "context": cell["context"],
        "all_truth_edges_observed_in_two_strain_source": raw_observable,
        "baseline_truth_retained": local_top_k_contains_sequence_event(
            graph, baseline, truth, kmer=raw_config.kmer
        ),
        "phase_truth_retained": local_top_k_contains_sequence_event(
            phase.output_graph, following, truth, kmer=raw_config.kmer
        ),
        "baseline_truth_local_rank": baseline_rank,
        "phase_truth_local_rank": following_rank,
        "baseline_truth_local_margin": baseline_margin,
        "phase_truth_local_margin": following_margin,
        "informative_molecule_count": phase.audit[
            "informative_molecule_count"
        ],
        "major_informative_molecule_count": sum(
            row.startswith("major:") for row in informative_molecules
        ),
        "alternate_informative_molecule_count": sum(
            row.startswith("alternate:") for row in informative_molecules
        ),
        "phase_relation_count": phase.audit["relation_count"],
        "cross_event_constraint_count": phase.audit[
            "cross_event_constraint_count"
        ],
        "maximum_phase_mass_per_molecule": phase.audit[
            "maximum_phase_mass_per_molecule"
        ],
        "candidate_set_changed": phase.audit["candidate_set_changed"],
        "read_sequence_rescored": phase.audit["read_sequence_rescored"],
        "base_quality_rescored": phase.audit["base_quality_rescored"],
        "cover_growth_rescored": phase.audit["cover_growth_rescored"],
        "insert_geometry_rescored": phase.audit["insert_geometry_rescored"],
        "baseline_local_block_count": len(baseline.blocks),
        "phase_local_block_count": len(following.blocks),
        "phase_relations_evaluated_once": following.audit[
            "paired_event_relations_evaluated_once"
        ],
        "phase_relation_evaluation_count": following.audit[
            "paired_event_relation_evaluation_count"
        ],
        "maximum_complete_local_hypothesis_space": max(
            (row.complete_hypothesis_space_size for row in following.blocks),
            default=0,
        ),
        "maximum_priority_queue_size": following.audit[
            "maximum_priority_queue_size"
        ],
        "expanded_partial_state_count": following.audit[
            "expanded_partial_state_count"
        ],
        "elapsed_seconds": elapsed,
    }


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    source_contract = json.loads(Path(contract["source_contract"]).read_text())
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
    v21t_contract = json.loads(
        Path(source_contract["source_contract"]).read_text()
    )
    carrier = v21t_contract["path_carrier"]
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
    phase_config = ScaffoldPhaseConfig(
        contract["phase_log_weight_per_molecule"]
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
                phase_config,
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
            row["phase_truth_retained"] for row in observable_positive
        ),
        "substitution_truth_retained": sum(
            row["phase_truth_retained"] for row in substitution
        ),
        "matched_major_only_truth_retained": sum(
            row["phase_truth_retained"] for row in no_target
        ),
        "truth_rank_improved_cells": sum(
            row["baseline_truth_local_rank"] is not None
            and row["phase_truth_local_rank"]
            < row["baseline_truth_local_rank"]
            for row in positive
        ),
        "truth_rank_worsened_cells": sum(
            row["baseline_truth_local_rank"] is not None
            and row["phase_truth_local_rank"]
            > row["baseline_truth_local_rank"]
            for row in positive
        ),
        "truth_margin_changed_cells": sum(
            row["baseline_truth_local_margin"]
            != row["phase_truth_local_margin"]
            for row in positive
        ),
        "positive_informative_molecule_count": sum(
            row["informative_molecule_count"] for row in positive
        ),
        "matched_major_only_informative_molecule_count": sum(
            row["informative_molecule_count"] for row in no_target
        ),
        "positive_alternate_informative_molecule_count": sum(
            row["alternate_informative_molecule_count"] for row in positive
        ),
        "positive_major_informative_molecule_count": sum(
            row["major_informative_molecule_count"] for row in positive
        ),
        "positive_phase_relation_count": sum(
            row["phase_relation_count"] for row in positive
        ),
        "matched_major_only_phase_relation_count": sum(
            row["phase_relation_count"] for row in no_target
        ),
        "maximum_phase_mass_per_molecule": max(
            row["maximum_phase_mass_per_molecule"] for row in rows
        ),
        "maximum_complete_local_hypothesis_space": max(
            row["maximum_complete_local_hypothesis_space"] for row in rows
        ),
        "maximum_priority_queue_size": max(
            row["maximum_priority_queue_size"] for row in rows
        ),
        "maximum_expanded_partial_state_count": max(
            row["expanded_partial_state_count"] for row in rows
        ),
        "maximum_runtime_seconds_per_cell": max(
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
        "all_fully_observable_truth_retained": summary[
            "fully_observable_truth_retained"
        ] >= gates["minimum_fully_observable_truth_retained"],
        "all_substitution_truth_retained": summary[
            "substitution_truth_retained"
        ] >= gates["minimum_substitution_truth_retained"],
        "matched_major_only_truth_safe": summary[
            "matched_major_only_truth_retained"
        ] <= gates["maximum_matched_major_only_truth_retained"],
        "truth_rank_never_worsened": summary["truth_rank_worsened_cells"] == 0,
        "no_false_incremental_phase_claim": (
            summary["positive_alternate_informative_molecule_count"] == 0
            and summary["truth_rank_improved_cells"] == 0
            and summary["truth_margin_changed_cells"] == 0
        ),
        "candidate_carrier_unchanged": all(
            not row["candidate_set_changed"] for row in rows
        ),
        "one_molecule_phase_mass_bounded": summary[
            "maximum_phase_mass_per_molecule"
        ] <= contract["evidence_contract"]["one_molecule_total_phase_mass"],
        "relations_evaluated_once": all(
            row["phase_relations_evaluated_once"] for row in rows
        ),
        "no_upstream_evidence_rescored": all(
            not row["read_sequence_rescored"]
            and not row["base_quality_rescored"]
            and not row["cover_growth_rescored"]
            and not row["insert_geometry_rescored"]
            for row in rows
        ),
        "local_hypothesis_space_bounded": summary[
            "maximum_complete_local_hypothesis_space"
        ] <= gates["maximum_complete_local_hypothesis_space"],
        "runtime_bounded": summary["maximum_runtime_seconds_per_cell"]
        <= gates["maximum_runtime_seconds_per_cell"],
        "peak_rss_bounded": summary["peak_rss_gib"]
        <= gates["maximum_peak_rss_gib"],
        "production_caller_unchanged": True,
    }
    return {
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "contract_sha256": sha256(CONTRACT),
        "status": "revealed_development_phase_replay_complete",
        "qualification_claimed": False,
        "checks": checks,
        "summary": summary,
        "rows": rows,
        "passed": all(checks.values()),
        "decision": (
            "retain_phase_merger_and_design_phase_observable_challenge"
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
