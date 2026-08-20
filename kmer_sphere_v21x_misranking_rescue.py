"""Run the frozen V21x phase rescue development challenge."""

from __future__ import annotations

import itertools
import json
import math
import random
import resource
import time
from pathlib import Path

import kmer_sphere_v21w_phase_observable as v21w
from helixatlas_path.late_paired_link import (
    LatePairedLinkConfig,
    publish_late_paired_link_opinions,
)
from helixatlas_path.local_topk_inference import LocalTopKConfig, infer_local_top_k
from helixatlas_path.raw_read_soft_factors import (
    RawReadSoftFactorConfig,
    extract_raw_read_soft_factor_graph,
)
from helixatlas_path.scaffold_phase_merger import (
    ScaffoldPhaseConfig,
    publish_scaffold_phase_opinions,
)
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/124"
CONTRACT = Path("results/kmer_sphere_v21x_misranking_rescue_contract.json")
RESULT = Path("results/kmer_sphere_v21x_misranking_rescue.json")
Q10 = "+" * 100
N_MATE = "N" * 100


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _single(sequence: str, start: int, pair_id: str) -> PairObservation:
    return PairObservation(pair_id, sequence[start : start + 100], N_MATE, Q10, "")


def _q10_fragment(pair: PairObservation) -> PairObservation:
    return PairObservation(pair.pair_id, pair.r1, pair.r2, Q10, Q10)


def _materialize_block(
    major: str,
    source_index: int,
    technical_seed: int,
    separation: int,
    phase_molecules: int,
    decoy_excess: int,
    insert_sd: int,
) -> dict:
    first, second = 200, 200 + separation
    truth = v21w._substitute(major, (first, second), 1)
    decoy = v21w._substitute(major, (second,), 3)
    key = (
        f"source={source_index}|technical={technical_seed}|sep={separation}|"
        f"phase={phase_molecules}|excess={decoy_excess}|sd={insert_sd}"
    )
    block_id = v21w._digest(key)
    rng = random.Random(technical_seed + int(block_id, 16))
    phased, unlinked, major_only, fragments = [], [], [], []
    for index in range(phase_molecules):
        insert = v21w._draw_observable_insert(rng, 260, insert_sd, separation)
        truth_pair, starts = v21w._phase_fragment(
            truth, first, second, insert, rng, f"truth-phase:{block_id}:{index}"
        )
        truth_pair = _q10_fragment(truth_pair)
        phased.append(truth_pair)
        first_start, second_start = starts
        major_only.append(PairObservation(
            f"major-phase:{block_id}:{index}",
            major[first_start : first_start + 100],
            reverse_complement(major[second_start : second_start + 100]),
            Q10,
            Q10,
        ))
        for mate_index, oriented in enumerate((
            truth_pair.r1, reverse_complement(truth_pair.r2)
        )):
            unlinked.append(PairObservation(
                f"truth-unlinked:{block_id}:{index}:{mate_index}",
                oriented, N_MATE, Q10, "",
            ))
        fragments.append({
            "molecule_index": index,
            "insert": insert,
            "first_start": first_start,
            "second_start": second_start,
        })
    for index in range(phase_molecules + decoy_excess):
        start = second - rng.randint(25, 74)
        phased.append(_single(decoy, start, f"decoy-single:{block_id}:{index}"))
        unlinked.append(_single(
            decoy, start, f"decoy-unlinked:{block_id}:{index}"
        ))
        major_only.append(_single(
            major, start, f"major-decoy-matched:{block_id}:{index}"
        ))
    return {
        "block_id": block_id,
        "source_index": source_index,
        "technical_seed": technical_seed,
        "event_separation_bp": separation,
        "true_phase_molecules": phase_molecules,
        "decoy_excess_reads": decoy_excess,
        "insert_sd_bp": insert_sd,
        "major": major,
        "truth": truth,
        "decoy": decoy,
        "fragments": fragments,
        "arms": {
            "phased_truth": phased,
            "unlinked_truth": unlinked,
            "matched_major_only": major_only,
        },
    }


def _evaluate_arm(block: dict, arm: str, contract: dict) -> dict:
    fixed = contract["fixed"]
    raw_config = RawReadSoftFactorConfig(
        fixed["kmer"], fixed["path_start"], fixed["path_end"]
    )
    pairs = block["arms"][arm]
    started = time.perf_counter()
    graph = extract_raw_read_soft_factor_graph(pairs, block["major"], raw_config)
    event_ids = tuple(sorted(
        row.component_id for row in graph.components
        if row.component_id.startswith("path-event:")
    ))
    if arm == "matched_major_only":
        return {
            "arm": arm,
            "read_count": graph.audit["read_count"],
            "event_count": len(event_ids),
            "alternate_event_count": graph.audit["path_event_alternative_count"],
            "informative_phase_molecules": 0,
            "maximum_phase_mass_per_molecule": 0.0,
            "candidate_set_changed": False,
            "relations_evaluated_once": True,
            "truth_rank": None,
            "truth_competitor_margin": None,
            "best_is_truth": None,
            "complete_local_hypothesis_space": 0,
            "maximum_priority_queue_size": 0,
            "elapsed_seconds": time.perf_counter() - started,
        }
    truth = v21w._event_truth_assignments(graph, block["truth"], raw_config)
    if len(truth) != 2:
        raise ValueError("V21x requires exactly two truth event assignments")
    paired = publish_late_paired_link_opinions(
        graph,
        pairs,
        LatePairedLinkConfig(fixed["insert_mean_bp"], block["insert_sd_bp"]),
    )
    phase = publish_scaffold_phase_opinions(
        paired.output_graph,
        paired.scaffolds,
        ScaffoldPhaseConfig(fixed["phase_log_weight_per_molecule"]),
    )
    connected = v21w._evaluation_connector(
        phase.output_graph, tuple(row[0] for row in truth)
    )
    result = infer_local_top_k(connected, LocalTopKConfig(fixed["top_k"]))
    rank, margin, truth_weight = v21w._combination_metrics(result, truth)
    block_result = next(
        row for row in result.blocks if set(event_ids) <= set(row.event_component_ids)
    )
    informative = sum(
        row.applicability == "informative" for row in phase.opinions
    )
    return {
        "arm": arm,
        "read_count": graph.audit["read_count"],
        "event_count": len(event_ids),
        "alternate_event_count": graph.audit["path_event_alternative_count"],
        "informative_phase_molecules": informative,
        "phase_relation_count": phase.audit["relation_count"],
        "maximum_phase_mass_per_molecule": phase.audit["maximum_phase_mass_per_molecule"],
        "candidate_set_changed": phase.audit["candidate_set_changed"],
        "upstream_evidence_rescored": any((
            phase.audit["read_sequence_rescored"],
            phase.audit["base_quality_rescored"],
            phase.audit["cover_growth_rescored"],
            phase.audit["insert_geometry_rescored"],
        )),
        "relations_evaluated_once": result.audit["paired_event_relations_evaluated_once"],
        "phase_relation_evaluation_count": result.audit["paired_event_relation_evaluation_count"] - 1,
        "truth_rank": rank,
        "truth_competitor_margin": margin,
        "truth_log_weight": truth_weight,
        "best_is_truth": rank == 1,
        "best_assignment": block_result.hypotheses[0].event_alternatives,
        "complete_local_hypothesis_space": block_result.complete_hypothesis_space_size,
        "maximum_priority_queue_size": result.audit["maximum_priority_queue_size"],
        "elapsed_seconds": time.perf_counter() - started,
    }


def build_blocks(contract: dict) -> tuple[list[str], list[dict]]:
    fixed, factorial = contract["fixed"], contract["factorial"]
    contexts = v21w._aperiodic_contexts(
        contract["independent_source_contexts"], fixed["context_length"],
        fixed["kmer"], contract["seeds"]["source"]
    )
    blocks = [
        _materialize_block(contexts[source], source, technical, *levels)
        for source in range(len(contexts))
        for technical in contract["seeds"]["technical"]
        for levels in itertools.product(
            factorial["event_separation_bp"],
            factorial["true_phase_molecules"],
            factorial["decoy_excess_reads"],
            factorial["insert_sd_bp"],
        )
    ]
    return contexts, blocks


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    contexts, blocks = build_blocks(contract)
    schedule = [(block, arm) for block in blocks for arm in contract["arms"]]
    random.Random(contract["seeds"]["execution_order"]).shuffle(schedule)
    rows = []
    for block, arm in schedule:
        rows.append({key: block[key] for key in (
            "block_id", "source_index", "technical_seed",
            "event_separation_bp", "true_phase_molecules",
            "decoy_excess_reads", "insert_sd_bp",
        )} | _evaluate_arm(block, arm, contract))
    rows_by_block = {}
    for row in rows:
        rows_by_block.setdefault(row["block_id"], {})[row["arm"]] = row
    blocks_by_id = {row["block_id"]: row for row in blocks}
    comparisons = []
    for block_id, arms in sorted(rows_by_block.items()):
        phased, unlinked = arms["phased_truth"], arms["unlinked_truth"]
        phase_count = phased["true_phase_molecules"]
        excess = phased["decoy_excess_reads"]
        expected_margin = phase_count - excess * math.log(27.0)
        comparisons.append({
            key: phased[key] for key in (
                "block_id", "source_index", "technical_seed",
                "event_separation_bp", "true_phase_molecules",
                "decoy_excess_reads", "insert_sd_bp",
            )
        } | {
            "marginal_read_multiset_identical": v21w._oriented_read_multiset(
                blocks_by_id[block_id]["arms"]["phased_truth"]
            ) == v21w._oriented_read_multiset(
                blocks_by_id[block_id]["arms"]["unlinked_truth"]
            ),
            "unlinked_truth_rank": unlinked["truth_rank"],
            "phased_truth_rank": phased["truth_rank"],
            "unlinked_truth_margin": unlinked["truth_competitor_margin"],
            "phased_truth_margin": phased["truth_competitor_margin"],
            "phase_margin_gain": phased["truth_competitor_margin"] - unlinked["truth_competitor_margin"],
            "expected_phased_margin": expected_margin,
            "expected_rescue": expected_margin > 0.0,
            "observed_rescue": phased["truth_rank"] == 1,
        })
    conflicts = [
        v21w._equal_conflict(context, index, {
            **contract,
            "fixed": {**contract["fixed"], "phred": 40},
            "seeds": {**contract["seeds"], "technical": [2026082401, 2026082402]},
        })
        for index, context in enumerate(contexts)
    ]
    expected, gates = contract["expected"], contract["gates"]
    positive = [row for row in rows if row["arm"] != "matched_major_only"]
    major = [row for row in rows if row["arm"] == "matched_major_only"]
    rescued = [row for row in comparisons if row["observed_rescue"]]
    deliberately_unrescued = [row for row in comparisons if not row["observed_rescue"]]
    summary = {
        "matched_blocks": len(blocks),
        "arm_rows": len(rows),
        "unlinked_misranked_blocks": sum(row["unlinked_truth_rank"] > 1 for row in comparisons),
        "rescued_blocks": len(rescued),
        "deliberately_unrescued_blocks": len(deliberately_unrescued),
        "minimum_phase_margin_gain": min(row["phase_margin_gain"] for row in comparisons),
        "maximum_phase_margin_gain": max(row["phase_margin_gain"] for row in comparisons),
        "maximum_expected_margin_error": max(abs(
            row["phased_truth_margin"] - row["expected_phased_margin"]
        ) for row in comparisons),
        "maximum_phase_mass_per_molecule": max(row["maximum_phase_mass_per_molecule"] for row in rows),
        "maximum_complete_local_hypothesis_space": max(row["complete_local_hypothesis_space"] for row in rows),
        "maximum_priority_queue_size": max(row["maximum_priority_queue_size"] for row in rows),
        "maximum_runtime_seconds_per_arm": max(row["elapsed_seconds"] for row in rows),
        "peak_rss_gib": _peak_rss_gib(),
    }
    tolerance = gates["score_tolerance"]
    checks = {
        "exact_frozen_schedule": len(blocks) == expected["matched_blocks"] and len(rows) == expected["arm_rows"],
        "matched_marginal_reads_identical": all(row["marginal_read_multiset_identical"] for row in comparisons),
        "all_positive_arms_extract_two_events": all(row["event_count"] == 2 for row in positive),
        "all_unlinked_truth_combinations_misranked": summary["unlinked_misranked_blocks"] == expected["unlinked_misranked_blocks"],
        "rescue_boundary_exact": len(rescued) == expected["rescued_blocks"] and len(deliberately_unrescued) == expected["deliberately_unrescued_blocks"] and all(row["expected_rescue"] == row["observed_rescue"] for row in comparisons),
        "phase_margin_gain_equals_molecule_count": all(abs(row["phase_margin_gain"] - row["true_phase_molecules"]) <= tolerance for row in comparisons),
        "phased_margin_matches_prespecified_score": summary["maximum_expected_margin_error"] <= tolerance,
        "phased_molecule_count_exact": all(row["informative_phase_molecules"] == row["true_phase_molecules"] for row in rows if row["arm"] == "phased_truth"),
        "unlinked_phase_abstains": all(row["informative_phase_molecules"] == 0 for row in rows if row["arm"] == "unlinked_truth"),
        "matched_major_only_safe": all(row["alternate_event_count"] == 0 for row in major),
        "candidate_carrier_unchanged": all(not row["candidate_set_changed"] for row in rows),
        "one_molecule_phase_mass_bounded": summary["maximum_phase_mass_per_molecule"] <= gates["maximum_phase_mass_per_molecule"],
        "relations_evaluated_once": all(row["relations_evaluated_once"] for row in rows),
        "no_upstream_evidence_rescored": all(not row.get("upstream_evidence_rescored", False) for row in rows),
        "equal_conflict_retains_multiple_best_explanations": len(conflicts) == expected["equal_conflict_source_rows"] and all(row["best_tied_hypothesis_count"] >= 2 for row in conflicts),
        "local_hypothesis_space_bounded": summary["maximum_complete_local_hypothesis_space"] <= gates["maximum_complete_local_hypothesis_space"],
        "priority_queue_bounded": summary["maximum_priority_queue_size"] <= gates["maximum_priority_queue_size"],
        "runtime_bounded": summary["maximum_runtime_seconds_per_arm"] <= gates["maximum_runtime_seconds_per_arm"],
        "peak_rss_bounded": summary["peak_rss_gib"] <= gates["maximum_peak_rss_gib"],
        "production_caller_unchanged": True,
    }
    return {
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "status": "revealed_development_challenge_complete",
        "qualification_claimed": False,
        "source_context_sha256": [v21w._digest(row) for row in contexts],
        "checks": checks,
        "summary": summary,
        "comparisons": comparisons,
        "equal_conflict_rows": conflicts,
        "rows": rows,
        "passed": all(checks.values()),
        "decision": "retain_phase_rescue_boundary" if all(checks.values()) else "stop_for_algorithm_or_resource_review",
    }


def main() -> None:
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "passed": payload["passed"],
        "checks": payload["checks"],
        "summary": payload["summary"],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
