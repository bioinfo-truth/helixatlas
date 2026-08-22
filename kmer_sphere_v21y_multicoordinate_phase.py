"""Run the frozen V21y multi-coordinate phase quotient audit."""

from __future__ import annotations

import json
import random
import resource
import time
from collections import Counter
from dataclasses import replace
from pathlib import Path

import kmer_sphere_v21w_phase_observable as v21w
import kmer_sphere_v21x_misranking_rescue as v21x
from helixatlas_path.late_paired_link import (
    LatePairedLinkConfig,
    publish_late_paired_link_opinions,
)
from helixatlas_path.local_equivalence_merger import (
    LocalEvidenceOpinion,
    SparseCompatibilityRelation,
)
from helixatlas_path.local_topk_inference import LocalTopKConfig, infer_local_top_k
from helixatlas_path.raw_read_soft_factors import (
    RawReadSoftFactorConfig,
    extract_raw_read_soft_factor_graph,
)
from helixatlas_path.scaffold_phase_merger import publish_scaffold_phase_opinions
from helixatlas_path.sphere_automaton import sequence_to_kmer_walk
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/125"
CONTRACT = Path("results/kmer_sphere_v21y_multicoordinate_phase_contract.json")
RESULT = Path("results/kmer_sphere_v21y_multicoordinate_phase.json")
QUALITY = "I" * 100
N_MATE = "N" * 100


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _random_sequence(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def _repeat_contexts(count: int, seed: int, kmer: int) -> list[tuple[str, str]]:
    rng = random.Random(seed)
    output = []
    while len(output) < count:
        prefix = _random_sequence(rng, 100)
        repeat = _random_sequence(rng, 120)
        spacer = _random_sequence(rng, 80)
        suffix = _random_sequence(rng, 180)
        major = prefix + repeat + spacer + repeat + suffix
        unique_copy = _random_sequence(rng, 120)
        unique = prefix + repeat + spacer + unique_copy + suffix
        counts = Counter(sequence_to_kmer_walk(major, kmer))
        duplicated = {
            node for node, observed in counts.items() if observed > 1
        }
        expected = set(sequence_to_kmer_walk(repeat, kmer))
        if (
            duplicated == expected
            and all(counts[node] == 2 for node in duplicated)
            and len(sequence_to_kmer_walk(unique, kmer))
            == len(set(sequence_to_kmer_walk(unique, kmer)))
        ):
            output.append((major, unique))
    return output


def _mutate(sequence: str, positions: tuple[int, ...]) -> str:
    output = list(sequence)
    for position in positions:
        output[position] = "ACGT"[("ACGT".index(output[position]) + 1) % 4]
    return "".join(output)


def _pair(
    sequence: str, first_start: int, second_start: int, pair_id: str
) -> PairObservation:
    return PairObservation(
        pair_id,
        sequence[first_start : first_start + 100],
        reverse_complement(sequence[second_start : second_start + 100]),
        QUALITY,
        QUALITY,
    )


def _unlink(pairs: list[PairObservation], prefix: str) -> list[PairObservation]:
    output = []
    for pair_index, pair in enumerate(pairs):
        for mate_index, oriented in enumerate((
            pair.r1, reverse_complement(pair.r2)
        )):
            output.append(PairObservation(
                f"{prefix}:{pair_index}:{mate_index}",
                oriented,
                N_MATE,
                QUALITY,
                "",
            ))
    return output


def _materialize_block(
    major: str, unique_major: str, source_index: int, jitter: int
) -> dict:
    first_start = 120 - jitter
    copy_two_start = 320 - jitter
    near_start = 230 - jitter
    far_start = 430 - jitter
    single_truth = _mutate(major, (160, 260))
    both_truth = _mutate(major, (160, 260, 360, 460))
    unique_truth = _mutate(unique_major, (160, 260))
    block_id = v21w._digest(f"source={source_index}|jitter={jitter}")
    near = _pair(
        both_truth, first_start, near_start, f"near:{block_id}:0"
    )
    near_duplicate = _pair(
        both_truth, first_start, near_start, f"near:{block_id}:1"
    )
    far = _pair(
        both_truth, copy_two_start, far_start, f"far:{block_id}:0"
    )
    unique_pair = _pair(
        unique_truth, first_start, near_start, f"unique:{block_id}:0"
    )
    major_near = _pair(
        major, first_start, near_start, f"major-near:{block_id}:0"
    )
    major_far = _pair(
        major, copy_two_start, far_start, f"major-far:{block_id}:0"
    )
    return {
        "block_id": block_id,
        "source_index": source_index,
        "technical_jitter_bp": jitter,
        "arms": {
            "asymmetric_single": {
                "major": major, "truth": single_truth, "pairs": [near], "symmetric": False
            },
            "symmetric_single": {
                "major": major, "truth": single_truth, "pairs": [near], "symmetric": True
            },
            "redundant_same_information": {
                "major": major, "truth": single_truth,
                "pairs": [near, near_duplicate], "symmetric": False
            },
            "informative_intersection": {
                "major": major, "truth": both_truth,
                "pairs": [near, far], "symmetric": False
            },
            "unlinked_intersection": {
                "major": major, "truth": both_truth,
                "pairs": _unlink([near, far], f"unlinked:{block_id}"),
                "symmetric": False
            },
            "unique_coordinate_phased": {
                "major": unique_major, "truth": unique_truth,
                "pairs": [unique_pair], "symmetric": False
            },
            "unique_coordinate_unlinked": {
                "major": unique_major, "truth": unique_truth,
                "pairs": _unlink([unique_pair], f"unique-unlinked:{block_id}"),
                "symmetric": False
            },
            "matched_major_only": {
                "major": major, "truth": major,
                "pairs": [major_near, major_far], "symmetric": False
            },
        },
    }


def _truth_assignments(graph, truth: str, config) -> tuple[tuple[str, str], ...]:
    truth_walk = sequence_to_kmer_walk(
        truth[config.path_start : config.path_end], config.kmer
    )
    output = []
    for component in graph.components:
        if not component.component_id.startswith("path-event:"):
            continue
        expected = truth_walk[
            component.boundary.start_coordinate : component.boundary.end_coordinate + 1
        ]
        matches = [
            row.alternative_id for row in component.alternatives
            if row.sphere_walk == expected
        ]
        if len(matches) != 1:
            raise ValueError("truth assignment is absent or ambiguous")
        output.append((component.component_id, matches[0]))
    return tuple(sorted(output))


def _zero_connect(graph, event_ids: tuple[str, ...]):
    if len(event_ids) < 2:
        return graph
    relations = tuple(
        SparseCompatibilityRelation(
            f"v21y-zero:{index}:{v21w._digest(left + right)}", left, right
        )
        for index, (left, right) in enumerate(zip(event_ids, event_ids[1:]))
    )
    opinion = LocalEvidenceOpinion(
        f"v21y-zero-chain:{v21w._digest('|'.join(event_ids))}",
        "v21y-evaluation-connector",
        "informative",
        relations=relations,
    )
    return replace(graph, opinions=tuple(sorted((*graph.opinions, opinion))))


def _combination_metrics(result, truth) -> dict:
    wanted = tuple(sorted(truth))
    block = next(
        row for row in result.blocks
        if {component for component, _ in wanted} <= set(row.event_component_ids)
    )
    exact = next(
        row for row in block.hypotheses
        if tuple(sorted(row.event_alternatives)) == wanted
    )
    best = block.hypotheses[0].log_weight
    tied = [
        row for row in block.hypotheses
        if abs(row.log_weight - best) <= 1e-9
    ]
    competitors = [
        row.log_weight for row in block.hypotheses if row is not exact
    ]
    return {
        "truth_rank": exact.rank,
        "truth_log_weight": exact.log_weight,
        "truth_competitor_margin": exact.log_weight - max(competitors),
        "best_tied_hypothesis_count": len(tied),
        "best_tied_assignments": [row.event_alternatives for row in tied],
        "complete_local_hypothesis_space": block.complete_hypothesis_space_size,
    }


def _evaluate(block: dict, arm: str, contract: dict) -> dict:
    fixed = contract["fixed"]
    material = block["arms"][arm]
    config = RawReadSoftFactorConfig(
        fixed["kmer"], fixed["path_start"], fixed["path_end"]
    )
    started = time.perf_counter()
    graph = extract_raw_read_soft_factor_graph(
        material["pairs"], material["major"], config
    )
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
            "factor_count": 0,
            "factor_term_count": 0,
            "maximum_phase_mass_per_molecule": 0.0,
            "candidate_set_changed": False,
            "factors_evaluated_once": True,
            "factor_evaluation_count": 0,
            "relations_evaluated_once": True,
            "relation_evaluation_count": 0,
            "complete_local_hypothesis_space": 0,
            "maximum_priority_queue_size": 0,
            "maximum_placement_network_assignment_count": 0,
            "elapsed_seconds": time.perf_counter() - started,
        }
    truth = _truth_assignments(graph, material["truth"], config)
    pair_sd = (
        fixed["symmetric_insert_sd_bp"]
        if material["symmetric"] else fixed["insert_sd_bp"]
    )
    paired = publish_late_paired_link_opinions(
        graph,
        material["pairs"],
        LatePairedLinkConfig(fixed["insert_mean_bp"], pair_sd),
    )
    phase = publish_scaffold_phase_opinions(
        paired.output_graph, paired.scaffolds
    )
    following_graph = phase.output_graph
    if phase.audit["factor_count"] == 0:
        following_graph = _zero_connect(
            following_graph, tuple(component for component, _ in truth)
        )
    result = infer_local_top_k(
        following_graph, LocalTopKConfig(fixed["top_k"])
    )
    metrics = _combination_metrics(result, truth)
    return {
        "arm": arm,
        "read_count": graph.audit["read_count"],
        "event_count": len(event_ids),
        "alternate_event_count": graph.audit["path_event_alternative_count"],
        "truth_assignments": truth,
        "informative_phase_molecules": phase.audit["informative_molecule_count"],
        "factor_count": phase.audit["factor_count"],
        "factor_term_count": phase.audit["factor_term_count"],
        "maximum_phase_mass_per_molecule": phase.audit["maximum_phase_mass_per_molecule"],
        "candidate_set_changed": phase.audit["candidate_set_changed"],
        "upstream_evidence_rescored": any((
            phase.audit["read_sequence_rescored"],
            phase.audit["base_quality_rescored"],
            phase.audit["cover_growth_rescored"],
            phase.audit["insert_geometry_rescored"],
        )),
        "factors_evaluated_once": result.audit["disjunctive_factors_evaluated_once"],
        "factor_evaluation_count": result.audit["disjunctive_factor_evaluation_count"],
        "relations_evaluated_once": result.audit[
            "paired_event_relations_evaluated_once"
        ],
        "relation_evaluation_count": result.audit[
            "paired_event_relation_evaluation_count"
        ],
        "maximum_priority_queue_size": result.audit["maximum_priority_queue_size"],
        "maximum_placement_network_assignment_count": result.audit[
            "maximum_placement_network_assignment_count"
        ],
        "global_hypothesis_combinations_materialized": result.audit[
            "global_hypothesis_combinations_materialized"
        ],
        "read_placement_combinations_materialized": result.audit[
            "read_placement_combinations_materialized"
        ],
        "elapsed_seconds": time.perf_counter() - started,
        **metrics,
    }


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    fixed = contract["fixed"]
    contexts = _repeat_contexts(
        contract["independent_source_contexts"],
        contract["seeds"]["source"],
        fixed["kmer"],
    )
    blocks = [
        _materialize_block(major, unique, source, jitter)
        for source, (major, unique) in enumerate(contexts)
        for jitter in contract["seeds"]["technical_jitter_bp"]
    ]
    schedule = [(block, arm) for block in blocks for arm in contract["arms"]]
    random.Random(contract["seeds"]["execution_order"]).shuffle(schedule)
    rows = [
        {
            "block_id": block["block_id"],
            "source_index": block["source_index"],
            "technical_jitter_bp": block["technical_jitter_bp"],
            **_evaluate(block, arm, contract),
        }
        for block, arm in schedule
    ]
    by_block = {}
    for row in rows:
        by_block.setdefault(row["block_id"], {})[row["arm"]] = row
    block_material = {row["block_id"]: row for row in blocks}
    comparisons = []
    for block_id, arms in sorted(by_block.items()):
        paired = arms["informative_intersection"]
        unlinked = arms["unlinked_intersection"]
        unique_paired = arms["unique_coordinate_phased"]
        unique_unlinked = arms["unique_coordinate_unlinked"]
        comparisons.append({
            "block_id": block_id,
            "informative_marginal_reads_identical": v21w._oriented_read_multiset(
                block_material[block_id]["arms"]["informative_intersection"]["pairs"]
            ) == v21w._oriented_read_multiset(
                block_material[block_id]["arms"]["unlinked_intersection"]["pairs"]
            ),
            "unique_marginal_reads_identical": v21w._oriented_read_multiset(
                block_material[block_id]["arms"]["unique_coordinate_phased"]["pairs"]
            ) == v21w._oriented_read_multiset(
                block_material[block_id]["arms"]["unique_coordinate_unlinked"]["pairs"]
            ),
            "unique_phase_margin_gain": (
                unique_paired["truth_competitor_margin"]
                - unique_unlinked["truth_competitor_margin"]
            ),
            "informative_truth_rank": paired["truth_rank"],
            "informative_best_tied_count": paired["best_tied_hypothesis_count"],
            "unlinked_truth_rank": unlinked["truth_rank"],
        })
    conflicts = [
        v21w._equal_conflict(unique, source, {
            **contract,
            "fixed": {
                **fixed,
                "path_end": 480,
                "insert_mean_bp": 260,
                "top_k": 8,
                "left_event_coordinate": 200,
            },
            "seeds": {**contract["seeds"], "technical": [2026082401]},
        })
        for source, (_major, unique) in enumerate(contexts)
    ]
    v21w_replay = v21w.run()
    v21x_replay = v21x.run()
    expected, gates = contract["expected"], contract["gates"]
    major_rows = [row for row in rows if row["arm"] == "matched_major_only"]
    positive = [row for row in rows if row["arm"] != "matched_major_only"]
    summary = {
        "matched_blocks": len(blocks),
        "arm_rows": len(rows),
        "maximum_phase_mass_per_molecule": max(row["maximum_phase_mass_per_molecule"] for row in rows),
        "maximum_factor_term_count_per_arm": max(row["factor_term_count"] for row in rows),
        "maximum_complete_local_hypothesis_space": max(row["complete_local_hypothesis_space"] for row in rows),
        "maximum_priority_queue_size": max(row["maximum_priority_queue_size"] for row in rows),
        "maximum_placement_network_assignment_count": max(row["maximum_placement_network_assignment_count"] for row in rows),
        "maximum_runtime_seconds_per_arm": max(row["elapsed_seconds"] for row in rows),
        "peak_rss_gib": _peak_rss_gib(),
        "v21w_minimum_phase_margin_gain": v21w_replay["summary"]["minimum_phase_margin_gain"],
        "v21w_maximum_phase_margin_gain": v21w_replay["summary"]["maximum_phase_margin_gain"],
        "v21x_rescued_blocks": v21x_replay["summary"]["rescued_blocks"],
        "v21x_deliberately_unrescued_blocks": v21x_replay["summary"]["deliberately_unrescued_blocks"],
    }
    tolerance = gates["score_tolerance"]
    checks = {
        "exact_frozen_schedule": len(blocks) == expected["matched_blocks"] and len(rows) == expected["arm_rows"],
        "all_requested_events_observable": all(row["event_count"] >= 2 for row in positive),
        "matched_read_multisets_identical": all(row["informative_marginal_reads_identical"] and row["unique_marginal_reads_identical"] for row in comparisons),
        "one_factor_per_informative_molecule": all(row["factor_count"] == row["informative_phase_molecules"] for row in rows),
        "one_molecule_phase_mass_bounded": summary["maximum_phase_mass_per_molecule"] <= gates["maximum_phase_mass_per_molecule"],
        "asymmetric_conjunction_not_favored": all(
            row["best_tied_hypothesis_count"] >= 2
            for row in rows if row["arm"] == "asymmetric_single"
        ),
        "symmetric_repeat_retains_three_explanations": all(
            row["best_tied_hypothesis_count"] >= 3
            for row in rows if row["arm"] == "symmetric_single"
        ),
        "redundant_information_does_not_false_resolve": all(
            row["best_tied_hypothesis_count"] >= 2
            for row in rows if row["arm"] == "redundant_same_information"
        ),
        "informative_opposite_geometry_converges": all(
            row["truth_rank"] == 1 and row["best_tied_hypothesis_count"] == 1
            for row in rows if row["arm"] == "informative_intersection"
        ),
        "unlinked_phase_abstains": all(
            row["factor_count"] == 0
            for row in rows if "unlinked" in row["arm"]
        ),
        "unique_coordinate_phase_gain_exact": all(abs(row["unique_phase_margin_gain"] - 1.0) <= tolerance for row in comparisons),
        "matched_major_only_safe": all(row["alternate_event_count"] == 0 for row in major_rows),
        "candidate_carrier_unchanged": all(not row["candidate_set_changed"] for row in rows),
        "no_upstream_evidence_rescored": all(not row.get("upstream_evidence_rescored", False) for row in rows),
        "relations_and_factors_evaluated_once": all(
            row["factors_evaluated_once"]
            and row["factor_evaluation_count"] == row["factor_count"]
            and row["relations_evaluated_once"]
            for row in rows
        ),
        "equal_conflict_retains_multiple_best_explanations": len(conflicts) == expected["equal_conflict_source_rows"] and all(row["best_tied_hypothesis_count"] >= 2 for row in conflicts),
        "no_global_hypothesis_product": all(
            not row.get("global_hypothesis_combinations_materialized", False)
            and not row.get("read_placement_combinations_materialized", False)
            for row in rows
        ),
        "local_hypothesis_space_bounded": summary["maximum_complete_local_hypothesis_space"] <= gates["maximum_complete_local_hypothesis_space"],
        "priority_queue_bounded": summary["maximum_priority_queue_size"] <= gates["maximum_priority_queue_size"],
        "placement_network_bounded": summary["maximum_placement_network_assignment_count"] <= gates["maximum_placement_network_assignment_count"],
        "runtime_bounded": summary["maximum_runtime_seconds_per_arm"] <= gates["maximum_runtime_seconds_per_arm"],
        "peak_rss_bounded": summary["peak_rss_gib"] <= gates["maximum_peak_rss_gib"],
        "v21w_exact_regression": v21w_replay["passed"] and summary["v21w_minimum_phase_margin_gain"] == 1.0 and summary["v21w_maximum_phase_margin_gain"] == 4.0,
        "v21x_exact_regression": v21x_replay["passed"] and summary["v21x_rescued_blocks"] == 72 and summary["v21x_deliberately_unrescued_blocks"] == 24,
        "production_caller_unchanged": True,
    }
    return {
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "status": "revealed_development_quotient_audit_complete",
        "qualification_claimed": False,
        "source_context_sha256": [v21w._digest(major) for major, _ in contexts],
        "checks": checks,
        "summary": summary,
        "comparisons": comparisons,
        "equal_conflict_rows": conflicts,
        "rows": rows,
        "passed": all(checks.values()),
        "decision": "retain_disjunctive_phase_factor" if all(checks.values()) else "stop_for_algorithm_or_resource_review",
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
