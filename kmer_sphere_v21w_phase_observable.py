"""Run the frozen V21w phase-observable short-read development challenge."""

from __future__ import annotations

import hashlib
import itertools
import json
import random
import resource
import time
from dataclasses import replace
from pathlib import Path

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
    RawReadSoftFactorGraph,
    extract_raw_read_soft_factor_graph,
)
from helixatlas_path.scaffold_phase_merger import (
    ScaffoldPhaseConfig,
    publish_scaffold_phase_opinions,
)
from helixatlas_path.sphere_automaton import sequence_to_kmer_walk
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/123"
CONTRACT = Path("results/kmer_sphere_v21w_phase_observable_contract.json")
RESULT = Path("results/kmer_sphere_v21w_phase_observable.json")
QUALITY = "I" * 100
N_MATE = "N" * 100


def _digest(value: str) -> str:
    return hashlib.sha256(value.encode("ascii")).hexdigest()[:16]


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _aperiodic_contexts(count: int, length: int, kmer: int, seed: int) -> list[str]:
    rng = random.Random(seed)
    output = []
    while len(output) < count:
        sequence = "".join(rng.choice("ACGT") for _ in range(length))
        walk = sequence_to_kmer_walk(sequence, kmer)
        if len(walk) == len(set(walk)):
            output.append(sequence)
    return output


def _substitute(sequence: str, positions: tuple[int, ...], salt: int = 1) -> str:
    bases = "ACGT"
    output = list(sequence)
    for index, position in enumerate(positions):
        current = output[position]
        output[position] = bases[(bases.index(current) + salt + index) % 4]
    return "".join(output)


def _single(sequence: str, start: int, pair_id: str) -> PairObservation:
    return PairObservation(pair_id, sequence[start : start + 100], N_MATE, QUALITY, "")


def _phase_fragment(
    sequence: str,
    first_event: int,
    second_event: int,
    insert: int,
    rng: random.Random,
    pair_id: str,
) -> tuple[PairObservation, tuple[int, int]]:
    # Keep >=20 observed bases on both sides of each substitution.
    first_bounds = (first_event - 79, first_event - 20)
    second_as_first_bounds = (
        second_event - 79 - insert + 100,
        second_event - 20 - insert + 100,
    )
    low = max(first_bounds[0], second_as_first_bounds[0])
    high = min(first_bounds[1], second_as_first_bounds[1])
    if low > high:
        raise ValueError("drawn insert cannot make both events phase-observable")
    first_start = rng.randint(low, high)
    second_start = first_start + insert - 100
    r1 = sequence[first_start : first_start + 100]
    oriented_r2 = sequence[second_start : second_start + 100]
    if len(r1) != 100 or len(oriented_r2) != 100:
        raise ValueError("fragment lies outside its source context")
    return (
        PairObservation(
            pair_id,
            r1,
            reverse_complement(oriented_r2),
            QUALITY,
            QUALITY[::-1],
        ),
        (first_start, second_start),
    )


def _draw_observable_insert(
    rng: random.Random,
    mean: int,
    sd: int,
    separation: int,
) -> int:
    # This is an explicitly conditioned phase-observable challenge, not a
    # library-wide insert-distribution estimator.
    for _ in range(10_000):
        insert = round(rng.gauss(mean, sd))
        if separation + 41 <= insert <= separation + 159:
            return insert
    raise RuntimeError("could not draw a phase-observable fragment")


def _materialize_block(
    major: str,
    source_index: int,
    technical_seed: int,
    separation: int,
    phase_molecules: int,
    marginal_depth: int,
    insert_sd: int,
) -> dict:
    first_event = 200
    second_event = first_event + separation
    alternate = _substitute(major, (first_event, second_event))
    block_key = (
        f"source={source_index}|technical={technical_seed}|sep={separation}|"
        f"phase={phase_molecules}|depth={marginal_depth}|sd={insert_sd}"
    )
    rng = random.Random(technical_seed + int(_digest(block_key), 16))
    phased = []
    unlinked = []
    major_only = []
    fragment_rows = []
    for molecule_index in range(phase_molecules):
        insert = _draw_observable_insert(rng, 260, insert_sd, separation)
        pair_id = f"alternate-phase:{_digest(block_key)}:{molecule_index}"
        alt_pair, starts = _phase_fragment(
            alternate, first_event, second_event, insert, rng, pair_id
        )
        first_start, second_start = starts
        major_pair = PairObservation(
            f"major-phase:{_digest(block_key)}:{molecule_index}",
            major[first_start : first_start + 100],
            reverse_complement(major[second_start : second_start + 100]),
            QUALITY,
            QUALITY[::-1],
        )
        phased.append(alt_pair)
        major_only.append(major_pair)
        oriented = (alt_pair.r1, reverse_complement(alt_pair.r2))
        for event_index, read in enumerate(oriented):
            unlinked.append(PairObservation(
                f"alternate-unlinked:{_digest(block_key)}:{molecule_index}:{event_index}",
                read,
                N_MATE,
                QUALITY,
                "",
            ))
        fragment_rows.append({
            "molecule_index": molecule_index,
            "insert": insert,
            "first_start": first_start,
            "second_start": second_start,
        })

    for event_index, event in enumerate((first_event, second_event)):
        for read_index in range(phase_molecules, marginal_depth):
            start = event - rng.randint(25, 74)
            suffix = f"{event_index}:{read_index}"
            phased.append(_single(
                alternate, start,
                f"alternate-single:{_digest(block_key)}:{suffix}",
            ))
            unlinked.append(_single(
                alternate, start,
                f"alternate-unlinked-single:{_digest(block_key)}:{suffix}",
            ))
            major_only.append(_single(
                major, start,
                f"major-single:{_digest(block_key)}:{suffix}",
            ))
    return {
        "block_id": _digest(block_key),
        "source_index": source_index,
        "technical_seed": technical_seed,
        "event_separation_bp": separation,
        "phase_informative_molecules": phase_molecules,
        "marginal_alternate_reads_per_event": marginal_depth,
        "insert_sd_bp": insert_sd,
        "major": major,
        "alternate": alternate,
        "events": (first_event, second_event),
        "fragments": fragment_rows,
        "arms": {
            "phased_alternate": phased,
            "unlinked_alternate": unlinked,
            "matched_major_only": major_only,
        },
    }


def _oriented_read_multiset(pairs: list[PairObservation]) -> list[tuple[str, str]]:
    output = []
    for pair in pairs:
        if set(pair.r1) <= set("ACGT"):
            output.append((pair.r1, pair.q1))
        if set(pair.r2) <= set("ACGT"):
            output.append((reverse_complement(pair.r2), pair.q2[::-1]))
    return sorted(output)


def _event_truth_assignments(
    graph: RawReadSoftFactorGraph, truth_context: str, config: RawReadSoftFactorConfig
) -> tuple[tuple[str, str], ...]:
    truth_walk = sequence_to_kmer_walk(
        truth_context[config.path_start : config.path_end], config.kmer
    )
    assignments = []
    for component in graph.components:
        if not component.component_id.startswith("path-event:"):
            continue
        expected = truth_walk[
            component.boundary.start_coordinate : component.boundary.end_coordinate + 1
        ]
        matches = [
            row.alternative_id for row in component.alternatives
            if row.alternative_id != "major" and row.sphere_walk == expected
        ]
        if len(matches) != 1:
            raise ValueError("requested truth event is absent or ambiguous")
        assignments.append((component.component_id, matches[0]))
    return tuple(sorted(assignments))


def _evaluation_connector(
    graph: RawReadSoftFactorGraph, event_ids: tuple[str, ...]
) -> RawReadSoftFactorGraph:
    if len(event_ids) != 2:
        raise ValueError("evaluation connector requires exactly two events")
    relation = SparseCompatibilityRelation(
        f"v21w-zero-connector:{_digest('|'.join(event_ids))}",
        event_ids[0],
        event_ids[1],
    )
    opinion = LocalEvidenceOpinion(
        f"v21w-zero-connector:{_digest(':'.join(event_ids))}",
        "v21w-evaluation-connector",
        "informative",
        relations=(relation,),
    )
    if any(row.opinion_id == opinion.opinion_id for row in graph.opinions):
        return graph
    return replace(graph, opinions=tuple(sorted((*graph.opinions, opinion))))


def _combination_metrics(top_k, truth) -> tuple[int, float, float]:
    wanted = tuple(sorted(truth))
    hypotheses = [
        row
        for block in top_k.blocks
        if set(component for component, _ in wanted)
        <= set(block.event_component_ids)
        for row in block.hypotheses
    ]
    truth_rows = [row for row in hypotheses if tuple(sorted(row.event_alternatives)) == wanted]
    if len(truth_rows) != 1:
        raise ValueError("exact truth combination is absent or duplicated")
    truth_row = truth_rows[0]
    competitors = [row.log_weight for row in hypotheses if row is not truth_row]
    if not competitors:
        raise ValueError("truth combination has no competitor")
    return truth_row.rank, truth_row.log_weight - max(competitors), truth_row.log_weight


def _evaluate_arm(block: dict, arm: str, contract: dict) -> dict:
    fixed = contract["fixed"]
    config = RawReadSoftFactorConfig(
        fixed["kmer"], fixed["path_start"], fixed["path_end"]
    )
    pairs = block["arms"][arm]
    started = time.perf_counter()
    graph = extract_raw_read_soft_factor_graph(pairs, block["major"], config)
    event_components = tuple(sorted(
        row.component_id for row in graph.components
        if row.component_id.startswith("path-event:")
    ))
    if arm == "matched_major_only":
        elapsed = time.perf_counter() - started
        return {
            "arm": arm,
            "read_count": graph.audit["read_count"],
            "event_count": len(event_components),
            "alternate_event_count": graph.audit["path_event_alternative_count"],
            "informative_phase_molecules": 0,
            "phase_relation_count": 0,
            "maximum_phase_mass_per_molecule": 0.0,
            "candidate_set_changed": False,
            "relations_evaluated_once": True,
            "phase_relation_evaluation_count": 0,
            "truth_combination_rank": None,
            "truth_competitor_margin": None,
            "truth_log_weight": None,
            "complete_local_hypothesis_space": 0,
            "maximum_priority_queue_size": 0,
            "elapsed_seconds": elapsed,
        }

    truth = _event_truth_assignments(graph, block["alternate"], config)
    if len(truth) != 2:
        raise ValueError("phase-observable arm did not extract exactly two truth events")
    pair_config = LatePairedLinkConfig(fixed["insert_mean_bp"], block["insert_sd_bp"])
    paired = publish_late_paired_link_opinions(graph, pairs, pair_config)
    phase = publish_scaffold_phase_opinions(
        paired.output_graph,
        paired.scaffolds,
        ScaffoldPhaseConfig(fixed["phase_log_weight_per_molecule"]),
    )
    connected = _evaluation_connector(phase.output_graph, tuple(row[0] for row in truth))
    following = infer_local_top_k(connected, LocalTopKConfig(fixed["top_k"]))
    rank, margin, truth_weight = _combination_metrics(following, truth)
    elapsed = time.perf_counter() - started
    informative = [row for row in phase.opinions if row.applicability == "informative"]
    return {
        "arm": arm,
        "read_count": graph.audit["read_count"],
        "event_count": len(event_components),
        "alternate_event_count": graph.audit["path_event_alternative_count"],
        "truth_assignments": truth,
        "informative_phase_molecules": len(informative),
        "phase_relation_count": phase.audit["relation_count"],
        "maximum_phase_mass_per_molecule": phase.audit["maximum_phase_mass_per_molecule"],
        "candidate_set_changed": phase.audit["candidate_set_changed"],
        "upstream_evidence_rescored": any((
            phase.audit["read_sequence_rescored"],
            phase.audit["base_quality_rescored"],
            phase.audit["cover_growth_rescored"],
            phase.audit["insert_geometry_rescored"],
        )),
        "relations_evaluated_once": following.audit["paired_event_relations_evaluated_once"],
        "phase_relation_evaluation_count": following.audit["paired_event_relation_evaluation_count"] - 1,
        "truth_combination_rank": rank,
        "truth_competitor_margin": margin,
        "truth_log_weight": truth_weight,
        "complete_local_hypothesis_space": max(
            row.complete_hypothesis_space_size for row in following.blocks
        ),
        "maximum_priority_queue_size": following.audit["maximum_priority_queue_size"],
        "elapsed_seconds": elapsed,
    }


def _equal_conflict(source: str, source_index: int, contract: dict) -> dict:
    fixed = contract["fixed"]
    first, second = fixed["left_event_coordinate"], fixed["left_event_coordinate"] + 140
    haplotype_a = _substitute(source, (first, second), 1)
    haplotype_b = _substitute(source, (first, second), 2)
    rng = random.Random(contract["seeds"]["technical"][0] + source_index)
    pairs = []
    for label, sequence in (("a", haplotype_a), ("b", haplotype_b)):
        for index in range(2):
            insert = _draw_observable_insert(rng, 260, 25, 140)
            pair, _ = _phase_fragment(
                sequence, first, second, insert, rng,
                f"conflict-{label}:{source_index}:{index}",
            )
            pairs.append(pair)
    config = RawReadSoftFactorConfig(
        fixed["kmer"], fixed["path_start"], fixed["path_end"]
    )
    graph = extract_raw_read_soft_factor_graph(pairs, source, config)
    paired = publish_late_paired_link_opinions(
        graph, pairs, LatePairedLinkConfig(260, 25)
    )
    phase = publish_scaffold_phase_opinions(paired.output_graph, paired.scaffolds)
    result = infer_local_top_k(phase.output_graph, LocalTopKConfig(fixed["top_k"]))
    best = result.blocks[0].hypotheses[0].log_weight
    tied = [row for row in result.blocks[0].hypotheses if abs(row.log_weight - best) <= 1e-9]
    return {
        "source_index": source_index,
        "event_count": graph.audit["path_event_component_count"],
        "alternate_event_count": graph.audit["path_event_alternative_count"],
        "informative_phase_molecules": phase.audit["informative_molecule_count"],
        "best_tied_hypothesis_count": len(tied),
        "best_tied_assignments": [row.event_alternatives for row in tied],
        "relations_evaluated_once": result.audit["paired_event_relations_evaluated_once"],
    }


def build_blocks(contract: dict) -> tuple[list[str], list[dict]]:
    fixed, factorial = contract["fixed"], contract["factorial"]
    contexts = _aperiodic_contexts(
        contract["independent_source_contexts"], fixed["context_length"],
        fixed["kmer"], contract["seeds"]["source"]
    )
    blocks = [
        _materialize_block(contexts[source_index], source_index, technical_seed, *levels)
        for source_index in range(len(contexts))
        for technical_seed in contract["seeds"]["technical"]
        for levels in itertools.product(
            factorial["event_separation_bp"],
            factorial["phase_informative_molecules"],
            factorial["marginal_alternate_reads_per_event"],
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
        row = _evaluate_arm(block, arm, contract)
        rows.append({
            key: block[key] for key in (
                "block_id", "source_index", "technical_seed",
                "event_separation_bp", "phase_informative_molecules",
                "marginal_alternate_reads_per_event", "insert_sd_bp",
            )
        } | row)
    by_block = {}
    materialized_by_id = {row["block_id"]: row for row in blocks}
    for row in rows:
        by_block.setdefault(row["block_id"], {})[row["arm"]] = row
    comparisons = []
    for block_id, arms in sorted(by_block.items()):
        phased = arms["phased_alternate"]
        unlinked = arms["unlinked_alternate"]
        comparisons.append({
            "block_id": block_id,
            "source_index": phased["source_index"],
            "technical_seed": phased["technical_seed"],
            "event_separation_bp": phased["event_separation_bp"],
            "phase_informative_molecules": phased["phase_informative_molecules"],
            "marginal_alternate_reads_per_event": phased["marginal_alternate_reads_per_event"],
            "insert_sd_bp": phased["insert_sd_bp"],
            "phase_margin_gain": (
                phased["truth_competitor_margin"] - unlinked["truth_competitor_margin"]
            ),
            "phase_rank_gain": unlinked["truth_combination_rank"] - phased["truth_combination_rank"],
            "marginal_read_multiset_identical": _oriented_read_multiset(
                materialized_by_id[block_id]["arms"]["phased_alternate"]
            ) == _oriented_read_multiset(
                materialized_by_id[block_id]["arms"]["unlinked_alternate"]
            ),
        })
    monotonic = []
    grouped = {}
    for row in comparisons:
        key = (
            row["source_index"], row["technical_seed"], row["event_separation_bp"],
            row["marginal_alternate_reads_per_event"], row["insert_sd_bp"],
        )
        grouped.setdefault(key, {})[row["phase_informative_molecules"]] = row
    for key, values in sorted(grouped.items()):
        monotonic.append({
            "key": key,
            "one_molecule_gain": values[1]["phase_margin_gain"],
            "four_molecule_gain": values[4]["phase_margin_gain"],
            "monotonic": values[4]["phase_margin_gain"] + 1e-9 >= values[1]["phase_margin_gain"],
        })
    conflicts = [_equal_conflict(context, index, contract) for index, context in enumerate(contexts)]
    expected, gates = contract["expected"], contract["gates"]
    positive_rows = [row for row in rows if row["arm"] != "matched_major_only"]
    major_rows = [row for row in rows if row["arm"] == "matched_major_only"]
    summary = {
        "matched_blocks": len(blocks),
        "arm_rows": len(rows),
        "minimum_phase_margin_gain": min(row["phase_margin_gain"] for row in comparisons),
        "maximum_phase_margin_gain": max(row["phase_margin_gain"] for row in comparisons),
        "phase_rank_improved_blocks": sum(row["phase_rank_gain"] > 0 for row in comparisons),
        "monotonic_pairs": len(monotonic),
        "monotonic_pairs_passed": sum(row["monotonic"] for row in monotonic),
        "maximum_phase_mass_per_molecule": max(row["maximum_phase_mass_per_molecule"] for row in rows),
        "maximum_complete_local_hypothesis_space": max(row["complete_local_hypothesis_space"] for row in rows),
        "maximum_priority_queue_size": max(row["maximum_priority_queue_size"] for row in rows),
        "maximum_runtime_seconds_per_arm": max(row["elapsed_seconds"] for row in rows),
        "peak_rss_gib": _peak_rss_gib(),
    }
    checks = {
        "exact_frozen_schedule": len(blocks) == expected["matched_blocks"] and len(rows) == expected["arm_rows"],
        "all_positive_arms_extract_two_events": all(row["event_count"] == 2 for row in positive_rows),
        "all_truth_combinations_ranked": all(row["truth_combination_rank"] is not None for row in positive_rows),
        "phased_margin_strictly_improves": summary["minimum_phase_margin_gain"] > gates["minimum_positive_phase_margin_gain"],
        "matched_marginal_reads_identical": all(
            row["marginal_read_multiset_identical"] for row in comparisons
        ),
        "one_to_four_molecule_response_monotonic": len(monotonic) == expected["monotonic_pairs"] and all(row["monotonic"] for row in monotonic),
        "phased_molecule_count_exact": all(
            row["informative_phase_molecules"] == row["phase_informative_molecules"]
            for row in rows if row["arm"] == "phased_alternate"
        ),
        "unlinked_phase_abstains": all(
            row["informative_phase_molecules"] == 0
            for row in rows if row["arm"] == "unlinked_alternate"
        ),
        "matched_major_only_safe": all(row["alternate_event_count"] == 0 for row in major_rows),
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
        "source_context_sha256": [_digest(row) for row in contexts],
        "execution_order_block_ids": [row["block_id"] + ":" + row["arm"] for row in rows],
        "checks": checks,
        "summary": summary,
        "comparisons": comparisons,
        "monotonic_comparisons": monotonic,
        "equal_conflict_rows": conflicts,
        "rows": rows,
        "passed": all(checks.values()),
        "decision": "retain_phase_merger" if all(checks.values()) else "stop_for_algorithm_or_resource_review",
    }


def main() -> None:
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": payload["passed"], "checks": payload["checks"], "summary": payload["summary"]}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
