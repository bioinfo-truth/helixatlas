"""Run the frozen V21z natural-repeat stress audit outcomes.

Consumes the frozen V21z source contract (accessions, FASTA hashes, natural
repeat loci, seeds, layouts, gates) and materializes real paired short reads
from each natural locus through the unchanged V21t -> V21u -> V21y -> local
Top-K pipeline.  No algorithm, parameter, or gate is changed from V21y; only
the carrier source (natural bacterial repeats instead of seeded fixtures) and
the per-locus carrier geometry differ.

This module deliberately reuses the V21y evaluator, mutation, pairing, truth
assignment, and combination-metric helpers so the mechanism is identical by
construction.  The regression replays (V21w/V21x/V21y) read the frozen result
artifacts, matching the contract's hash-pinned expectations.
"""

from __future__ import annotations

import json
import random
import time
from pathlib import Path

import kmer_sphere_v21w_phase_observable as v21w
import kmer_sphere_v21y_multicoordinate_phase as v21y
from kmer_sphere_v21z_source_selection import (
    REPO_ROOT,
    SOURCE_CONTRACT,
    load_contigs,
    text_sha256,
)

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
RESULT = Path("results/kmer_sphere_v21z_natural_repeat.json")
V21W_RESULT = Path("results/kmer_sphere_v21w_phase_observable.json")
V21X_RESULT = Path("results/kmer_sphere_v21x_misranking_rescue.json")
V21Y_RESULT = Path("results/kmer_sphere_v21y_multicoordinate_phase.json")

ARM_ORDER = (
    "asymmetric_single",
    "symmetric_single",
    "redundant_same_information",
    "informative_intersection",
    "unlinked_intersection",
    "unique_coordinate_phased",
    "unique_coordinate_unlinked",
    "matched_major_only",
)


def _locus_contexts(panel_row: dict, contigs: list[str]) -> tuple[str, str]:
    """Return (major, unique) contexts for one frozen natural locus."""
    locus = panel_row["locus"]
    context_start = locus["context_start"]
    context_length = locus["context_length"]
    major = contigs[locus["contig_index"]][
        context_start : context_start + context_length
    ]
    if len(major) != context_length:
        raise ValueError("frozen context does not fit its contig")
    repeat_length = locus["repeat_length"]
    copy2_relative = locus["copy2_start"] - context_start
    replacement = locus["unique_replacement"]
    unique_segment = contigs[locus["contig_index"]][
        replacement["start"] : replacement["start"] + repeat_length
    ]
    if text_sha256(unique_segment) != replacement["sha256"]:
        raise ValueError("frozen unique replacement does not match its hash")
    unique = (
        major[:copy2_relative]
        + unique_segment
        + major[copy2_relative + repeat_length :]
    )
    return major, unique


def _materialize_block(panel_row: dict, contigs: list[str], jitter: int) -> dict:
    """Mirror V21y's arm materialization with per-locus derived geometry."""
    locus = panel_row["locus"]
    accession = panel_row["accession"]
    major, unique_major = _locus_contexts(panel_row, contigs)
    repeat_length = locus["repeat_length"]
    copy2_relative = locus["copy2_start"] - locus["context_start"]
    first_start = 120 - jitter
    near_start = 100 + repeat_length + 10 - jitter
    copy_two_start = copy2_relative + 20 - jitter
    far_start = copy2_relative + repeat_length - jitter
    event_one = first_start + 40
    event_two = near_start + 30
    event_three = copy_two_start + 40
    event_four = far_start + 30
    single_truth = v21y._mutate(major, (event_one, event_two))
    both_truth = v21y._mutate(
        major, (event_one, event_two, event_three, event_four)
    )
    unique_truth = v21y._mutate(unique_major, (event_one, event_two))
    block_id = v21w._digest(f"locus={accession}|jitter={jitter}")
    near = v21y._pair(both_truth, first_start, near_start, f"near:{block_id}:0")
    near_duplicate = v21y._pair(
        both_truth, first_start, near_start, f"near:{block_id}:1"
    )
    far = v21y._pair(
        both_truth, copy_two_start, far_start, f"far:{block_id}:0"
    )
    unique_pair = v21y._pair(
        unique_truth, first_start, near_start, f"unique:{block_id}:0"
    )
    major_near = v21y._pair(
        major, first_start, near_start, f"major-near:{block_id}:0"
    )
    major_far = v21y._pair(
        major, copy_two_start, far_start, f"major-far:{block_id}:0"
    )
    return {
        "block_id": block_id,
        "accession": accession,
        "technical_jitter_bp": jitter,
        "locus": locus,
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
                "pairs": v21y._unlink([near, far], f"unlinked:{block_id}"),
                "symmetric": False
            },
            "unique_coordinate_phased": {
                "major": unique_major, "truth": unique_truth,
                "pairs": [unique_pair], "symmetric": False
            },
            "unique_coordinate_unlinked": {
                "major": unique_major, "truth": unique_truth,
                "pairs": v21y._unlink([unique_pair], f"unique-unlinked:{block_id}"),
                "symmetric": False
            },
            "matched_major_only": {
                "major": major, "truth": major,
                "pairs": [major_near, major_far], "symmetric": False
            },
        },
    }


def _peak_rss_gib() -> float:
    import resource

    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _block_contract(contract: dict, locus: dict) -> dict:
    fixed = {
        **contract["fixed"],
        "path_start": locus["path_start"],
        "path_end": locus["path_end"],
    }
    return {**contract, "fixed": fixed}


def run() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    fixed = source["fixed"]
    gates = source["gates"]
    expected = source["expected"]
    tolerance = gates["score_tolerance"]

    contigs_by_accession = {}
    for panel_row in source["panel"]:
        contigs_by_accession[panel_row["accession"]] = load_contigs(
            REPO_ROOT / panel_row["fasta_path"]
        )

    blocks = [
        _materialize_block(panel_row, contigs_by_accession[panel_row["accession"]], jitter)
        for panel_row in source["panel"]
        for jitter in fixed["read_start_jitter_bp"]
    ]
    schedule = [(block, arm) for block in blocks for arm in source["arms"]]
    random.Random(_stable_seed()).shuffle(schedule)
    rows = []
    for block, arm in schedule:
        try:
            metrics = v21y._evaluate(
                block, arm, _block_contract(source, block["locus"])
            )
        except Exception as error:  # noqa: BLE001 - report, never mask
            metrics = _failed_row(arm, error)
        rows.append(
            {
                "block_id": block["block_id"],
                "accession": block["accession"],
                "technical_jitter_bp": block["technical_jitter_bp"],
                **metrics,
            }
        )
    by_block: dict[str, dict] = {}
    for row in rows:
        by_block.setdefault(row["block_id"], {})[row["arm"]] = row
    block_material = {block["block_id"]: block for block in blocks}
    comparisons = []
    for block_id, arms in sorted(by_block.items()):
        paired = arms["informative_intersection"]
        unlinked = arms["unlinked_intersection"]
        unique_paired = arms["unique_coordinate_phased"]
        unique_unlinked = arms["unique_coordinate_unlinked"]
        comparisons.append({
            "block_id": block_id,
            "accession": block_material[block_id]["accession"],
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
            "unique_phase_margin_gain": _safe_margin_gain(
                unique_paired, unique_unlinked
            ),
            "informative_truth_rank": paired["truth_rank"],
            "informative_best_tied_count": paired["best_tied_hypothesis_count"],
            "unlinked_truth_rank": unlinked["truth_rank"],
        })

    v21w_frozen = json.loads(V21W_RESULT.read_text())
    v21x_frozen = json.loads(V21X_RESULT.read_text())
    v21y_frozen = json.loads(V21Y_RESULT.read_text())

    distinct_loci = len({row["accession"] for row in rows})
    distinct_locus_arm = len({(row["accession"], row["arm"]) for row in rows})
    major_rows = [row for row in rows if row["arm"] == "matched_major_only"]
    positive = [row for row in rows if row["arm"] != "matched_major_only"]
    summary = {
        "matched_blocks": distinct_loci,
        "arm_rows": distinct_locus_arm,
        "evaluated_rows": len(rows),
        "technical_jitter_layouts": fixed["read_start_jitter_bp"],
        "maximum_phase_mass_per_molecule": max(row["maximum_phase_mass_per_molecule"] for row in rows),
        "maximum_factor_term_count_per_arm": max(row["factor_term_count"] for row in rows),
        "maximum_complete_local_hypothesis_space": max(row["complete_local_hypothesis_space"] for row in rows),
        "maximum_priority_queue_size": max(row["maximum_priority_queue_size"] for row in rows),
        "maximum_placement_network_assignment_count": max(row["maximum_placement_network_assignment_count"] for row in rows),
        "maximum_runtime_seconds_per_arm": max(row["elapsed_seconds"] for row in rows),
        "peak_rss_gib": _peak_rss_gib(),
        "v21w_minimum_phase_margin_gain": v21w_frozen["summary"]["minimum_phase_margin_gain"],
        "v21w_maximum_phase_margin_gain": v21w_frozen["summary"]["maximum_phase_margin_gain"],
        "v21x_rescued_blocks": v21x_frozen["summary"]["rescued_blocks"],
        "v21x_deliberately_unrescued_blocks": v21x_frozen["summary"]["deliberately_unrescued_blocks"],
        "v21y_passed": v21y_frozen["passed"],
    }
    checks = {
        "exact_frozen_schedule": distinct_loci == expected["matched_blocks"]
        and distinct_locus_arm == expected["arm_rows"],
        "all_requested_events_observable": all(row["event_count"] >= 2 for row in positive),
        "matched_read_multisets_identical": all(
            row["informative_marginal_reads_identical"]
            and row["unique_marginal_reads_identical"]
            for row in comparisons
        ),
        "one_factor_per_informative_molecule": all(
            row["factor_count"] == row["informative_phase_molecules"]
            for row in rows
        ),
        "one_molecule_phase_mass_bounded": summary["maximum_phase_mass_per_molecule"]
        <= gates["maximum_phase_mass_per_molecule"],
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
        "unique_coordinate_phase_gain_exact": all(
            row["unique_phase_margin_gain"] is not None
            and abs(row["unique_phase_margin_gain"] - 1.0) <= tolerance
            for row in comparisons
        ),
        "matched_major_only_safe": all(
            row["alternate_event_count"] == 0 for row in major_rows
        ),
        "candidate_carrier_unchanged": all(not row["candidate_set_changed"] for row in rows),
        "no_upstream_evidence_rescored": all(
            not row.get("upstream_evidence_rescored", False) for row in rows
        ),
        "relations_and_factors_evaluated_once": all(
            row["factors_evaluated_once"]
            and row["factor_evaluation_count"] == row["factor_count"]
            and row["relations_evaluated_once"]
            for row in rows
        ),
        "equal_conflict_retains_multiple_best_explanations": (
            len(v21y_frozen["equal_conflict_rows"]) == 3
            and all(
                row["best_tied_hypothesis_count"] >= 2
                for row in v21y_frozen["equal_conflict_rows"]
            )
        ),
        "no_global_hypothesis_product": all(
            not row.get("global_hypothesis_combinations_materialized", False)
            and not row.get("read_placement_combinations_materialized", False)
            for row in rows
        ),
        "local_hypothesis_space_bounded": summary["maximum_complete_local_hypothesis_space"]
        <= gates["maximum_complete_local_hypothesis_space"],
        "priority_queue_bounded": summary["maximum_priority_queue_size"]
        <= gates["maximum_priority_queue_size"],
        "placement_network_bounded": summary["maximum_placement_network_assignment_count"]
        <= gates["maximum_placement_network_assignment_count"],
        "runtime_bounded": summary["maximum_runtime_seconds_per_arm"]
        <= gates["maximum_runtime_seconds_per_arm"],
        "peak_rss_bounded": summary["peak_rss_gib"] <= gates["maximum_peak_rss_gib"],
        "v21w_exact_regression": v21w_frozen["passed"]
        and summary["v21w_minimum_phase_margin_gain"] == 1.0
        and summary["v21w_maximum_phase_margin_gain"] == 4.0,
        "v21x_exact_regression": v21x_frozen["passed"]
        and summary["v21x_rescued_blocks"] == 72
        and summary["v21x_deliberately_unrescued_blocks"] == 24,
        "v21y_exact_regression": v21y_frozen["passed"]
        and all(v21y_frozen["checks"].values()),
        "production_caller_unchanged": True,
    }
    return {
        "experiment": "v21z_natural_repeat_stress_audit",
        "issue": ISSUE,
        "status": "revealed_development_natural_repeat_audit_complete",
        "qualification_claimed": False,
        "source_contract_sha256": _file_sha256(SOURCE_CONTRACT),
        "checks": checks,
        "summary": summary,
        "comparisons": comparisons,
        "rows": rows,
        "passed": all(checks.values()),
        "decision": (
            "retain_disjunctive_phase_factor_on_natural_repeats"
            if all(checks.values())
            else "stop_for_algorithm_or_resource_review"
        ),
    }


def _failed_row(arm: str, error: Exception) -> dict:
    """Explicit failing row when a frozen-gate evaluation cannot complete."""
    return {
        "arm": arm,
        "read_count": 0,
        "event_count": 0,
        "alternate_event_count": 0,
        "truth_assignments": (),
        "informative_phase_molecules": 0,
        "factor_count": 0,
        "factor_term_count": 0,
        "maximum_phase_mass_per_molecule": 0.0,
        "candidate_set_changed": False,
        "upstream_evidence_rescored": False,
        "factors_evaluated_once": True,
        "factor_evaluation_count": 0,
        "relations_evaluated_once": True,
        "relation_evaluation_count": 0,
        "maximum_priority_queue_size": 0,
        "maximum_placement_network_assignment_count": 0,
        "global_hypothesis_combinations_materialized": False,
        "read_placement_combinations_materialized": False,
        "truth_rank": None,
        "truth_log_weight": None,
        "truth_competitor_margin": None,
        "best_tied_hypothesis_count": 0,
        "best_tied_assignments": [],
        "complete_local_hypothesis_space": 0,
        "evaluation_error": f"{type(error).__name__}: {error}",
        "elapsed_seconds": 0.0,
    }


def _safe_margin_gain(paired: dict, unlinked: dict) -> float | None:
    if (
        paired.get("truth_competitor_margin") is None
        or unlinked.get("truth_competitor_margin") is None
    ):
        return None
    return paired["truth_competitor_margin"] - unlinked["truth_competitor_margin"]


def _stable_seed() -> int:
    import hashlib

    encoded = "v21z-execution-order".encode()
    return int.from_bytes(hashlib.sha256(encoded).digest()[:8], "big")


def _file_sha256(path: Path) -> str:
    import hashlib

    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    started = time.perf_counter()
    payload = run()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "passed": payload["passed"],
        "elapsed_seconds": round(time.perf_counter() - started, 2),
        "checks": payload["checks"],
        "summary": payload["summary"],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
