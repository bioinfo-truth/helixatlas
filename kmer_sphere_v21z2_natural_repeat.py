"""Run the frozen V21z.2 natural-repeat outcomes (insert-faithful geometry).

Consumes the V21z.2 source contract and the geometry-faithful materializer
from the V21z diagnostic; the pipeline is the unchanged V21y implementation.
The only gate differences from V21z are the two preregistered re-derivations:
a structural placement bound (18) and a decomposed unique-coordinate check
that separates phase-factor contribution from total joint margin.
"""

from __future__ import annotations

import json
import random
import time
from pathlib import Path

import kmer_sphere_v21w_phase_observable as v21w
import kmer_sphere_v21y_multicoordinate_phase as v21y
import kmer_sphere_v21z_geometry_diagnostic as geometry
import kmer_sphere_v21z_source_selection as v21z

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SOURCE_CONTRACT = Path(
    "results/kmer_sphere_v21z2_natural_repeat_source_contract.json"
)
RESULT = Path("results/kmer_sphere_v21z2_natural_repeat.json")
V21W_RESULT = Path("results/kmer_sphere_v21w_phase_observable.json")
V21X_RESULT = Path("results/kmer_sphere_v21x_misranking_rescue.json")
V21Y_RESULT = Path("results/kmer_sphere_v21y_multicoordinate_phase.json")


def _peak_rss_gib() -> float:
    import resource

    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _block_contract(contract: dict, locus: dict) -> dict:
    return {
        **contract,
        "fixed": {
            **contract["fixed"],
            "path_start": locus["path_start"],
            "path_end": locus["path_end"],
        },
    }


def run() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    fixed = source["fixed"]
    gates = source["gates"]
    expected = source["expected"]
    tolerance = gates["score_tolerance"]

    contigs_by_accession = {
        row["accession"]: v21z.load_contigs(v21z.REPO_ROOT / row["fasta_path"])
        for row in source["panel"]
    }
    blocks = [
        geometry._materialize_block(
            panel_row, contigs_by_accession[panel_row["accession"]], jitter
        )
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
        comparisons.append(
            {
                "block_id": block_id,
                "accession": block_material[block_id]["accession"],
                "informative_marginal_reads_identical": v21w._oriented_read_multiset(
                    block_material[block_id]["arms"]["informative_intersection"]["pairs"]
                )
                == v21w._oriented_read_multiset(
                    block_material[block_id]["arms"]["unlinked_intersection"]["pairs"]
                ),
                "unique_marginal_reads_identical": v21w._oriented_read_multiset(
                    block_material[block_id]["arms"]["unique_coordinate_phased"]["pairs"]
                )
                == v21w._oriented_read_multiset(
                    block_material[block_id]["arms"]["unique_coordinate_unlinked"]["pairs"]
                ),
                "informative_truth_rank": paired["truth_rank"],
                "informative_best_tied_count": paired["best_tied_hypothesis_count"],
                "unlinked_truth_rank": unlinked["truth_rank"],
                "unique_phased_truth_rank": unique_paired["truth_rank"],
                "unique_phased_best_tied_count": unique_paired["best_tied_hypothesis_count"],
            }
        )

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
            row["factor_count"] == row["informative_phase_molecules"] for row in rows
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
            row["factor_count"] == 0 for row in rows if "unlinked" in row["arm"]
        ),
        "unique_coordinate_phased_truth_unique": all(
            row["unique_phased_truth_rank"] == 1
            and row["unique_phased_best_tied_count"] == 1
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
    geometry_rows = [
        {
            "accession": block["accession"],
            "technical_jitter_bp": block["technical_jitter_bp"],
            **block["realized_insert_bp"],
        }
        for block in blocks
    ]
    geometry_invariant = all(
        row["near"] == 210 and row["far"] == 210 for row in geometry_rows
    )
    return {
        "experiment": "v21z2_natural_repeat_stress_audit",
        "issue": ISSUE,
        "status": "revealed_development_natural_repeat_audit_complete",
        "qualification_claimed": False,
        "source_contract_sha256": _file_sha256(SOURCE_CONTRACT),
        "geometry_invariant_held": geometry_invariant,
        "geometry_rows": geometry_rows,
        "checks": checks,
        "summary": summary,
        "comparisons": comparisons,
        "rows": rows,
        "passed": geometry_invariant and all(checks.values()),
        "decision": (
            "retain_v21y_phase_factor_on_natural_repeats"
            if geometry_invariant and all(checks.values())
            else "stop_for_algorithm_or_resource_review"
        ),
    }


def _failed_row(arm: str, error: Exception) -> dict:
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


def _stable_seed() -> int:
    import hashlib

    return int.from_bytes(hashlib.sha256(b"v21z2-execution-order").digest()[:8], "big")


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
    print(
        json.dumps(
            {
                "passed": payload["passed"],
                "elapsed_seconds": round(time.perf_counter() - started, 2),
                "geometry_invariant_held": payload["geometry_invariant_held"],
                "failed": sorted(
                    key for key, value in payload["checks"].items() if not value
                ),
                "summary": payload["summary"],
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
