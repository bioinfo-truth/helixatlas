"""Freeze and run V21f4h observed directed-edge equivalence audit."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from helixatlas_path import FragmentLikelihoodConfig, compare_candidate_edge_evidence
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f3_pair_constraints import _long_cells
from kmer_sphere_v21f4b_fragment_background_likelihood import (
    TECHNICAL_SEED,
    V21B_CONTRACT,
    V21F3_CONTRACT,
    _generation_cache,
)
from kmer_sphere_v21f4d_joint_mate_interval import _peak_rss_gib
from kmer_sphere_v21f4e_flank_conditional_linkage import _flanks
from kmer_sphere_v21f4g_shared_path_pilot import (
    CONTRACT as V21F4G_CONTRACT,
    NO_TARGET_CELL_IDS,
    PILOT as V21F4G_PILOT,
    POSITIVE_CELL_IDS,
)


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4h-edge-equivalence-audit-preregistration.md")
EDGE_SOURCE = Path("helixatlas_path/edge_audit.py")
CONTRACT = Path("results/kmer_sphere_v21f4h_edge_equivalence_audit_contract.json")
AUDIT = Path("results/kmer_sphere_v21f4h_edge_equivalence_audit.json")
CONTRACT_SHA256 = "c314c154df76b90087441ca6b1d00e736e70d2159491aeca300496eac077aa4c"
SEED = 2026081704


def _sequence_sha256(sequence: str) -> str:
    return hashlib.sha256(sequence.encode()).hexdigest()


def _fixed_comparisons() -> tuple[list[dict], list[dict]]:
    prior = json.loads(V21F4G_PILOT.read_text())
    positive, null = [], []
    for row in prior["rows"]:
        if row["arm"] != "correct":
            continue
        candidates = row["rows"]
        if row["sample_type"] == "two_strain":
            truth_index = row["truth_rank"] - 1
            competitor_index = 1 if truth_index == 0 else 0
            positive.append(
                {
                    "cell_id": row["cell_id"],
                    "truth_prior_rank": row["truth_rank"],
                    "competitor_prior_rank": competitor_index + 1,
                    "competitor_sha256": _sequence_sha256(candidates[competitor_index]["sequence"]),
                }
            )
        elif len(candidates) >= 2:
            null.append(
                {
                    "cell_id": row["cell_id"],
                    "first_sha256": _sequence_sha256(candidates[0]["sequence"]),
                    "second_sha256": _sequence_sha256(candidates[1]["sequence"]),
                }
            )
    return sorted(positive, key=lambda row: row["cell_id"]), sorted(null, key=lambda row: row["cell_id"])


def prepare_contract() -> dict:
    source = json.loads(V21F4G_CONTRACT.read_text())
    expected = {
        V21F4G_CONTRACT: "85440b9a1f6e8953f3ea72d96ecdebed103847de2b264575a4a057624dffa3e4",
        V21F4G_PILOT: "4e5b017397653474dc978c2f71a3dcdaa956c5f5147483429d0c589fb571ffaf",
        EDGE_SOURCE: "559e429aab752a441d27f7d873c214f67c48380ff7bee526b3e8c5c03e075d49",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source artifact drift: {path}")
    positive, null = _fixed_comparisons()
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4h_edge_equivalence_audit",
        "status": "frozen_before_edge_audit_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "scope": "same three V21f4g positive cases and matched no-target controls only",
        "positive_comparisons": positive,
        "evaluable_no_target_comparisons": null,
        "authorized_development_accessions": source["authorized_development_accessions"],
        "sealed_reserved_heldout_accessions": source["sealed_reserved_heldout_accessions"],
        "fixed_model": {
            "directed_edge_bases": 21,
            "adjacent_transition_bases": 22,
            "edge_weight": 1.0,
            "transition_weight": 0.5,
            "minimum_replicated_fragments": 2,
            "common_flank_bases_per_side": 120,
            "preference_order": ["weighted exclusive-edge mass", "candidate-only compatible fragments", "mean conditional linkage"],
            "parameter_grid": None,
        },
        "gates": {
            "minimum_edge_separable_cases": 2,
            "minimum_truth_favored_cases": 2,
            "minimum_replicated_truth_cases": 2,
            "minimum_correct_over_broken_cases": 1,
            "maximum_strong_no_target_comparisons": 0,
            "candidate_fragment_fairness": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "stopping_rule": "failed audit forbids edge-ranker implementation and any sample expansion",
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(EDGE_SOURCE): sha256(EDGE_SOURCE),
            str(V21F4G_CONTRACT): sha256(V21F4G_CONTRACT),
            str(V21F4G_PILOT): sha256(V21F4G_PILOT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _config(cell: dict) -> FragmentLikelihoodConfig:
    return FragmentLikelihoodConfig(
        expected_insert_mean=cell["insert_mean"],
        insert_sd=cell["insert_sd"],
        mapping_kmer=21,
        maximum_insert_z=3.0,
    )


def _preference_tuple(result: dict) -> tuple[float, int, float]:
    return (
        result["edge_support_delta"],
        result["first_only_compatible_fragments"] - result["second_only_compatible_fragments"],
        result["first_mean_conditional_linkage"] - result["second_mean_conditional_linkage"],
    )


def _replicated_first(result: dict) -> bool:
    return max(
        result["levels"][level]["first"]["exclusive_supporting_fragments"]
        for level in ("directed_edges", "edge_transitions")
    ) >= 2


def _strong_either(result: dict) -> bool:
    for level in ("directed_edges", "edge_transitions"):
        for side in ("first", "second"):
            row = result["levels"][level][side]
            if row["exclusive_supporting_fragments"] >= 2 and row["replicated_exclusive_tokens"] >= 1:
                return True
    return False


def run_audit() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4h contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b, v21f3 = json.loads(V21B_CONTRACT.read_text()), json.loads(V21F3_CONTRACT.read_text())
    wanted = set(POSITIVE_CELL_IDS + NO_TARGET_CELL_IDS)
    cells = [
        cell for cell in _long_cells(v21f3, v21b)
        if cell["technical_seed"] == TECHNICAL_SEED and cell["cell_id"] in wanted
    ]
    cache = _generation_cache(cells, v21f3)
    flanks = _flanks(cells, cache)
    prior = json.loads(V21F4G_PILOT.read_text())
    prior_correct = {
        row["cell_id"]: row for row in prior["rows"] if row["arm"] == "correct"
    }
    fixed_positive = {row["cell_id"]: row for row in contract["positive_comparisons"]}
    fixed_null = {row["cell_id"]: row for row in contract["evaluable_no_target_comparisons"]}
    rows = []
    deterministic = True
    for cell in sorted(cells, key=lambda row: row["cell_id"]):
        left, right = flanks[cell["cell_id"]]
        previous = prior_correct[cell["cell_id"]]
        if cell["sample_type"] == "two_strain":
            fixed = fixed_positive[cell["cell_id"]]
            competitor = next(
                row["sequence"] for row in previous["rows"]
                if _sequence_sha256(row["sequence"]) == fixed["competitor_sha256"]
            )
            first, second = left + cell["truth_path"] + right, left + competitor + right
            for arm, pairs in (("correct", cell["pairs"]), ("broken", _broken_links(cell["pairs"]))):
                result = compare_candidate_edge_evidence(pairs, first, second, _config(cell))
                repeated_result = compare_candidate_edge_evidence(
                    pairs, first, second, _config(cell)
                )
                deterministic &= json.dumps(result, sort_keys=True) == json.dumps(
                    repeated_result, sort_keys=True
                )
                rows.append(
                    {
                        "cell_id": cell["cell_id"], "accession": cell["accession"],
                        "context": cell["context"], "geometry": cell["geometry"],
                        "sample_type": cell["sample_type"], "arm": arm,
                        "first_role": "truth", "second_role": "fixed_competitor",
                        "first_sha256": _sequence_sha256(cell["truth_path"]),
                        "second_sha256": fixed["competitor_sha256"],
                        "candidate_fragment_fair": result["deduplicated_fragments"] > 0,
                        "replicated_truth_evidence": _replicated_first(result),
                        "preference_tuple": list(_preference_tuple(result)),
                        **result,
                    }
                )
        elif cell["cell_id"] in fixed_null:
            fixed = fixed_null[cell["cell_id"]]
            first = next(row["sequence"] for row in previous["rows"] if _sequence_sha256(row["sequence"]) == fixed["first_sha256"])
            second = next(row["sequence"] for row in previous["rows"] if _sequence_sha256(row["sequence"]) == fixed["second_sha256"])
            result = compare_candidate_edge_evidence(
                cell["pairs"], left + first + right, left + second + right, _config(cell)
            )
            repeated_result = compare_candidate_edge_evidence(
                cell["pairs"], left + first + right, left + second + right, _config(cell)
            )
            deterministic &= json.dumps(result, sort_keys=True) == json.dumps(
                repeated_result, sort_keys=True
            )
            rows.append(
                {
                    "cell_id": cell["cell_id"], "accession": cell["accession"],
                    "context": cell["context"], "geometry": cell["geometry"],
                    "sample_type": cell["sample_type"], "arm": "correct",
                    "first_role": "prior_top", "second_role": "prior_runner",
                    "first_sha256": fixed["first_sha256"], "second_sha256": fixed["second_sha256"],
                    "candidate_fragment_fair": result["deduplicated_fragments"] > 0,
                    "strong_differential_edge_signal": _strong_either(result),
                    "preference_tuple": list(_preference_tuple(result)),
                    **result,
                }
            )
    positive = {(row["cell_id"], row["arm"]): row for row in rows if row["sample_type"] == "two_strain"}
    correct = [positive[cell_id, "correct"] for cell_id in POSITIVE_CELL_IDS]
    broken = [positive[cell_id, "broken"] for cell_id in POSITIVE_CELL_IDS]
    edge_separable = sum(row["edge_separable"] for row in correct)
    truth_favored = sum(row["first_favored"] for row in correct)
    replicated_truth = sum(row["replicated_truth_evidence"] for row in correct)
    correct_over_broken = sum(
        tuple(c["preference_tuple"]) > tuple(b["preference_tuple"])
        for c, b in zip(correct, broken, strict=True)
    )
    null_rows = [row for row in rows if row["sample_type"] == "no_target"]
    strong_null = sum(row["strong_differential_edge_signal"] for row in null_rows)
    g = contract["gates"]
    checks = {
        "frozen_case_inventory": len(correct) == 3 and len(broken) == 3,
        "edge_separable": edge_separable >= g["minimum_edge_separable_cases"],
        "truth_favored": truth_favored >= g["minimum_truth_favored_cases"],
        "replicated_truth": replicated_truth >= g["minimum_replicated_truth_cases"],
        "correct_over_broken": correct_over_broken >= g["minimum_correct_over_broken_cases"],
        "no_target_safety": strong_null <= g["maximum_strong_no_target_comparisons"],
        "candidate_fragment_fair": all(row["candidate_fragment_fair"] for row in rows),
        "deterministic": deterministic,
        "memory": _peak_rss_gib() < g["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"], "contract_sha256": CONTRACT_SHA256,
        "development_only": True, "reserved_heldout_opened": False,
        "counts": {
            "edge_separable": edge_separable, "truth_favored": truth_favored,
            "replicated_truth": replicated_truth, "correct_over_broken": correct_over_broken,
            "evaluable_no_target": len(null_rows), "strong_no_target": strong_null,
        },
        "rows": rows, "gates": checks, "passed": all(checks.values()),
        "edge_ranker_authorized": all(checks.values()), "peak_rss_gib": _peak_rss_gib(),
    }
    AUDIT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if args.prepare_contract == args.audit:
        parser.error("choose exactly one action")
    prepare_contract() if args.prepare_contract else run_audit()


if __name__ == "__main__":
    main()
