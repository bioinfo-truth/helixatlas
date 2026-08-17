"""Freeze and run the V21f4i fixed-pair matched-null margin experiment."""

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
    NO_TARGET_CELL_IDS,
    PILOT as V21F4G_PILOT,
    POSITIVE_CELL_IDS,
)
from kmer_sphere_v21f4h_edge_equivalence_audit import (
    AUDIT as V21F4H_AUDIT,
    CONTRACT as V21F4H_CONTRACT,
)


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4i-matched-null-margin-preregistration.md")
EDGE_SOURCE = Path("helixatlas_path/edge_audit.py")
CONTRACT = Path("results/kmer_sphere_v21f4i_matched_null_margin_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4i_matched_null_margin.json")
CONTRACT_SHA256 = "bb2866f6c8cac56d17f841be7131c3e244609f723e49a07f154de9a3bac16528"
SEED = 2026081705


def _sequence_sha256(sequence: str) -> str:
    return hashlib.sha256(sequence.encode()).hexdigest()


def _normalized_margin(result: dict) -> float:
    first = result["first_edge_support_mass"]
    second = result["second_edge_support_mass"]
    return (first - second) / (first + second + 1e-12)


def _fixed_pairs() -> list[dict]:
    contract = json.loads(V21F4H_CONTRACT.read_text())
    audit = json.loads(V21F4H_AUDIT.read_text())
    correct = {
        row["cell_id"]: row
        for row in audit["rows"]
        if row["sample_type"] == "two_strain" and row["arm"] == "correct"
    }
    return [
        {
            **row,
            "matched_no_target_cell_id": row["cell_id"].replace(":two_strain:", ":no_target:"),
            "locked_positive_raw_margin": correct[row["cell_id"]]["edge_support_delta"],
            "locked_positive_normalized_margin": _normalized_margin(correct[row["cell_id"]]),
        }
        for row in contract["positive_comparisons"]
    ]


def prepare_contract() -> dict:
    source = json.loads(V21F4H_CONTRACT.read_text())
    expected = {
        V21F4H_CONTRACT: "c314c154df76b90087441ca6b1d00e736e70d2159491aeca300496eac077aa4c",
        V21F4H_AUDIT: "c885e3fbf9b6b9c58674211e515d362cc4187bf5beadc7d0a0906d96e74b3e05",
        V21F4G_PILOT: "4e5b017397653474dc978c2f71a3dcdaa956c5f5147483429d0c589fb571ffaf",
        EDGE_SOURCE: "559e429aab752a441d27f7d873c214f67c48380ff7bee526b3e8c5c03e075d49",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source artifact drift: {path}")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4i_matched_null_margin",
        "status": "frozen_before_matched_null_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "scope": "same three fixed positive path pairs projected onto three matched no-target controls",
        "matched_pairs": _fixed_pairs(),
        "authorized_development_accessions": source["authorized_development_accessions"],
        "sealed_reserved_heldout_accessions": source["sealed_reserved_heldout_accessions"],
        "fixed_model": {
            "candidate_pairs": "V21f4h truth and fixed competitor",
            "flanks": "positive-derived common flanks reused in all four arms",
            "directed_edge_bases": 21,
            "adjacent_transition_bases": 22,
            "normalized_margin": "(truth_score - competitor_score) / (truth_score + competitor_score + 1e-12)",
            "matched_null_envelope": "max absolute normalized margin over correct and broken no-target arms",
            "parameter_grid": None,
        },
        "gates": {
            "positive_blocks": 3,
            "minimum_positive_margin_blocks": 3,
            "minimum_matched_separation_blocks": 3,
            "global_complete_separation": True,
            "maximum_global_null_envelope": 0.05,
            "minimum_correct_over_broken_blocks": 1,
            "candidate_fragment_fairness": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "stopping_rule": "pass authorizes only a same-case edge-ranker prototype under a new contract",
        "source_artifacts": {
            str(PREREG): sha256(PREREG), str(EDGE_SOURCE): sha256(EDGE_SOURCE),
            str(V21F4H_CONTRACT): sha256(V21F4H_CONTRACT),
            str(V21F4H_AUDIT): sha256(V21F4H_AUDIT), str(V21F4G_PILOT): sha256(V21F4G_PILOT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _config(cell: dict) -> FragmentLikelihoodConfig:
    return FragmentLikelihoodConfig(
        expected_insert_mean=cell["insert_mean"], insert_sd=cell["insert_sd"],
        mapping_kmer=21, maximum_insert_z=3.0,
    )


def _competitor(previous: dict, digest: str) -> str:
    return next(
        row["sequence"] for row in previous["rows"]
        if _sequence_sha256(row["sequence"]) == digest
    )


def _score(
    cell: dict,
    pairs: list,
    truth: str,
    competitor: str,
    left: str,
    right: str,
) -> dict:
    result = compare_candidate_edge_evidence(
        pairs, left + truth + right, left + competitor + right, _config(cell)
    )
    return {
        "truth_score": result["first_edge_support_mass"],
        "competitor_score": result["second_edge_support_mass"],
        "raw_margin": result["edge_support_delta"],
        "normalized_margin": _normalized_margin(result),
        "deduplicated_fragments": result["deduplicated_fragments"],
        "candidate_fragment_fair": result["deduplicated_fragments"] > 0,
    }


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4i contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b, v21f3 = json.loads(V21B_CONTRACT.read_text()), json.loads(V21F3_CONTRACT.read_text())
    wanted = set(POSITIVE_CELL_IDS + NO_TARGET_CELL_IDS)
    cells = [
        cell for cell in _long_cells(v21f3, v21b)
        if cell["technical_seed"] == TECHNICAL_SEED and cell["cell_id"] in wanted
    ]
    indexed = {cell["cell_id"]: cell for cell in cells}
    positives = [indexed[cell_id] for cell_id in POSITIVE_CELL_IDS]
    cache = _generation_cache(positives, v21f3)
    positive_flanks = _flanks(positives, cache)
    prior = json.loads(V21F4G_PILOT.read_text())
    prior_correct = {
        row["cell_id"]: row for row in prior["rows"]
        if row["sample_type"] == "two_strain" and row["arm"] == "correct"
    }
    rows = []
    deterministic = True
    for fixed in contract["matched_pairs"]:
        positive = indexed[fixed["cell_id"]]
        null = indexed[fixed["matched_no_target_cell_id"]]
        competitor = _competitor(prior_correct[positive["cell_id"]], fixed["competitor_sha256"])
        left, right = positive_flanks[positive["cell_id"]]
        for sample_type, cell in (("two_strain", positive), ("no_target", null)):
            for arm, pairs in (("correct", cell["pairs"]), ("broken", _broken_links(cell["pairs"]))):
                result = _score(cell, pairs, positive["truth_path"], competitor, left, right)
                repeated = _score(cell, pairs, positive["truth_path"], competitor, left, right)
                deterministic &= json.dumps(result, sort_keys=True) == json.dumps(repeated, sort_keys=True)
                rows.append(
                    {
                        "block_positive_cell_id": positive["cell_id"],
                        "cell_id": cell["cell_id"], "accession": cell["accession"],
                        "context": positive["context"], "geometry": positive["geometry"],
                        "sample_type": sample_type, "arm": arm,
                        "truth_sha256": _sequence_sha256(positive["truth_path"]),
                        "competitor_sha256": fixed["competitor_sha256"],
                        "left_flank_bases": len(left), "right_flank_bases": len(right),
                        **result,
                    }
                )
    by = {(row["block_positive_cell_id"], row["sample_type"], row["arm"]): row for row in rows}
    comparisons = []
    for fixed in contract["matched_pairs"]:
        cell_id = fixed["cell_id"]
        pc, pb = by[cell_id, "two_strain", "correct"], by[cell_id, "two_strain", "broken"]
        nc, nb = by[cell_id, "no_target", "correct"], by[cell_id, "no_target", "broken"]
        envelope = max(abs(nc["normalized_margin"]), abs(nb["normalized_margin"]))
        comparisons.append(
            {
                "positive_cell_id": cell_id,
                "matched_no_target_cell_id": fixed["matched_no_target_cell_id"],
                "positive_raw_margin": pc["raw_margin"],
                "positive_normalized_margin": pc["normalized_margin"],
                "broken_positive_normalized_margin": pb["normalized_margin"],
                "no_target_normalized_margin": nc["normalized_margin"],
                "broken_no_target_normalized_margin": nb["normalized_margin"],
                "matched_null_envelope": envelope,
                "positive_exceeds_matched_null": pc["normalized_margin"] > envelope,
                "positive_exceeds_broken": pc["normalized_margin"] > pb["normalized_margin"],
                "v21f4h_reproduced": abs(pc["raw_margin"] - fixed["locked_positive_raw_margin"]) < 1e-12,
            }
        )
    positive_count = sum(row["positive_normalized_margin"] > 0 for row in comparisons)
    separated = sum(row["positive_exceeds_matched_null"] for row in comparisons)
    correct_over_broken = sum(row["positive_exceeds_broken"] for row in comparisons)
    global_null = max(row["matched_null_envelope"] for row in comparisons)
    minimum_positive = min(row["positive_normalized_margin"] for row in comparisons)
    g = contract["gates"]
    checks = {
        "v21f4h_reproduction": all(row["v21f4h_reproduced"] for row in comparisons),
        "positive_margins": positive_count >= g["minimum_positive_margin_blocks"],
        "matched_separation": separated >= g["minimum_matched_separation_blocks"],
        "global_complete_separation": minimum_positive > global_null,
        "null_envelope": global_null <= g["maximum_global_null_envelope"],
        "correct_over_broken": correct_over_broken >= g["minimum_correct_over_broken_blocks"],
        "fixed_path_hashes": all(row["truth_sha256"] and row["competitor_sha256"] for row in rows),
        "candidate_fragment_fair": all(row["candidate_fragment_fair"] for row in rows),
        "deterministic": deterministic,
        "memory": _peak_rss_gib() < g["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"], "contract_sha256": CONTRACT_SHA256,
        "development_only": True, "reserved_heldout_opened": False,
        "rows": rows, "comparisons": comparisons,
        "summary": {
            "positive_margin_blocks": positive_count, "matched_separation_blocks": separated,
            "correct_over_broken_blocks": correct_over_broken,
            "minimum_positive_normalized_margin": minimum_positive,
            "global_null_envelope": global_null,
        },
        "gates": checks, "passed": all(checks.values()),
        "same_case_ranker_authorized": all(checks.values()), "peak_rss_gib": _peak_rss_gib(),
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    if args.prepare_contract == args.development:
        parser.error("choose exactly one action")
    prepare_contract() if args.prepare_contract else run_development()


if __name__ == "__main__":
    main()
