"""Freeze and run the V21f4g three-case shared sphere-path pilot."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from helixatlas_path import (
    FragmentLikelihoodConfig,
    score_candidate_fair_paths,
    score_shared_path_chains,
)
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
from kmer_sphere_v21f4f_relative_linkage import _config as _v21f4f_config


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4g-shared-path-pilot-preregistration.md")
SHARED_PATH_SOURCE = Path("helixatlas_path/shared_path.py")
V21F4F_CONTRACT = Path("results/kmer_sphere_v21f4f_relative_linkage_contract.json")
V21F4F_DEVELOPMENT = Path("results/kmer_sphere_v21f4f_relative_linkage_development.json")
ORIGINAL_CONTRACT = Path("results/kmer_sphere_v21f4g_shared_path_pilot_contract.json")
SUPERSEDED_CONTRACT = Path("results/kmer_sphere_v21f4g_shared_path_pilot_contract_v2.json")
CONTRACT = Path("results/kmer_sphere_v21f4g_shared_path_pilot_contract_v3.json")
PILOT = Path("results/kmer_sphere_v21f4g_shared_path_pilot.json")
CONTRACT_SHA256 = "85440b9a1f6e8953f3ea72d96ecdebed103847de2b264575a4a057624dffa3e4"
SEED = 2026081702

POSITIVE_CELL_IDS = (
    "GCF_009493705.1:GCF_009493705.1_substitution:abutting:two_strain:2026081505",
    "GCF_026015265.1:GCF_026015265.1_tandem_repeat:gapped_narrow:two_strain:2026081505",
    "GCF_051861795.1:GCF_051861795.1_donor_segment:gapped_wide:two_strain:2026081505",
)
NO_TARGET_CELL_IDS = tuple(
    cell_id.replace(":two_strain:", ":no_target:") for cell_id in POSITIVE_CELL_IDS
)


def prepare_contract() -> dict:
    source = json.loads(V21F4F_CONTRACT.read_text())
    expected = {
        V21B_CONTRACT: "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477",
        V21F3_CONTRACT: "5e8bf4701475a56aad89b3e999a040a5918272061d468d7b0f9e9fcc918439df",
        V21F4F_CONTRACT: "617319e6ecc0c3e8a5307243be1ed1456364a0c9eba23c5025248e1ff2252c38",
        V21F4F_DEVELOPMENT: "069433cbf57af5e5a62fad31661ae414eb64acdc41b05d9c64ed999c52130dc9",
        SHARED_PATH_SOURCE: "0ae68fbf3655663397d5a26a44abd0843ab767ba7ed081525cac94326d9dc22b",
        ORIGINAL_CONTRACT: "8c04eeb8d36ffbefe408f2526c7115f475e73d48e851b9e40c5a9bcab9e2ace2",
        SUPERSEDED_CONTRACT: "ac841a717a0877d7527d208080d03e9d200b59ddec9856b0f36aa068d9446d23",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source artifact drift: {path}")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4g_shared_path_pilot",
        "status": "frozen_before_stage_a_outcomes",
        "amendment": {
            "supersedes": str(SUPERSEDED_CONTRACT),
            "reason": "define missing V21f4f comparison rank after structural abstention",
            "prior_execution": "stopped before outcome artifact was written",
            "analysis_clarification": "unranked baseline truth equals scored alternate count plus one",
        },
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "scope": "three positive mechanism cases plus three matched no-target controls",
        "experimental_unit": "source genome; stage A is mechanistic and not a performance estimate",
        "positive_cell_ids": list(POSITIVE_CELL_IDS),
        "matched_no_target_cell_ids": list(NO_TARGET_CELL_IDS),
        "authorized_development_accessions": source["authorized_development_accessions"],
        "sealed_reserved_heldout_accessions": source["sealed_reserved_heldout_accessions"],
        "fixed_model": {
            "major_path": "bounded candidate zero; depth-leading and truth-blind",
            "mapping_kmer": 21,
            "maximum_insert_z": 3.0,
            "minimum_shared_fragment_support": 2,
            "common_flank_bases_per_side": 120,
            "candidate_fragment_set": "same deduplicated pairs for every candidate",
            "path_component": "largest overlap-connected set of compatible fragment intervals",
            "parameter_grid": None,
        },
        "gates": {
            "positive_cases": 3,
            "minimum_top3_truth_cases": 2,
            "minimum_correct_over_broken_cases": 2,
            "minimum_baseline_nonregression_cases": 2,
            "minimum_strict_rank_improvement_cases": 1,
            "minimum_multifragment_truth_cases": 2,
            "minimum_matched_null_separation_cases": 2,
            "maximum_strong_no_target_chains": 0,
            "candidate_fragment_fairness": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "stopping_rule": "stop after stage A; a full pass only authorizes a separately frozen stage B",
        "caller_input_excludes": [
            "truth_sequence", "source_label", "fragment_start", "realized_insert",
            "observability", "candidate_rank", "V21f4g outcome",
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(SHARED_PATH_SOURCE): sha256(SHARED_PATH_SOURCE),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
            str(V21F4F_CONTRACT): sha256(V21F4F_CONTRACT),
            str(V21F4F_DEVELOPMENT): sha256(V21F4F_DEVELOPMENT),
            str(SUPERSEDED_CONTRACT): sha256(SUPERSEDED_CONTRACT),
            str(ORIGINAL_CONTRACT): sha256(ORIGINAL_CONTRACT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _shared_config(cell: dict, flanks: tuple[str, str]) -> FragmentLikelihoodConfig:
    left, right = flanks
    return FragmentLikelihoodConfig(
        expected_insert_mean=cell["insert_mean"],
        insert_sd=cell["insert_sd"],
        mapping_kmer=21,
        maximum_insert_z=3.0,
        minimum_shared_fragment_support=2,
        scoring_left_flank=left,
        scoring_right_flank=right,
    )


def _rank(rows: list[dict], sequence: str) -> int | None:
    return next((index for index, row in enumerate(rows, 1) if row["sequence"] == sequence), None)


def _run_cell(cell: dict, sequences: list[str], flanks: tuple[str, str], arm: str) -> dict:
    pairs = cell["pairs"] if arm == "correct" else _broken_links(cell["pairs"])
    shared = score_shared_path_chains(pairs, sequences, _shared_config(cell, flanks))
    output = {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "context": cell["context"],
        "geometry": cell["geometry"],
        "sample_type": cell["sample_type"],
        "arm": arm,
        "candidate_count": len(sequences),
        "fragment_contributions": shared.get("fragment_contributions", 0),
        "candidate_fragment_fair": all(
            row["fragment_contributions"] == shared.get("fragment_contributions", 0)
            for row in shared.get("rows", [])
        ),
        "best_sequence": shared.get("sequence"),
        "best_score": shared["rows"][0]["score"] if shared.get("rows") else 0.0,
        "strong_chain": bool(
            shared.get("rows")
            and shared["rows"][0]["supporting_fragments"] >= 2
            and shared["rows"][0]["replicated_specific_blocks"] >= 1
        ),
        "rows": shared.get("rows", []),
    }
    if cell["sample_type"] == "two_strain":
        truth = next(
            (row for row in shared["rows"] if row["sequence"] == cell["truth_path"]),
            None,
        )
        if truth is None:
            raise RuntimeError("frozen truth is not an alternate candidate")
        baseline = score_candidate_fair_paths(
            pairs,
            sequences,
            _v21f4f_config(
                {"core_id": "r0.5_s2", "relative_linkage_weight": 0.5, "minimum_support": 2},
                cell,
                flanks,
            ),
        )
        output.update(
            {
                "truth_rank": _rank(shared["rows"], cell["truth_path"]),
                "truth_score": truth["score"],
                "truth_supporting_fragments": truth["supporting_fragments"],
                "truth_observed_specific_blocks": truth["observed_specific_blocks"],
                "truth_replicated_specific_blocks": truth["replicated_specific_blocks"],
                "truth_two_sided_fragments": truth["two_sided_fragments"],
                "v21f4f_truth_rank": (
                    _rank(baseline.get("rows", []), cell["truth_path"])
                    or len(baseline.get("rows", [])) + 1
                ),
            }
        )
    return output


def run_pilot() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4g contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b, v21f3 = json.loads(V21B_CONTRACT.read_text()), json.loads(V21F3_CONTRACT.read_text())
    wanted = set(POSITIVE_CELL_IDS + NO_TARGET_CELL_IDS)
    cells = [
        cell for cell in _long_cells(v21f3, v21b)
        if cell["technical_seed"] == TECHNICAL_SEED and cell["cell_id"] in wanted
    ]
    if {cell["cell_id"] for cell in cells} != wanted:
        raise RuntimeError("frozen pilot cells are missing")
    cache = _generation_cache(cells, v21f3)
    flank_cache = _flanks(cells, cache)
    rows = []
    for cell in sorted(cells, key=lambda row: row["cell_id"]):
        sequences = cache[cell["cell_id"]]["sequences"]
        for arm in ("correct", "broken"):
            rows.append(_run_cell(cell, sequences, flank_cache[cell["cell_id"]], arm))

    positive = {(row["cell_id"], row["arm"]): row for row in rows if row["sample_type"] == "two_strain"}
    null = {row["cell_id"]: row for row in rows if row["sample_type"] == "no_target" and row["arm"] == "correct"}
    top3 = correct_over_broken = baseline_nonregression = strict_improvement = multifragment = null_separation = 0
    comparisons = []
    for cell_id in POSITIVE_CELL_IDS:
        correct, broken = positive[cell_id, "correct"], positive[cell_id, "broken"]
        null_row = null[cell_id.replace(":two_strain:", ":no_target:")]
        top3 += correct["truth_rank"] <= 3
        preference = (
            correct["truth_rank"] < broken["truth_rank"]
            or (
                correct["truth_rank"] == broken["truth_rank"]
                and correct["truth_score"] > broken["truth_score"]
            )
        )
        correct_over_broken += preference
        baseline_nonregression += correct["truth_rank"] <= correct["v21f4f_truth_rank"]
        strict_improvement += correct["truth_rank"] < correct["v21f4f_truth_rank"]
        multifragment += correct["truth_supporting_fragments"] >= 2
        null_separation += correct["truth_score"] > null_row["best_score"]
        comparisons.append(
            {
                "positive_cell_id": cell_id,
                "matched_no_target_cell_id": null_row["cell_id"],
                "correct_truth_rank": correct["truth_rank"],
                "broken_truth_rank": broken["truth_rank"],
                "v21f4f_truth_rank": correct["v21f4f_truth_rank"],
                "correct_truth_score": correct["truth_score"],
                "broken_truth_score": broken["truth_score"],
                "no_target_best_score": null_row["best_score"],
                "correct_over_broken": preference,
            }
        )
    repeated = []
    for cell in sorted(cells, key=lambda row: row["cell_id"]):
        sequences = cache[cell["cell_id"]]["sequences"]
        for arm in ("correct", "broken"):
            repeated.append(_run_cell(cell, sequences, flank_cache[cell["cell_id"]], arm))
    strong_null = sum(row["strong_chain"] for row in null.values())
    gates = contract["gates"]
    checks = {
        "frozen_case_inventory": len(positive) == 6 and len(null) == 3,
        "truth_candidate_present": all(row["truth_rank"] is not None for row in positive.values()),
        "top3_truth": top3 >= gates["minimum_top3_truth_cases"],
        "correct_over_broken": correct_over_broken >= gates["minimum_correct_over_broken_cases"],
        "baseline_nonregression": baseline_nonregression >= gates["minimum_baseline_nonregression_cases"],
        "strict_rank_improvement": strict_improvement >= gates["minimum_strict_rank_improvement_cases"],
        "multifragment_truth": multifragment >= gates["minimum_multifragment_truth_cases"],
        "matched_null_separation": null_separation >= gates["minimum_matched_null_separation_cases"],
        "no_target_safety": strong_null <= gates["maximum_strong_no_target_chains"],
        "candidate_fragment_fair": all(row["candidate_fragment_fair"] for row in rows),
        "deterministic": json.dumps(rows, sort_keys=True) == json.dumps(repeated, sort_keys=True),
        "memory": _peak_rss_gib() < gates["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"],
        "contract_sha256": CONTRACT_SHA256,
        "stage": "A_three_case_mechanism_pilot",
        "development_only": True,
        "reserved_heldout_opened": False,
        "counts": {
            "top3_truth": top3,
            "correct_over_broken": correct_over_broken,
            "baseline_nonregression": baseline_nonregression,
            "strict_rank_improvement": strict_improvement,
            "multifragment_truth": multifragment,
            "matched_null_separation": null_separation,
            "strong_no_target_chains": strong_null,
        },
        "comparisons": comparisons,
        "rows": rows,
        "gates": checks,
        "passed": all(checks.values()),
        "stage_b_authorized": all(checks.values()),
        "peak_rss_gib": _peak_rss_gib(),
    }
    PILOT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    if args.prepare_contract == args.pilot:
        parser.error("choose exactly one action")
    prepare_contract() if args.prepare_contract else run_pilot()


if __name__ == "__main__":
    main()
