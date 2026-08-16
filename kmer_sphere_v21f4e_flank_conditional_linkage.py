"""Freeze and run V21f4e common-flank conditional linkage scoring."""

from __future__ import annotations

import argparse
import json
from itertools import product
from pathlib import Path

from helixatlas_path import FragmentLikelihoodConfig, score_candidate_fair_paths
from helixatlas_path.likelihood import _common_scoring_flanks
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f3_pair_constraints import _long_cells, _wrong_orientation
from kmer_sphere_v21f4b_fragment_background_likelihood import (
    TECHNICAL_SEED,
    V21B_CONTRACT,
    V21F3_CONTRACT,
    _compact_result,
    _generation_cache,
    _macro_rate,
    _operating_rows,
)
from kmer_sphere_v21f4d_joint_mate_interval import _macro_mean, _peak_rss_gib


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4e-flank-conditional-linkage-preregistration.md")
LIKELIHOOD_SOURCE = Path("helixatlas_path/likelihood.py")
V21F4D_CONTRACT = Path("results/kmer_sphere_v21f4d_joint_mate_interval_contract.json")
V21F4D_DEVELOPMENT = Path("results/kmer_sphere_v21f4d_joint_mate_interval_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4e_flank_conditional_linkage_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4e_flank_conditional_linkage_development.json")
CONTRACT_SHA256 = "9061a1d66b1f529deda6e141830f996a02f7d046b2e592ca53a6e39088d99906"
SEED = 2026081614
FLANK_CAPS = (0, 120)
LINKAGE_WEIGHTS = (0.0, 2.0)
LOGBF_THRESHOLDS = (0.0, 2.0, 4.0)
MARGIN_THRESHOLDS = (0.0, 1.0)
V21F4D_EXACT = 0.2132275132275132


def prepare_contract() -> dict:
    source = json.loads(V21F4D_CONTRACT.read_text())
    expected = {
        V21B_CONTRACT: "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477",
        V21F3_CONTRACT: "5e8bf4701475a56aad89b3e999a040a5918272061d468d7b0f9e9fcc918439df",
        V21F4D_CONTRACT: "ebfb1393708849b12e53b00b89fefb9a4e0c3fd8f3e60e261a3b8e633657e459",
        V21F4D_DEVELOPMENT: "7ed353bfe439c1c6492c4e5d5682461e395acae4db39e5ff99feda33eedf0e83",
        LIKELIHOOD_SOURCE: "1cdccee63a502a65c0b66d3f00f99e9636b9128e5811b44812d3938c6e55ab41",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source artifact drift: {path}")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4e_flank_conditional_linkage",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "experimental_unit": "source genome; loci and geometries are nested",
        "authorized_development_accessions": source["authorized_development_accessions"],
        "sealed_reserved_heldout_accessions": source["sealed_reserved_heldout_accessions"],
        "cells": {"positive": 54, "no_target": 54, "same_candidates_and_flanks_across_arms": True},
        "process_control": {"v21f4d_total_joint_weight": 2.0},
        "factorial_grid": {
            "scoring_flank_bases_per_side": list(FLANK_CAPS),
            "conditional_linkage_weight": list(LINKAGE_WEIGHTS),
            "marginal_mate_alignment_weight": 2.0,
        },
        "operating_grid": {"minimum_log_bayes_factor": list(LOGBF_THRESHOLDS), "minimum_margin": list(MARGIN_THRESHOLDS)},
        "flank_rule": "highest independent-fragment-support oriented 21-mer walk; fixed from correct reads and reused across arms",
        "eligibility": "locked V21f4d evaluation-only rule",
        "selection_order": [
            "exclude process control and require six genomes, >=18 positives, fairness, no-target <=0.02",
            "maximize correct exact, pairing gain, gapped exact, truth-top",
            "prefer lower new complexity and stricter thresholds",
        ],
        "gates": {
            "minimum_eligible_genomes": 6,
            "minimum_eligible_positive_cells": 18,
            "minimum_correct_exact": 0.25,
            "minimum_exact_gain_over_v21f4d": 0.05,
            "minimum_pairing_gain": 0.05,
            "minimum_gapped_correct_exact": 0.10,
            "minimum_gapped_pairing_delta": 0.0,
            "maximum_no_target_false_alternate": 0.02,
            "minimum_conditional_linkage_llr_gain": 0.05,
            "minimum_context_pairing_delta": 0.0,
            "v21f4d_locked_exact": V21F4D_EXACT,
            "candidate_fragment_fairness": True,
            "wrong_orientation_may_not_outperform": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "caller_input_excludes": ["truth_sequence", "source_label", "fragment_start", "realized_insert", "observability", "candidate_rank"],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(LIKELIHOOD_SOURCE): sha256(LIKELIHOOD_SOURCE),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
            str(V21F4D_CONTRACT): sha256(V21F4D_CONTRACT),
            str(V21F4D_DEVELOPMENT): sha256(V21F4D_DEVELOPMENT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _flanks(cells: list[dict], cache: dict) -> dict[str, tuple[str, str]]:
    config = FragmentLikelihoodConfig(scoring_flank_bases=120)
    return {
        cell["cell_id"]: _common_scoring_flanks(
            cell["pairs"], cache[cell["cell_id"]]["sequences"], config
        )
        for cell in cells
    }


def _config(core: dict, cell: dict, fixed_flanks: tuple[str, str]) -> FragmentLikelihoodConfig:
    base = dict(
        sequence_score_scale=8.0,
        geometry_score_weight=0.25,
        missing_geometry_penalty=0.5,
        expected_insert_mean=cell["insert_mean"],
        insert_sd=cell["insert_sd"],
        minimum_log_bayes_factor=-1_000_000_000.0,
        minimum_log_bayes_factor_margin=0.0,
        hard_factor_filter=False,
        factor_prior_weight=0.0,
        ordered_specific_run_weight=1.0,
        shared_transition_vote_weight=0.25,
    )
    if core["mode"] == "process_control":
        return FragmentLikelihoodConfig(**base, joint_pair_likelihood_weight=2.0)
    left, right = fixed_flanks if core["flank_bases"] else ("", "")
    return FragmentLikelihoodConfig(
        **base,
        marginal_mate_alignment_weight=2.0,
        conditional_linkage_weight=core["conditional_linkage_weight"],
        scoring_left_flank=left,
        scoring_right_flank=right,
    )


def _compact(result: dict) -> dict:
    base = _compact_result(result)
    best = result.get("rows", [{}])[0] if result.get("rows") else {}
    reasons = best.get("conditional_linkage_reasons", {})
    total = sum(reasons.values())
    return {
        **base,
        "scoring_left_flank_bases": result.get("scoring_left_flank_bases", 0),
        "scoring_right_flank_bases": result.get("scoring_right_flank_bases", 0),
        "best_conditional_compatible_fraction": reasons.get("compatible", 0) / max(1, total),
        "best_mean_marginal_alignment": best.get("mean_marginal_mate_alignment", 0.0),
        "best_mean_conditional_linkage_llr": best.get("mean_conditional_linkage_llr", 0.0),
    }


def _run_core(cells: list[dict], cache: dict, flank_cache: dict, core: dict) -> list[dict]:
    rows = []
    for cell in cells:
        generated = cache[cell["cell_id"]]
        for arm, pairs in (("correct", cell["pairs"]), ("broken", _broken_links(cell["pairs"])), ("wrong_orientation", _wrong_orientation(cell["pairs"]))):
            result = score_candidate_fair_paths(pairs, generated["sequences"], _config(core, cell, flank_cache[cell["cell_id"]]))
            rows.append({
                "core_id": core["core_id"], "cell_id": cell["cell_id"], "accession": cell["accession"],
                "locus_id": cell["locus_id"], "context": cell["context"], "geometry": cell["geometry"],
                "sample_type": cell["sample_type"], "arm": arm, "eligible": generated["eligible"],
                "truth_candidate_present": generated["truth_candidate_present"],
                "truth_path": cell["truth_path"] if cell["sample_type"] == "two_strain" else None,
                **_compact(result),
            })
    return rows


def _summarize(core_rows: list[dict], core: dict, logbf: float, margin: float) -> dict:
    rows = _operating_rows(core_rows, logbf, margin)
    positive = [r for r in rows if r["sample_type"] == "two_strain" and r["eligible"]]
    correct = [r for r in positive if r["arm"] == "correct"]
    broken = [r for r in positive if r["arm"] == "broken"]
    wrong = [r for r in positive if r["arm"] == "wrong_orientation"]
    no_target = [r for r in rows if r["sample_type"] == "no_target" and r["arm"] == "correct"]
    gc = [r for r in correct if r["geometry"].startswith("gapped")]
    gb = [r for r in broken if r["geometry"].startswith("gapped")]
    ce, be = _macro_rate(correct, "exact"), _macro_rate(broken, "exact")
    contexts = {}
    for context in ("substitution", "tandem_repeat", "donor_segment"):
        c = _macro_rate([r for r in correct if r["context"] == context], "exact")
        b = _macro_rate([r for r in broken if r["context"] == context], "exact")
        contexts[context] = {"correct_exact": c, "broken_exact": b, "paired_difference": c - b}
    cl = _macro_mean(correct, "best_mean_conditional_linkage_llr")
    bl = _macro_mean(broken, "best_mean_conditional_linkage_llr")
    return {
        "operating_id": f"{core['core_id']}_l{logbf:.1f}_m{margin:.1f}", "core": core,
        "minimum_log_bayes_factor": logbf, "minimum_margin": margin,
        "eligible_positive_cells": len(correct), "eligible_genomes": len({r['accession'] for r in correct}),
        "correct_exact": ce, "broken_exact": be, "pairing_gain": ce - be,
        "wrong_orientation_exact": _macro_rate(wrong, "exact"),
        "gapped_correct_exact": _macro_rate(gc, "exact"), "gapped_broken_exact": _macro_rate(gb, "exact"),
        "gapped_pairing_delta": _macro_rate(gc, "exact") - _macro_rate(gb, "exact"),
        "truth_top_rate": _macro_rate(correct, "truth_top"),
        "exact_gain_over_v21f4d": ce - V21F4D_EXACT,
        "no_target_false_alternate": _macro_rate(no_target, "reported"), "no_target_reports": sum(r["reported"] for r in no_target),
        "correct_conditional_linkage_llr": cl, "broken_conditional_linkage_llr": bl,
        "conditional_linkage_llr_gain": cl - bl,
        "mean_total_scoring_flank_bases": _macro_mean(correct, "scoring_left_flank_bases") + _macro_mean(correct, "scoring_right_flank_bases"),
        "candidate_fragment_fair": all(r["candidate_fragment_fair"] for r in rows), "contexts": contexts,
    }


def _selection_key(row: dict, gates: dict) -> tuple:
    eligible = row["eligible_genomes"] >= 6 and row["eligible_positive_cells"] >= 18 and row["candidate_fragment_fair"] and row["no_target_false_alternate"] <= gates["maximum_no_target_false_alternate"]
    core = row["core"]
    return (int(eligible), row["correct_exact"], row["pairing_gain"], row["gapped_correct_exact"], row["truth_top_rate"], -core["flank_bases"], -core["conditional_linkage_weight"], row["minimum_log_bayes_factor"], row["minimum_margin"])


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4e contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b, v21f3 = json.loads(V21B_CONTRACT.read_text()), json.loads(V21F3_CONTRACT.read_text())
    cells = [c for c in _long_cells(v21f3, v21b) if c["technical_seed"] == TECHNICAL_SEED]
    cache = _generation_cache(cells, v21f3)
    flank_cache = _flanks(cells, cache)
    control = {"core_id": "v21f4d_control", "mode": "process_control", "flank_bases": 0, "conditional_linkage_weight": 0.0}
    cores = [control] + [
        {"core_id": f"f{flank}_l{link:.1f}", "mode": "factorial", "flank_bases": flank, "conditional_linkage_weight": link}
        for flank, link in product(FLANK_CAPS, LINKAGE_WEIGHTS)
    ]
    raw, summaries = [], []
    for core in cores:
        core_rows = _run_core(cells, cache, flank_cache, core)
        raw.extend(core_rows)
        for logbf, margin in product(LOGBF_THRESHOLDS, MARGIN_THRESHOLDS):
            summaries.append(_summarize(core_rows, core, logbf, margin))
    selectable = [r for r in summaries if r["core"]["mode"] == "factorial"]
    selected = max(selectable, key=lambda r: _selection_key(r, contract["gates"]))
    baseline = next(r for r in summaries if r["core"]["mode"] == "process_control" and r["minimum_log_bayes_factor"] == 4 and r["minimum_margin"] == 0)
    selected_rows = [r for r in raw if r["core_id"] == selected["core"]["core_id"]]
    repeated = _run_core(cells[:12], cache, flank_cache, selected["core"])
    ids = {c["cell_id"] for c in cells[:12]}
    deterministic = json.dumps([r for r in selected_rows if r["cell_id"] in ids], sort_keys=True) == json.dumps(repeated, sort_keys=True)
    g, peak = contract["gates"], _peak_rss_gib()
    gates = {
        "baseline_reproduction": abs(baseline["correct_exact"] - V21F4D_EXACT) < 1e-12 and baseline["no_target_false_alternate"] == 0,
        "eligible_panel": selected["eligible_genomes"] >= g["minimum_eligible_genomes"] and selected["eligible_positive_cells"] >= g["minimum_eligible_positive_cells"],
        "correct_exact": selected["correct_exact"] >= g["minimum_correct_exact"],
        "exact_gain_over_v21f4d": selected["exact_gain_over_v21f4d"] >= g["minimum_exact_gain_over_v21f4d"],
        "pairing_gain": selected["pairing_gain"] >= g["minimum_pairing_gain"],
        "gapped_exact": selected["gapped_correct_exact"] >= g["minimum_gapped_correct_exact"],
        "gapped_pairing": selected["gapped_pairing_delta"] >= g["minimum_gapped_pairing_delta"],
        "no_target_specificity": selected["no_target_false_alternate"] <= g["maximum_no_target_false_alternate"],
        "conditional_linkage_mechanism": selected["conditional_linkage_llr_gain"] >= g["minimum_conditional_linkage_llr_gain"],
        "context_nonregression": min(v["paired_difference"] for v in selected["contexts"].values()) >= g["minimum_context_pairing_delta"],
        "wrong_orientation": selected["correct_exact"] >= selected["wrong_orientation_exact"],
        "candidate_fragment_fair": selected["candidate_fragment_fair"], "deterministic": deterministic,
        "memory": peak < g["maximum_peak_rss_gib"],
    }
    payload = {"experiment": contract["experiment"], "contract_sha256": CONTRACT_SHA256, "development_only": True, "reserved_heldout_opened": False, "rows": raw, "summaries": summaries, "baseline": baseline, "selected": selected, "gates": gates, "passed": all(gates.values()), "peak_rss_gib": peak}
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
