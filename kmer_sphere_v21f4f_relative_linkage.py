"""Freeze and run V21f4f candidate-relative linkage scoring."""

from __future__ import annotations

import argparse
import json
from itertools import product
from pathlib import Path

from helixatlas_path import FragmentLikelihoodConfig, score_candidate_fair_paths
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f3_pair_constraints import _long_cells, _wrong_orientation
from kmer_sphere_v21f4b_fragment_background_likelihood import (
    TECHNICAL_SEED, V21B_CONTRACT, V21F3_CONTRACT, _compact_result,
    _generation_cache, _macro_rate, _operating_rows,
)
from kmer_sphere_v21f4d_joint_mate_interval import _macro_mean, _peak_rss_gib
from kmer_sphere_v21f4e_flank_conditional_linkage import _flanks


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4f-relative-linkage-preregistration.md")
LIKELIHOOD_SOURCE = Path("helixatlas_path/likelihood.py")
V21F4E_CONTRACT = Path("results/kmer_sphere_v21f4e_flank_conditional_linkage_contract.json")
V21F4E_DEVELOPMENT = Path("results/kmer_sphere_v21f4e_flank_conditional_linkage_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4f_relative_linkage_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4f_relative_linkage_development.json")
CONTRACT_SHA256 = "617319e6ecc0c3e8a5307243be1ed1456364a0c9eba23c5025248e1ff2252c38"
SEED = 2026081615
RELATIVE_WEIGHTS = (0.5, 1.0, 2.0)
SUPPORT_THRESHOLDS = (0, 2)
LOGBF_THRESHOLDS = (2.0, 4.0)
MARGIN_THRESHOLDS = (0.0, 1.0)
BASE_EXACT = 0.35608465608465606
BASE_BROKEN = 0.30846560846560844
BASE_GAPPED = 1 / 6


def prepare_contract() -> dict:
    source = json.loads(V21F4E_CONTRACT.read_text())
    expected = {
        V21B_CONTRACT: "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477",
        V21F3_CONTRACT: "5e8bf4701475a56aad89b3e999a040a5918272061d468d7b0f9e9fcc918439df",
        V21F4E_CONTRACT: "9061a1d66b1f529deda6e141830f996a02f7d046b2e592ca53a6e39088d99906",
        V21F4E_DEVELOPMENT: "5245eafb16ff03b15c710258c975d393ca11cdc7a0d405f006235f578088a21a",
        LIKELIHOOD_SOURCE: "2cf0622c340327c2079638173c9014e0c70c976e5315d001eafbf3939e971762",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source artifact drift: {path}")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4f_relative_linkage",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "experimental_unit": "source genome; loci and geometries are nested",
        "authorized_development_accessions": source["authorized_development_accessions"],
        "sealed_reserved_heldout_accessions": source["sealed_reserved_heldout_accessions"],
        "cells": {"positive": 54, "no_target": 54, "same_candidates_and_flanks_across_arms": True},
        "locked_base": {
            "scoring_flank_bases_per_side": 120,
            "marginal_mate_alignment_weight": 2.0,
            "raw_conditional_linkage_weight": 0.0,
            "relative_linkage_clip": 2.0,
        },
        "factorial_grid": {
            "relative_linkage_weight": list(RELATIVE_WEIGHTS),
            "minimum_positive_relative_linkage_fragments": list(SUPPORT_THRESHOLDS),
        },
        "operating_grid": {"minimum_log_bayes_factor": list(LOGBF_THRESHOLDS), "minimum_margin": list(MARGIN_THRESHOLDS)},
        "relative_null": "candidate conditional LLR minus maximum leave-one-out major-basin conditional LLR per fragment",
        "selection_order": [
            "require six genomes, >=18 positives, fairness, no-target <=0.02",
            "maximize correct exact, pairing gain, gapped exact, truth-top",
            "prefer lower weight, replicated-support gating, stricter thresholds",
        ],
        "gates": {
            "minimum_eligible_genomes": 6,
            "minimum_eligible_positive_cells": 18,
            "minimum_correct_exact": 0.35,
            "minimum_pairing_gain": 0.05,
            "minimum_gapped_correct_exact": 0.15,
            "minimum_gapped_pairing_delta": 0.0,
            "maximum_no_target_false_alternate": 0.02,
            "minimum_relative_linkage_gain": 0.05,
            "minimum_context_pairing_delta": 0.0,
            "baseline_exact": BASE_EXACT,
            "baseline_broken_exact": BASE_BROKEN,
            "baseline_gapped_exact": BASE_GAPPED,
            "candidate_fragment_fairness": True,
            "wrong_orientation_may_not_outperform": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "caller_input_excludes": ["truth_sequence", "source_label", "fragment_start", "realized_insert", "observability", "candidate_rank"],
        "source_artifacts": {
            str(PREREG): sha256(PREREG), str(LIKELIHOOD_SOURCE): sha256(LIKELIHOOD_SOURCE),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT), str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
            str(V21F4E_CONTRACT): sha256(V21F4E_CONTRACT), str(V21F4E_DEVELOPMENT): sha256(V21F4E_DEVELOPMENT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _config(core: dict, cell: dict, flanks: tuple[str, str]) -> FragmentLikelihoodConfig:
    left, right = flanks
    return FragmentLikelihoodConfig(
        sequence_score_scale=8.0, geometry_score_weight=0.25, missing_geometry_penalty=0.5,
        expected_insert_mean=cell["insert_mean"], insert_sd=cell["insert_sd"],
        minimum_log_bayes_factor=-1_000_000_000.0, minimum_log_bayes_factor_margin=0.0,
        hard_factor_filter=False, factor_prior_weight=0.0,
        ordered_specific_run_weight=1.0, shared_transition_vote_weight=0.25,
        marginal_mate_alignment_weight=2.0, conditional_linkage_weight=0.0,
        scoring_left_flank=left, scoring_right_flank=right,
        relative_linkage_weight=core["relative_linkage_weight"],
        minimum_positive_relative_linkage_fragments=core["minimum_support"],
        relative_linkage_clip=2.0,
    )


def _compact(result: dict) -> dict:
    base = _compact_result(result)
    best = result.get("rows", [{}])[0] if result.get("rows") else {}
    return {
        **base,
        "scoring_left_flank_bases": result.get("scoring_left_flank_bases", 0),
        "scoring_right_flank_bases": result.get("scoring_right_flank_bases", 0),
        "best_positive_relative_linkage_fragments": best.get("positive_relative_linkage_fragments", 0),
        "best_relative_linkage_gate_pass": best.get("relative_linkage_gate_pass", False),
        "best_mean_relative_linkage_delta": best.get("mean_relative_linkage_delta", 0.0),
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
    pos = [r for r in rows if r["sample_type"] == "two_strain" and r["eligible"]]
    correct, broken = [r for r in pos if r["arm"] == "correct"], [r for r in pos if r["arm"] == "broken"]
    wrong = [r for r in pos if r["arm"] == "wrong_orientation"]
    null = [r for r in rows if r["sample_type"] == "no_target" and r["arm"] == "correct"]
    gc, gb = [r for r in correct if r["geometry"].startswith("gapped")], [r for r in broken if r["geometry"].startswith("gapped")]
    ce, be = _macro_rate(correct, "exact"), _macro_rate(broken, "exact")
    contexts = {}
    for context in ("substitution", "tandem_repeat", "donor_segment"):
        c = _macro_rate([r for r in correct if r["context"] == context], "exact")
        b = _macro_rate([r for r in broken if r["context"] == context], "exact")
        contexts[context] = {"correct_exact": c, "broken_exact": b, "paired_difference": c - b}
    cr, br = _macro_mean(correct, "best_mean_relative_linkage_delta"), _macro_mean(broken, "best_mean_relative_linkage_delta")
    return {
        "operating_id": f"{core['core_id']}_l{logbf:.1f}_m{margin:.1f}", "core": core,
        "minimum_log_bayes_factor": logbf, "minimum_margin": margin,
        "eligible_positive_cells": len(correct), "eligible_genomes": len({r['accession'] for r in correct}),
        "correct_exact": ce, "broken_exact": be, "pairing_gain": ce - be,
        "wrong_orientation_exact": _macro_rate(wrong, "exact"),
        "gapped_correct_exact": _macro_rate(gc, "exact"), "gapped_broken_exact": _macro_rate(gb, "exact"),
        "gapped_pairing_delta": _macro_rate(gc, "exact") - _macro_rate(gb, "exact"),
        "truth_top_rate": _macro_rate(correct, "truth_top"),
        "no_target_false_alternate": _macro_rate(null, "reported"), "no_target_reports": sum(r["reported"] for r in null),
        "correct_relative_linkage": cr, "broken_relative_linkage": br, "relative_linkage_gain": cr - br,
        "correct_gate_pass_fraction": _macro_rate(correct, "best_relative_linkage_gate_pass"),
        "broken_gate_pass_fraction": _macro_rate(broken, "best_relative_linkage_gate_pass"),
        "candidate_fragment_fair": all(r["candidate_fragment_fair"] for r in rows), "contexts": contexts,
    }


def _selection_key(row: dict, gates: dict) -> tuple:
    eligible = row["eligible_genomes"] >= 6 and row["eligible_positive_cells"] >= 18 and row["candidate_fragment_fair"] and row["no_target_false_alternate"] <= gates["maximum_no_target_false_alternate"]
    core = row["core"]
    return (int(eligible), row["correct_exact"], row["pairing_gain"], row["gapped_correct_exact"], row["truth_top_rate"], -core["relative_linkage_weight"], core["minimum_support"], row["minimum_log_bayes_factor"], row["minimum_margin"])


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4f contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b, v21f3 = json.loads(V21B_CONTRACT.read_text()), json.loads(V21F3_CONTRACT.read_text())
    cells = [c for c in _long_cells(v21f3, v21b) if c["technical_seed"] == TECHNICAL_SEED]
    cache = _generation_cache(cells, v21f3); flank_cache = _flanks(cells, cache)
    control = {"core_id": "relative_control", "relative_linkage_weight": 0.0, "minimum_support": 0}
    cores = [control] + [{"core_id": f"r{w:.1f}_s{s}", "relative_linkage_weight": w, "minimum_support": s} for w, s in product(RELATIVE_WEIGHTS, SUPPORT_THRESHOLDS)]
    raw, summaries = [], []
    for core in cores:
        core_rows = _run_core(cells, cache, flank_cache, core); raw.extend(core_rows)
        for logbf, margin in product(LOGBF_THRESHOLDS, MARGIN_THRESHOLDS):
            summaries.append(_summarize(core_rows, core, logbf, margin))
    selected = max([r for r in summaries if r["core"]["relative_linkage_weight"] > 0], key=lambda r: _selection_key(r, contract["gates"]))
    baseline = next(r for r in summaries if r["core"]["relative_linkage_weight"] == 0 and r["minimum_log_bayes_factor"] == 4 and r["minimum_margin"] == 0)
    selected_rows = [r for r in raw if r["core_id"] == selected["core"]["core_id"]]
    repeated = _run_core(cells[:12], cache, flank_cache, selected["core"]); ids = {c["cell_id"] for c in cells[:12]}
    deterministic = json.dumps([r for r in selected_rows if r["cell_id"] in ids], sort_keys=True) == json.dumps(repeated, sort_keys=True)
    g, peak = contract["gates"], _peak_rss_gib()
    gates = {
        "baseline_reproduction": abs(baseline["correct_exact"] - BASE_EXACT) < 1e-12 and abs(baseline["broken_exact"] - BASE_BROKEN) < 1e-12 and abs(baseline["gapped_correct_exact"] - BASE_GAPPED) < 1e-12 and baseline["no_target_false_alternate"] == 0,
        "eligible_panel": selected["eligible_genomes"] >= g["minimum_eligible_genomes"] and selected["eligible_positive_cells"] >= g["minimum_eligible_positive_cells"],
        "correct_exact": selected["correct_exact"] >= g["minimum_correct_exact"],
        "pairing_gain": selected["pairing_gain"] >= g["minimum_pairing_gain"],
        "gapped_exact": selected["gapped_correct_exact"] >= g["minimum_gapped_correct_exact"],
        "gapped_pairing": selected["gapped_pairing_delta"] >= g["minimum_gapped_pairing_delta"],
        "no_target_specificity": selected["no_target_false_alternate"] <= g["maximum_no_target_false_alternate"],
        "relative_linkage_mechanism": selected["relative_linkage_gain"] >= g["minimum_relative_linkage_gain"],
        "context_nonregression": min(v["paired_difference"] for v in selected["contexts"].values()) >= g["minimum_context_pairing_delta"],
        "wrong_orientation": selected["correct_exact"] >= selected["wrong_orientation_exact"],
        "candidate_fragment_fair": selected["candidate_fragment_fair"], "deterministic": deterministic, "memory": peak < g["maximum_peak_rss_gib"],
    }
    payload = {"experiment": contract["experiment"], "contract_sha256": CONTRACT_SHA256, "development_only": True, "reserved_heldout_opened": False, "rows": raw, "summaries": summaries, "baseline": baseline, "selected": selected, "gates": gates, "passed": all(gates.values()), "peak_rss_gib": peak}
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n"); return payload


def main() -> None:
    parser = argparse.ArgumentParser(); parser.add_argument("--prepare-contract", action="store_true"); parser.add_argument("--development", action="store_true"); args = parser.parse_args()
    if args.prepare_contract == args.development: parser.error("choose exactly one action")
    prepare_contract() if args.prepare_contract else run_development()


if __name__ == "__main__": main()
