"""Freeze and run V21f4c soft sphere priors and ordered pathlet voting."""

from __future__ import annotations

import argparse
import json
import resource
from collections import Counter
from itertools import product
from pathlib import Path

from helixatlas_path import FragmentLikelihoodConfig, score_candidate_fair_paths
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


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4c-soft-pathlet-voting-preregistration.md")
LIKELIHOOD_SOURCE = Path("helixatlas_path/likelihood.py")
V21F4B_CONTRACT = Path("results/kmer_sphere_v21f4b_fragment_background_likelihood_contract.json")
V21F4B_DEVELOPMENT = Path("results/kmer_sphere_v21f4b_fragment_background_likelihood_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4c_soft_pathlet_voting_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4c_soft_pathlet_voting_development.json")
DIAGNOSTIC = Path("results/kmer_sphere_v21f4c_soft_pathlet_voting_diagnostic.json")
CONTRACT_SHA256 = "d6ff6772ebfe34dcb7e76baebcc276f02d2082ac31ede1a0c0e8493be8e430e2"
SEED = 2026081608
FACTOR_PRIORS = (0.0, 1.0)
ORDERED_RUN_WEIGHTS = (0.5, 1.0)
SHARED_VOTE_WEIGHTS = (0.25, 0.5)
LOGBF_THRESHOLDS = (0.0, 2.0, 4.0)
MARGIN_THRESHOLDS = (0.0, 1.0)
V21F4B_EXACT = 0.09417989417989418
V21F4B_TRUTH_TOP = 0.1365079365079365


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    expected = {
        V21B_CONTRACT: "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477",
        V21F3_CONTRACT: "5e8bf4701475a56aad89b3e999a040a5918272061d468d7b0f9e9fcc918439df",
        V21F4B_CONTRACT: "1836cd063b09b2efb95be3909fb9af4ff96c70b669ab40d7744356eea29bc9c7",
        V21F4B_DEVELOPMENT: "f5af093d5940bf01df45efc9c30a33c6cd53a55207524faa19cb3f56ac8dcee4",
        LIKELIHOOD_SOURCE: "4ad13e80cdfa050ea03b8c2f67cb4fe64181eb9afd78e3fbf1cf5cf85ba35a46",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source artifact drift: {path}")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4c_soft_pathlet_voting",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "experimental_unit": "source genome; loci and fragment geometries are nested",
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "cells": {
            "positive": 54,
            "no_target": 54,
            "arms": ["correct", "broken", "wrong_orientation"],
            "same_candidate_set_across_arms": True,
        },
        "locked_v21f4b_base": {
            "sequence_score_scale": 8.0,
            "geometry_score_weight": 0.25,
            "missing_geometry_penalty": 0.5,
            "background_fraction": 0.10,
            "branch_radius": 20,
            "graph_weight": 1.0,
            "hard_factor_filter": False,
            "minimum_shared_fragment_support": 2,
        },
        "core_grid": {
            "factor_prior_weight": list(FACTOR_PRIORS),
            "ordered_specific_run_weight": list(ORDERED_RUN_WEIGHTS),
            "shared_transition_vote_weight": list(SHARED_VOTE_WEIGHTS),
        },
        "operating_grid": {
            "minimum_log_bayes_factor": list(LOGBF_THRESHOLDS),
            "minimum_margin": list(MARGIN_THRESHOLDS),
        },
        "eligibility": "locked V21f4b truth-candidate/no-single-mate rule; evaluation only",
        "selection_order": [
            "require six genomes, at least 18 positives, fairness, and no-target <=0.02",
            "maximize correct-link genome-macro exact",
            "maximize correct-minus-broken exact",
            "maximize gapped exact",
            "maximize truth-top rate",
            "prefer lower evidence weights and stricter thresholds",
        ],
        "gates": {
            "minimum_eligible_genomes": 6,
            "minimum_eligible_positive_cells": 18,
            "minimum_correct_exact": 0.25,
            "minimum_pairing_gain": 0.05,
            "maximum_no_target_false_alternate": 0.02,
            "minimum_gapped_correct_exact": 0.10,
            "minimum_gapped_pairing_delta": 0.0,
            "minimum_context_pairing_delta": 0.0,
            "minimum_exact_gain_over_v21f4b": 0.10,
            "minimum_truth_top_gain_over_v21f4b": 0.10,
            "v21f4b_locked_exact": V21F4B_EXACT,
            "v21f4b_locked_truth_top": V21F4B_TRUTH_TOP,
            "candidate_fragment_fairness": True,
            "wrong_orientation_may_not_outperform": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(LIKELIHOOD_SOURCE): sha256(LIKELIHOOD_SOURCE),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
            str(V21F4B_CONTRACT): sha256(V21F4B_CONTRACT),
            str(V21F4B_DEVELOPMENT): sha256(V21F4B_DEVELOPMENT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _config(core: dict, cell: dict) -> FragmentLikelihoodConfig:
    return FragmentLikelihoodConfig(
        sequence_score_scale=8.0,
        geometry_score_weight=0.25,
        missing_geometry_penalty=0.5,
        expected_insert_mean=cell["insert_mean"],
        insert_sd=cell["insert_sd"],
        minimum_log_bayes_factor=-1_000_000_000.0,
        minimum_log_bayes_factor_margin=0.0,
        hard_factor_filter=False,
        factor_prior_weight=core["factor_prior_weight"],
        ordered_specific_run_weight=core["ordered_specific_run_weight"],
        shared_transition_vote_weight=core["shared_transition_vote_weight"],
    )


def _run_core(cells: list[dict], cache: dict, core: dict) -> list[dict]:
    rows = []
    for cell in cells:
        generated = cache[cell["cell_id"]]
        for arm, pairs in (
            ("correct", cell["pairs"]),
            ("broken", _broken_links(cell["pairs"])),
            ("wrong_orientation", _wrong_orientation(cell["pairs"])),
        ):
            result = score_candidate_fair_paths(
                pairs, generated["sequences"], _config(core, cell)
            )
            rows.append(
                {
                    "core_id": core["core_id"],
                    "cell_id": cell["cell_id"],
                    "accession": cell["accession"],
                    "locus_id": cell["locus_id"],
                    "context": cell["context"],
                    "geometry": cell["geometry"],
                    "sample_type": cell["sample_type"],
                    "arm": arm,
                    "eligible": generated["eligible"],
                    "truth_candidate_present": generated["truth_candidate_present"],
                    "truth_path": cell["truth_path"] if cell["sample_type"] == "two_strain" else None,
                    **_compact_result(result),
                }
            )
    return rows


def _summarize(core_rows: list[dict], core: dict, logbf: float, margin: float) -> dict:
    rows = _operating_rows(core_rows, logbf, margin)
    positive = [row for row in rows if row["sample_type"] == "two_strain" and row["eligible"]]
    correct = [row for row in positive if row["arm"] == "correct"]
    broken = [row for row in positive if row["arm"] == "broken"]
    wrong = [row for row in positive if row["arm"] == "wrong_orientation"]
    no_target = [row for row in rows if row["sample_type"] == "no_target" and row["arm"] == "correct"]
    gapped_correct = [row for row in correct if row["geometry"].startswith("gapped")]
    gapped_broken = [row for row in broken if row["geometry"].startswith("gapped")]
    correct_exact = _macro_rate(correct, "exact")
    broken_exact = _macro_rate(broken, "exact")
    contexts = {}
    for context in ("substitution", "tandem_repeat", "donor_segment"):
        context_correct = [row for row in correct if row["context"] == context]
        context_broken = [row for row in broken if row["context"] == context]
        contexts[context] = {
            "correct_exact": _macro_rate(context_correct, "exact"),
            "broken_exact": _macro_rate(context_broken, "exact"),
        }
        contexts[context]["paired_difference"] = contexts[context]["correct_exact"] - contexts[context]["broken_exact"]
    truth_top = _macro_rate(correct, "truth_top")
    return {
        "operating_id": f"{core['core_id']}_l{logbf:.1f}_m{margin:.1f}",
        "core": core,
        "minimum_log_bayes_factor": logbf,
        "minimum_margin": margin,
        "eligible_positive_cells": len(correct),
        "eligible_genomes": len({row["accession"] for row in correct}),
        "correct_exact": correct_exact,
        "broken_exact": broken_exact,
        "pairing_gain": correct_exact - broken_exact,
        "wrong_orientation_exact": _macro_rate(wrong, "exact"),
        "gapped_correct_exact": _macro_rate(gapped_correct, "exact"),
        "gapped_broken_exact": _macro_rate(gapped_broken, "exact"),
        "gapped_pairing_delta": _macro_rate(gapped_correct, "exact") - _macro_rate(gapped_broken, "exact"),
        "truth_top_rate": truth_top,
        "truth_top_gain_over_v21f4b": truth_top - V21F4B_TRUTH_TOP,
        "exact_gain_over_v21f4b": correct_exact - V21F4B_EXACT,
        "no_target_false_alternate": _macro_rate(no_target, "reported"),
        "no_target_reports": sum(row["reported"] for row in no_target),
        "candidate_fragment_fair": all(row["candidate_fragment_fair"] for row in rows),
        "contexts": contexts,
    }


def _selection_key(summary: dict, contract: dict) -> tuple:
    gates = contract["gates"]
    eligible = (
        summary["eligible_genomes"] >= gates["minimum_eligible_genomes"]
        and summary["eligible_positive_cells"] >= gates["minimum_eligible_positive_cells"]
        and summary["candidate_fragment_fair"]
        and summary["no_target_false_alternate"] <= gates["maximum_no_target_false_alternate"]
    )
    core = summary["core"]
    return (
        int(eligible),
        summary["correct_exact"],
        summary["pairing_gain"],
        summary["gapped_correct_exact"],
        summary["truth_top_rate"],
        -core["factor_prior_weight"],
        -core["ordered_specific_run_weight"],
        -core["shared_transition_vote_weight"],
        summary["minimum_log_bayes_factor"],
        summary["minimum_margin"],
    )


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4c contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21f3 = json.loads(V21F3_CONTRACT.read_text())
    cells = [cell for cell in _long_cells(v21f3, v21b) if cell["technical_seed"] == TECHNICAL_SEED]
    cache = _generation_cache(cells, v21f3)
    cores = [
        {
            "core_id": f"p{prior:.1f}_r{run:.1f}_v{vote:.2f}",
            "factor_prior_weight": prior,
            "ordered_specific_run_weight": run,
            "shared_transition_vote_weight": vote,
        }
        for prior, run, vote in product(
            FACTOR_PRIORS, ORDERED_RUN_WEIGHTS, SHARED_VOTE_WEIGHTS
        )
    ]
    raw_rows = []
    summaries = []
    for core in cores:
        core_rows = _run_core(cells, cache, core)
        raw_rows.extend(core_rows)
        for logbf, margin in product(LOGBF_THRESHOLDS, MARGIN_THRESHOLDS):
            summaries.append(_summarize(core_rows, core, logbf, margin))
    selected = max(summaries, key=lambda row: _selection_key(row, contract))
    selected_rows = [row for row in raw_rows if row["core_id"] == selected["core"]["core_id"]]
    repeated = _run_core(cells[:12], cache, selected["core"])
    ids = {cell["cell_id"] for cell in cells[:12]}
    expected = [row for row in selected_rows if row["cell_id"] in ids]
    deterministic = json.dumps(expected, sort_keys=True) == json.dumps(repeated, sort_keys=True)
    gates = contract["gates"]
    peak = _peak_rss_gib()
    gate_results = {
        "eligible_panel": selected["eligible_genomes"] >= gates["minimum_eligible_genomes"] and selected["eligible_positive_cells"] >= gates["minimum_eligible_positive_cells"],
        "correct_exact": selected["correct_exact"] >= gates["minimum_correct_exact"],
        "pairing_gain": selected["pairing_gain"] >= gates["minimum_pairing_gain"],
        "no_target_specificity": selected["no_target_false_alternate"] <= gates["maximum_no_target_false_alternate"],
        "gapped_exact": selected["gapped_correct_exact"] >= gates["minimum_gapped_correct_exact"],
        "gapped_pairing": selected["gapped_pairing_delta"] >= gates["minimum_gapped_pairing_delta"],
        "context_nonregression": min(value["paired_difference"] for value in selected["contexts"].values()) >= gates["minimum_context_pairing_delta"],
        "exact_gain_over_v21f4b": selected["exact_gain_over_v21f4b"] >= gates["minimum_exact_gain_over_v21f4b"],
        "truth_top_gain_over_v21f4b": selected["truth_top_gain_over_v21f4b"] >= gates["minimum_truth_top_gain_over_v21f4b"],
        "wrong_orientation": selected["correct_exact"] >= selected["wrong_orientation_exact"],
        "candidate_fragment_fair": selected["candidate_fragment_fair"],
        "deterministic": deterministic,
        "memory": peak < gates["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"],
        "contract_sha256": CONTRACT_SHA256,
        "development_only": True,
        "reserved_heldout_opened": False,
        "rows": raw_rows,
        "summaries": summaries,
        "selected": selected,
        "gates": gate_results,
        "passed": all(gate_results.values()),
        "peak_rss_gib": peak,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _ranked_truth(result: dict, truth: str) -> tuple[int | None, dict | None]:
    for rank, row in enumerate(result.get("rows", []), start=1):
        if row["sequence"] == truth:
            return rank, row
    return None, None


def run_diagnostic() -> dict:
    """Attribute the frozen failure without changing selection or gates."""
    development = json.loads(DEVELOPMENT.read_text())
    if development["contract_sha256"] != CONTRACT_SHA256:
        raise RuntimeError("V21f4c development result drift")
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21f3 = json.loads(V21F3_CONTRACT.read_text())
    cells = [
        cell
        for cell in _long_cells(v21f3, v21b)
        if cell["technical_seed"] == TECHNICAL_SEED
    ]
    cache = _generation_cache(cells, v21f3)
    core = development["selected"]["core"]
    categories: Counter[str] = Counter()
    correct_ranks: list[int] = []
    broken_ranks: list[int] = []
    truth_shared_runs: list[int] = []
    truth_supporting_fragments: list[int] = []
    top_shared_runs: list[int] = []
    best_sequence_same = 0
    truth_rank_improved = truth_rank_worsened = truth_rank_unchanged = 0
    eligible_cells = 0
    for cell in cells:
        generated = cache[cell["cell_id"]]
        if not generated["eligible"]:
            continue
        eligible_cells += 1
        truth = cell["truth_path"]
        correct = score_candidate_fair_paths(
            cell["pairs"], generated["sequences"], _config(core, cell)
        )
        broken = score_candidate_fair_paths(
            _broken_links(cell["pairs"]), generated["sequences"], _config(core, cell)
        )
        if correct.get("sequence") == broken.get("sequence"):
            best_sequence_same += 1
        correct_rank, truth_row = _ranked_truth(correct, truth)
        broken_rank, _ = _ranked_truth(broken, truth)
        if correct_rank is None:
            if correct.get("reason") == "insufficient_candidate_independent_branch_fragments":
                categories["no_projection"] += 1
            elif generated["sequences"][0] == truth:
                categories["truth_is_depth_leading_h0_anchor"] += 1
            else:
                categories["truth_not_scored"] += 1
            continue
        correct_ranks.append(correct_rank)
        if broken_rank is not None:
            broken_ranks.append(broken_rank)
            if correct_rank < broken_rank:
                truth_rank_improved += 1
            elif correct_rank > broken_rank:
                truth_rank_worsened += 1
            else:
                truth_rank_unchanged += 1
        if correct_rank == 1:
            categories["truth_rank1"] += 1
        elif correct_rank <= 5:
            categories["truth_rank2_to_5"] += 1
        else:
            categories["truth_rank_gt5"] += 1
        truth_shared_runs.append(truth_row["longest_shared_specific_run"])
        truth_supporting_fragments.append(truth_row["specific_supporting_fragments"])
        if correct.get("rows"):
            top_shared_runs.append(correct["rows"][0]["longest_shared_specific_run"])
    payload = {
        "experiment": "kmer_sphere_v21f4c_posthoc_failure_attribution",
        "development_sha256": sha256(DEVELOPMENT),
        "diagnostic_only": True,
        "confirmatory_gates_changed": False,
        "eligible_positive_cells": eligible_cells,
        "selected_core": core,
        "truth_categories": dict(sorted(categories.items())),
        "truth_rank_counts": {
            str(rank): correct_ranks.count(rank) for rank in sorted(set(correct_ranks))
        },
        "pairing_rank_comparison": {
            "correct_better": truth_rank_improved,
            "correct_worse": truth_rank_worsened,
            "unchanged": truth_rank_unchanged,
            "same_top_candidate": best_sequence_same,
        },
        "specific_pathlet_signal": {
            "truth_zero_shared_run": truth_shared_runs.count(0),
            "truth_positive_shared_run": sum(value > 0 for value in truth_shared_runs),
            "top_zero_shared_run": top_shared_runs.count(0),
            "top_positive_shared_run": sum(value > 0 for value in top_shared_runs),
            "truth_shared_run_counts": {
                str(value): truth_shared_runs.count(value)
                for value in sorted(set(truth_shared_runs))
            },
            "truth_supporting_fragment_median": (
                sorted(truth_supporting_fragments)[len(truth_supporting_fragments) // 2]
                if truth_supporting_fragments
                else 0
            ),
        },
        "interpretation": [
            "soft factor admission removes the previous hard-factor exclusion but does not improve truth ranking",
            "the current repeated exact-41-mer run vote is sparse and is not truth-specific enough",
            "pair relinking changes some winning false candidates without changing any exact-recovery outcome",
            "the next design must score joint mate-to-path placements and the intervening path interval rather than only mate token union",
        ],
    }
    DIAGNOSTIC.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--development", action="store_true")
    parser.add_argument("--diagnostic", action="store_true")
    arguments = parser.parse_args()
    if sum((arguments.prepare_contract, arguments.development, arguments.diagnostic)) != 1:
        parser.error("choose exactly one action")
    if arguments.prepare_contract:
        prepare_contract()
    elif arguments.development:
        run_development()
    else:
        run_diagnostic()


if __name__ == "__main__":
    main()
