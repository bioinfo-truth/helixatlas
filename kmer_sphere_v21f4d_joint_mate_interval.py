"""Freeze and run V21f4d joint mate-to-path interval likelihood."""

from __future__ import annotations

import argparse
import json
import resource
from collections import defaultdict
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
PREREG = Path("docs/kmer-sphere-v21f4d-joint-mate-interval-preregistration.md")
LIKELIHOOD_SOURCE = Path("helixatlas_path/likelihood.py")
V21F4C_CONTRACT = Path("results/kmer_sphere_v21f4c_soft_pathlet_voting_contract.json")
V21F4C_DEVELOPMENT = Path("results/kmer_sphere_v21f4c_soft_pathlet_voting_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4d_joint_mate_interval_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4d_joint_mate_interval_development.json")
DIAGNOSTIC = Path("results/kmer_sphere_v21f4d_joint_mate_interval_diagnostic.json")
CONTRACT_SHA256 = "ebfb1393708849b12e53b00b89fefb9a4e0c3fd8f3e60e261a3b8e633657e459"
SEED = 2026081611
JOINT_PAIR_WEIGHTS = (0.0, 2.0)
JOINT_INTERVAL_WEIGHTS = (0.0, 0.5)
LOGBF_THRESHOLDS = (0.0, 2.0, 4.0)
MARGIN_THRESHOLDS = (0.0, 1.0)
V21F4C_EXACT = 0.09417989417989418
V21F4C_TRUTH_TOP = 0.09417989417989418


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def prepare_contract() -> dict:
    v21f4c = json.loads(V21F4C_CONTRACT.read_text())
    expected = {
        V21B_CONTRACT: "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477",
        V21F3_CONTRACT: "5e8bf4701475a56aad89b3e999a040a5918272061d468d7b0f9e9fcc918439df",
        V21F4C_CONTRACT: "d6ff6772ebfe34dcb7e76baebcc276f02d2082ac31ede1a0c0e8493be8e430e2",
        V21F4C_DEVELOPMENT: "d482999ab3dba1e80d75ae4aba17f2a4911bf7592e9ca965f09b3f0921b08f22",
        LIKELIHOOD_SOURCE: "7066b0e96b5cc5a0c4e8b7f16c46096c29dc661db040f36221b0580b9bbf886e",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source artifact drift: {path}")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4d_joint_mate_interval",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "technical_seed": TECHNICAL_SEED,
        "experimental_unit": "source genome; loci and fragment geometries are nested",
        "authorized_development_accessions": v21f4c["authorized_development_accessions"],
        "sealed_reserved_heldout_accessions": v21f4c["sealed_reserved_heldout_accessions"],
        "cells": {
            "positive": 54,
            "no_target": 54,
            "arms": ["correct", "broken", "wrong_orientation"],
            "same_candidate_set_across_arms": True,
        },
        "locked_v21f4c_base": {
            "sequence_score_scale": 8.0,
            "geometry_score_weight": 0.25,
            "missing_geometry_penalty": 0.5,
            "background_fraction": 0.10,
            "branch_radius": 20,
            "graph_weight": 1.0,
            "hard_factor_filter": False,
            "factor_prior_weight": 0.0,
            "ordered_specific_run_weight": 1.0,
            "shared_transition_vote_weight": 0.25,
            "minimum_shared_fragment_support": 2,
            "maximum_joint_placements": 16,
            "joint_placement_ambiguity_penalty": 0.25,
        },
        "factorial_grid": {
            "joint_pair_likelihood_weight": list(JOINT_PAIR_WEIGHTS),
            "joint_interval_vote_weight": list(JOINT_INTERVAL_WEIGHTS),
        },
        "operating_grid": {
            "minimum_log_bayes_factor": list(LOGBF_THRESHOLDS),
            "minimum_margin": list(MARGIN_THRESHOLDS),
        },
        "eligibility": "locked V21f4c truth-candidate/no-single-mate rule; evaluation only",
        "selection_order": [
            "require six genomes, at least 18 positives, fairness, and no-target <=0.02",
            "maximize correct-link genome-macro exact",
            "maximize correct-minus-broken exact",
            "maximize gapped exact",
            "maximize truth-top rate",
            "prefer lower new weights and stricter thresholds",
        ],
        "gates": {
            "minimum_eligible_genomes": 6,
            "minimum_eligible_positive_cells": 18,
            "minimum_correct_exact": 0.20,
            "minimum_exact_gain_over_v21f4c": 0.075,
            "minimum_pairing_gain": 0.05,
            "minimum_truth_top_gain_over_v21f4c": 0.075,
            "minimum_gapped_correct_exact": 0.10,
            "minimum_gapped_pairing_delta": 0.0,
            "maximum_no_target_false_alternate": 0.02,
            "minimum_joint_compatibility_gain": 0.05,
            "minimum_context_pairing_delta": 0.0,
            "v21f4c_locked_exact": V21F4C_EXACT,
            "v21f4c_locked_truth_top": V21F4C_TRUTH_TOP,
            "baseline_must_reproduce": True,
            "candidate_fragment_fairness": True,
            "wrong_orientation_may_not_outperform": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "caller_input_excludes": [
            "truth_sequence",
            "source_label",
            "fragment_start",
            "realized_insert",
            "observability",
            "candidate_rank",
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(LIKELIHOOD_SOURCE): sha256(LIKELIHOOD_SOURCE),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
            str(V21F4C_CONTRACT): sha256(V21F4C_CONTRACT),
            str(V21F4C_DEVELOPMENT): sha256(V21F4C_DEVELOPMENT),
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
        factor_prior_weight=0.0,
        ordered_specific_run_weight=1.0,
        shared_transition_vote_weight=0.25,
        joint_pair_likelihood_weight=core["joint_pair_likelihood_weight"],
        joint_interval_vote_weight=core["joint_interval_vote_weight"],
        maximum_joint_placements=16,
        joint_placement_ambiguity_penalty=0.25,
    )


def _compact_joint_result(result: dict) -> dict:
    compact = _compact_result(result)
    best = result.get("rows", [{}])[0] if result.get("rows") else {}
    reasons = best.get("joint_pair_reasons", {})
    total = sum(reasons.values())
    return {
        **compact,
        "best_joint_compatible_fragments": reasons.get("compatible", 0),
        "best_joint_incompatible_fragments": total - reasons.get("compatible", 0),
        "best_joint_compatible_fraction": reasons.get("compatible", 0) / max(1, total),
        "best_joint_interval_supporting_fragments": best.get(
            "joint_interval_supporting_fragments", 0
        ),
        "best_joint_interval_two_sided_fragments": best.get(
            "joint_interval_two_sided_fragments", 0
        ),
        "best_shared_specific_blocks": best.get("shared_specific_blocks", 0),
        "best_shared_block_transitions": best.get("shared_block_transitions", 0),
    }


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
                    "truth_path": (
                        cell["truth_path"] if cell["sample_type"] == "two_strain" else None
                    ),
                    **_compact_joint_result(result),
                }
            )
    return rows


def _macro_mean(rows: list[dict], key: str) -> float:
    by_genome: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        by_genome[row["accession"]].append(float(row[key]))
    if not by_genome:
        return 0.0
    return sum(sum(values) / len(values) for values in by_genome.values()) / len(by_genome)


def _summarize(core_rows: list[dict], core: dict, logbf: float, margin: float) -> dict:
    rows = _operating_rows(core_rows, logbf, margin)
    positive = [
        row for row in rows if row["sample_type"] == "two_strain" and row["eligible"]
    ]
    correct = [row for row in positive if row["arm"] == "correct"]
    broken = [row for row in positive if row["arm"] == "broken"]
    wrong = [row for row in positive if row["arm"] == "wrong_orientation"]
    no_target = [
        row for row in rows if row["sample_type"] == "no_target" and row["arm"] == "correct"
    ]
    gapped_correct = [row for row in correct if row["geometry"].startswith("gapped")]
    gapped_broken = [row for row in broken if row["geometry"].startswith("gapped")]
    correct_exact = _macro_rate(correct, "exact")
    broken_exact = _macro_rate(broken, "exact")
    truth_top = _macro_rate(correct, "truth_top")
    contexts = {}
    for context in ("substitution", "tandem_repeat", "donor_segment"):
        context_correct = [row for row in correct if row["context"] == context]
        context_broken = [row for row in broken if row["context"] == context]
        contexts[context] = {
            "correct_exact": _macro_rate(context_correct, "exact"),
            "broken_exact": _macro_rate(context_broken, "exact"),
        }
        contexts[context]["paired_difference"] = (
            contexts[context]["correct_exact"] - contexts[context]["broken_exact"]
        )
    correct_compatibility = _macro_mean(correct, "best_joint_compatible_fraction")
    broken_compatibility = _macro_mean(broken, "best_joint_compatible_fraction")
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
        "gapped_pairing_delta": (
            _macro_rate(gapped_correct, "exact") - _macro_rate(gapped_broken, "exact")
        ),
        "truth_top_rate": truth_top,
        "truth_top_gain_over_v21f4c": truth_top - V21F4C_TRUTH_TOP,
        "exact_gain_over_v21f4c": correct_exact - V21F4C_EXACT,
        "no_target_false_alternate": _macro_rate(no_target, "reported"),
        "no_target_reports": sum(row["reported"] for row in no_target),
        "correct_joint_compatible_fraction": correct_compatibility,
        "broken_joint_compatible_fraction": broken_compatibility,
        "joint_compatibility_gain": correct_compatibility - broken_compatibility,
        "candidate_fragment_fair": all(row["candidate_fragment_fair"] for row in rows),
        "contexts": contexts,
    }


def _selection_key(summary: dict, contract: dict) -> tuple:
    gates = contract["gates"]
    eligible = (
        summary["eligible_genomes"] >= gates["minimum_eligible_genomes"]
        and summary["eligible_positive_cells"] >= gates["minimum_eligible_positive_cells"]
        and summary["candidate_fragment_fair"]
        and summary["no_target_false_alternate"]
        <= gates["maximum_no_target_false_alternate"]
    )
    core = summary["core"]
    return (
        int(eligible),
        summary["correct_exact"],
        summary["pairing_gain"],
        summary["gapped_correct_exact"],
        summary["truth_top_rate"],
        -core["joint_pair_likelihood_weight"],
        -core["joint_interval_vote_weight"],
        summary["minimum_log_bayes_factor"],
        summary["minimum_margin"],
    )


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4d contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21f3 = json.loads(V21F3_CONTRACT.read_text())
    cells = [
        cell
        for cell in _long_cells(v21f3, v21b)
        if cell["technical_seed"] == TECHNICAL_SEED
    ]
    cache = _generation_cache(cells, v21f3)
    cores = [
        {
            "core_id": f"j{joint:.1f}_i{interval:.1f}",
            "joint_pair_likelihood_weight": joint,
            "joint_interval_vote_weight": interval,
        }
        for joint, interval in product(JOINT_PAIR_WEIGHTS, JOINT_INTERVAL_WEIGHTS)
    ]
    raw_rows = []
    summaries = []
    for core in cores:
        core_rows = _run_core(cells, cache, core)
        raw_rows.extend(core_rows)
        for logbf, margin in product(LOGBF_THRESHOLDS, MARGIN_THRESHOLDS):
            summaries.append(_summarize(core_rows, core, logbf, margin))
    selected = max(summaries, key=lambda row: _selection_key(row, contract))
    baseline = next(
        row
        for row in summaries
        if row["core"]["core_id"] == "j0.0_i0.0"
        and row["minimum_log_bayes_factor"] == 4.0
        and row["minimum_margin"] == 0.0
    )
    selected_rows = [
        row for row in raw_rows if row["core_id"] == selected["core"]["core_id"]
    ]
    repeated = _run_core(cells[:12], cache, selected["core"])
    ids = {cell["cell_id"] for cell in cells[:12]}
    expected = [row for row in selected_rows if row["cell_id"] in ids]
    deterministic = json.dumps(expected, sort_keys=True) == json.dumps(repeated, sort_keys=True)
    gates = contract["gates"]
    peak = _peak_rss_gib()
    gate_results = {
        "baseline_reproduction": (
            abs(baseline["correct_exact"] - V21F4C_EXACT) < 1e-12
            and baseline["no_target_false_alternate"] == 0.0
        ),
        "eligible_panel": (
            selected["eligible_genomes"] >= gates["minimum_eligible_genomes"]
            and selected["eligible_positive_cells"]
            >= gates["minimum_eligible_positive_cells"]
        ),
        "correct_exact": selected["correct_exact"] >= gates["minimum_correct_exact"],
        "exact_gain_over_v21f4c": (
            selected["exact_gain_over_v21f4c"] >= gates["minimum_exact_gain_over_v21f4c"]
        ),
        "pairing_gain": selected["pairing_gain"] >= gates["minimum_pairing_gain"],
        "truth_top_gain_over_v21f4c": (
            selected["truth_top_gain_over_v21f4c"]
            >= gates["minimum_truth_top_gain_over_v21f4c"]
        ),
        "gapped_exact": (
            selected["gapped_correct_exact"] >= gates["minimum_gapped_correct_exact"]
        ),
        "gapped_pairing": (
            selected["gapped_pairing_delta"] >= gates["minimum_gapped_pairing_delta"]
        ),
        "no_target_specificity": (
            selected["no_target_false_alternate"]
            <= gates["maximum_no_target_false_alternate"]
        ),
        "joint_compatibility_mechanism": (
            selected["joint_compatibility_gain"]
            >= gates["minimum_joint_compatibility_gain"]
        ),
        "context_nonregression": (
            min(value["paired_difference"] for value in selected["contexts"].values())
            >= gates["minimum_context_pairing_delta"]
        ),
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
        "baseline": baseline,
        "selected": selected,
        "gates": gate_results,
        "passed": all(gate_results.values()),
        "peak_rss_gib": peak,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run_diagnostic() -> dict:
    """Attribute the frozen result without changing its selection or gates."""
    development = json.loads(DEVELOPMENT.read_text())
    if development["contract_sha256"] != CONTRACT_SHA256:
        raise RuntimeError("V21f4d development result drift")
    core_id = development["selected"]["core"]["core_id"]
    rows = [row for row in development["rows"] if row["core_id"] == core_id]
    by_cell: dict[str, dict[str, dict]] = defaultdict(dict)
    for row in rows:
        by_cell[row["cell_id"]][row["arm"]] = row
    positives = [
        arms
        for arms in by_cell.values()
        if arms["correct"]["sample_type"] == "two_strain" and arms["correct"]["eligible"]
    ]
    correct_only = sum(
        arms["correct"]["best_sequence"] == arms["correct"]["truth_path"]
        and arms["broken"]["best_sequence"] != arms["broken"]["truth_path"]
        for arms in positives
    )
    broken_only = sum(
        arms["broken"]["best_sequence"] == arms["broken"]["truth_path"]
        and arms["correct"]["best_sequence"] != arms["correct"]["truth_path"]
        for arms in positives
    )
    arm_metrics = {}
    for arm in ("correct", "broken", "wrong_orientation"):
        arm_rows = [arms[arm] for arms in positives]
        arm_metrics[arm] = {
            "raw_truth_top_cells": sum(
                row["best_sequence"] == row["truth_path"] for row in arm_rows
            ),
            "mean_best_joint_compatible_fraction": sum(
                row["best_joint_compatible_fraction"] for row in arm_rows
            )
            / len(arm_rows),
            "positive_joint_compatible_cells": sum(
                row["best_joint_compatible_fraction"] > 0 for row in arm_rows
            ),
            "positive_two_sided_interval_cells": sum(
                row["best_joint_interval_two_sided_fragments"] > 0 for row in arm_rows
            ),
            "positive_shared_transition_cells": sum(
                row["best_shared_block_transitions"] > 0 for row in arm_rows
            ),
        }
    geometry_parameters = {
        "abutting": (300.0, 30.0),
        "gapped_narrow": (420.0, 15.0),
        "gapped_wide": (420.0, 60.0),
    }
    geometry_bounds = {}
    for geometry, (mean, sd) in geometry_parameters.items():
        geometry_rows = [
            arms["correct"]
            for arms in positives
            if arms["correct"]["geometry"] == geometry
            and arms["correct"]["best_sequence"] is not None
        ]
        spans = [len(row["best_sequence"]) for row in geometry_rows]
        maximum_span = max(spans, default=0)
        geometry_bounds[geometry] = {
            "cells": len(geometry_rows),
            "minimum_winner_span": min(spans, default=0),
            "maximum_winner_span": maximum_span,
            "insert_mean": mean,
            "insert_sd": sd,
            "best_possible_mean_z_within_winner_span": max(0.0, mean - maximum_span) / sd,
        }
    payload = {
        "experiment": "kmer_sphere_v21f4d_posthoc_failure_attribution",
        "development_sha256": sha256(DEVELOPMENT),
        "diagnostic_only": True,
        "confirmatory_gates_changed": False,
        "selected_core": development["selected"]["core"],
        "eligible_positive_cells": len(positives),
        "same_top_candidate_correct_vs_broken": sum(
            arms["correct"]["best_sequence"] == arms["broken"]["best_sequence"]
            for arms in positives
        ),
        "same_exact_status_correct_vs_broken": sum(
            (arms["correct"]["best_sequence"] == arms["correct"]["truth_path"])
            == (arms["broken"]["best_sequence"] == arms["broken"]["truth_path"])
            for arms in positives
        ),
        "correct_only_truth_top": correct_only,
        "broken_only_truth_top": broken_only,
        "arm_metrics": arm_metrics,
        "geometry_span_bounds": geometry_bounds,
        "interpretation": [
            "quality-aware read-to-candidate alignment improves exact ranking over V21f4c",
            "broken links improve at least as much, so the gain is predominantly additive single-mate evidence rather than linkage",
            "no winning candidate has a transition between two replicated candidate-specific blocks",
            "the 360-base candidate boundary cannot represent a mean 420-base narrow-gap fragment under the three-sigma rule",
            "the next version must separate marginal mate alignment from a conditional linkage likelihood ratio and extend candidates with observed common flanks",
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
