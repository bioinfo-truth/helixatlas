"""Freeze and run V21f4b candidate-fair fragment/background likelihood."""

from __future__ import annotations

import argparse
import json
import math
import resource
from collections import defaultdict
from itertools import product
from pathlib import Path

from helixatlas_path import (
    FragmentLikelihoodConfig,
    generate_candidate_paths,
    score_candidate_fair_paths,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f3_pair_constraints import (
    _config as _v21f3_config,
    _long_cells,
    _single_mate_spans,
    _wrong_orientation,
)
from kmer_sphere_v21e_pair_geometry import _broken_links


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/35"
PREREG = Path("docs/kmer-sphere-v21f4b-fragment-background-likelihood-preregistration.md")
LIKELIHOOD_SOURCE = Path("helixatlas_path/likelihood.py")
V21B_CONTRACT = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21F3_CONTRACT = Path("results/kmer_sphere_v21f3_pair_constraint_contract.json")
V21F3_DEVELOPMENT = Path("results/kmer_sphere_v21f3_pair_constraint_development.json")
V21F4A2_CONTRACT = Path("results/kmer_sphere_v21f4a2_sphere_path_decomposition_contract.json")
V21F4A2_DEVELOPMENT = Path("results/kmer_sphere_v21f4a2_sphere_path_decomposition_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4b_fragment_background_likelihood_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f4b_fragment_background_likelihood_development.json")
DIAGNOSTIC = Path("results/kmer_sphere_v21f4b_fragment_background_likelihood_diagnostic.json")
CONTRACT_SHA256 = "1836cd063b09b2efb95be3909fb9af4ff96c70b669ab40d7744356eea29bc9c7"
SEED = 2026081607
TECHNICAL_SEED = 2026081505
SEQUENCE_SCALES = (4.0, 8.0)
GEOMETRY_WEIGHTS = (0.0, 0.25)
MISSING_PENALTIES = (0.5, 1.0)
LOGBF_THRESHOLDS = (0.0, 2.0, 4.0)
MARGIN_THRESHOLDS = (0.0, 1.0)
V21F3_EXACT = 0.09712475633528266


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    expected = {
        V21B_CONTRACT: "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477",
        V21F3_CONTRACT: "5e8bf4701475a56aad89b3e999a040a5918272061d468d7b0f9e9fcc918439df",
        V21F3_DEVELOPMENT: "72ed056ad25684aae665c665d5bd2b41c309c345cacbb5b9119dcc983e98864c",
        V21F4A2_CONTRACT: "46b876e6152a06997352d540f05578951965149ebacb1574da380229a796abc3",
        V21F4A2_DEVELOPMENT: "eb47c3bac5c42672a2859db131ac81cf4215de05d69016690713012c11037ab3",
        LIKELIHOOD_SOURCE: "2d99574d0783b1bf2bffb3015c05e88ef61ce09ec567303717210a57db56947a",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source artifact drift: {path}")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4b_fragment_background_likelihood",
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
            "contexts": ["substitution", "tandem_repeat", "donor_segment"],
            "geometries": ["abutting", "gapped_narrow", "gapped_wide"],
            "arms": ["correct", "broken", "wrong_orientation"],
        },
        "candidate_generation": {
            "source": "locked V21f3 generator and selected weight 0.05",
            "generated_once_from_correct_links": True,
            "same_candidates_for_all_arms": True,
        },
        "fixed_likelihood": {
            "pathlet_bases": 41,
            "minimum_fragment_support": 2,
            "branch_radius": 20,
            "graph_weight": 1.0,
            "background_fraction": 0.10,
            "alternate_fractions": [0.05, 0.10, 0.20, 0.30, 0.40],
            "maximum_major_basin_paths": 3,
            "multiplicity_penalty": 1.0,
            "mapping_kmer": 21,
            "minimum_mapping_kmers": 3,
            "maximum_insert_z": 3.0,
            "minimum_eligible_fragments": 4,
            "factor_seed": 2026081605,
            "factor_iterations": 300,
        },
        "core_grid": {
            "sequence_score_scale": list(SEQUENCE_SCALES),
            "geometry_score_weight": list(GEOMETRY_WEIGHTS),
            "missing_geometry_penalty": list(MISSING_PENALTIES),
        },
        "operating_grid": {
            "minimum_log_bayes_factor": list(LOGBF_THRESHOLDS),
            "minimum_log_bayes_factor_margin": list(MARGIN_THRESHOLDS),
        },
        "eligibility": {
            "truth_candidate_present": True,
            "minimum_generated_paths": 2,
            "maximum_single_mate_truth_spans": 0,
            "evaluation_only": True,
        },
        "selection_order": [
            "require all six genomes, at least 18 eligible positives, and no-target <= 0.02",
            "maximize correct-link genome-macro exact recovery",
            "maximize correct-minus-broken exact recovery",
            "maximize gapped correct-link exact recovery",
            "maximize truth-top rate",
            "prefer lower core weights and stricter operating thresholds",
        ],
        "gates": {
            "minimum_eligible_genomes": 6,
            "minimum_eligible_positive_cells": 18,
            "minimum_correct_exact": 0.30,
            "minimum_pairing_gain": 0.05,
            "maximum_no_target_false_alternate": 0.02,
            "minimum_gapped_correct_exact": 0.20,
            "minimum_gapped_pairing_delta": 0.0,
            "minimum_context_pairing_delta": 0.0,
            "minimum_gain_over_v21f3": 0.10,
            "v21f3_locked_exact": V21F3_EXACT,
            "wrong_orientation_may_not_outperform": True,
            "candidate_fragment_fairness": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "caller_input_excludes": [
            "truth_sequence",
            "source_label",
            "fragment_start",
            "realized_insert",
            "observability",
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(LIKELIHOOD_SOURCE): sha256(LIKELIHOOD_SOURCE),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21F3_CONTRACT): sha256(V21F3_CONTRACT),
            str(V21F3_DEVELOPMENT): sha256(V21F3_DEVELOPMENT),
            str(V21F4A2_CONTRACT): sha256(V21F4A2_CONTRACT),
            str(V21F4A2_DEVELOPMENT): sha256(V21F4A2_DEVELOPMENT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _generation_cache(cells: list[dict], v21f3: dict) -> dict[str, dict]:
    cache = {}
    for cell in cells:
        config = _v21f3_config(v21f3, 0.05, cell, "long")
        candidate_set = generate_candidate_paths(cell["pairs"], cell["entrance"], cell["exit"], config)
        sequences = [row["sequence"] for row in candidate_set.candidates]
        truth_present = cell["truth_path"] in sequences
        eligible = (
            cell["sample_type"] == "two_strain"
            and len(sequences) >= 2
            and truth_present
            and _single_mate_spans(cell["pairs"], cell["truth_path"]) == 0
        )
        cache[cell["cell_id"]] = {
            "sequences": sequences,
            "eligible": eligible,
            "truth_candidate_present": truth_present,
        }
    return cache


def _core_config(core: dict, cell: dict) -> FragmentLikelihoodConfig:
    return FragmentLikelihoodConfig(
        sequence_score_scale=core["sequence_score_scale"],
        geometry_score_weight=core["geometry_score_weight"],
        missing_geometry_penalty=core["missing_geometry_penalty"],
        expected_insert_mean=cell["insert_mean"],
        insert_sd=cell["insert_sd"],
        minimum_log_bayes_factor=-1_000_000_000.0,
        minimum_log_bayes_factor_margin=0.0,
    )


def _compact_result(result: dict) -> dict:
    rows = result.get("rows", [])
    contribution_counts = {row["fragment_contributions"] for row in rows}
    eligible = result.get("eligible_fragments")
    fair = not rows or contribution_counts == {eligible}
    return {
        "structural_status": result["status"],
        "structural_reason": result.get("reason"),
        "best_sequence": result.get("sequence"),
        "best_log_bayes_factor": result.get("best_log_bayes_factor"),
        "log_bayes_factor_margin": result.get("log_bayes_factor_margin"),
        "candidate_count": result.get("candidate_count", 0),
        "alternate_candidate_count": result.get("alternate_candidate_count", 0),
        "branch_seeds": result.get("branch_seeds", 0),
        "eligible_fragments": eligible or 0,
        "fragment_set_digest": result.get("fragment_set_digest"),
        "candidate_contribution_counts": sorted(contribution_counts),
        "candidate_fragment_fair": fair,
        "major_basin_paths": len(result.get("major_basin_sequences", [])),
    }


def _run_core(cells: list[dict], cache: dict, core: dict) -> list[dict]:
    rows = []
    for cell in cells:
        candidates = cache[cell["cell_id"]]
        arms = {
            "correct": cell["pairs"],
            "broken": _broken_links(cell["pairs"]),
            "wrong_orientation": _wrong_orientation(cell["pairs"]),
        }
        for arm, pairs in arms.items():
            result = score_candidate_fair_paths(
                pairs, candidates["sequences"], _core_config(core, cell)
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
                    "eligible": candidates["eligible"],
                    "truth_candidate_present": candidates["truth_candidate_present"],
                    "truth_path": cell["truth_path"] if cell["sample_type"] == "two_strain" else None,
                    **_compact_result(result),
                }
            )
    return rows


def _macro_rate(rows: list[dict], key: str) -> float:
    by_genome = defaultdict(list)
    for row in rows:
        by_genome[row["accession"]].append(bool(row[key]))
    return float(sum(sum(values) / len(values) for values in by_genome.values()) / len(by_genome)) if by_genome else 0.0


def _operating_rows(core_rows: list[dict], logbf: float, margin: float) -> list[dict]:
    output = []
    for row in core_rows:
        supported = (
            row["best_sequence"] is not None
            and row["best_log_bayes_factor"] is not None
            and row["best_log_bayes_factor"] >= logbf
            and row["log_bayes_factor_margin"] >= margin
        )
        output.append(
            {
                **row,
                "reported": supported,
                "exact": bool(supported and row["best_sequence"] == row["truth_path"]),
                "truth_top": bool(row["best_sequence"] == row["truth_path"] and row["truth_path"] is not None),
            }
        )
    return output


def _summarize(core_rows: list[dict], core: dict, logbf: float, margin: float) -> dict:
    rows = _operating_rows(core_rows, logbf, margin)
    positive = [row for row in rows if row["sample_type"] == "two_strain" and row["eligible"]]
    correct = [row for row in positive if row["arm"] == "correct"]
    broken = [row for row in positive if row["arm"] == "broken"]
    wrong = [row for row in positive if row["arm"] == "wrong_orientation"]
    no_target = [
        row for row in rows if row["sample_type"] == "no_target" and row["arm"] == "correct"
    ]
    correct_exact = _macro_rate(correct, "exact")
    broken_exact = _macro_rate(broken, "exact")
    gapped_correct = [row for row in correct if row["geometry"].startswith("gapped")]
    gapped_broken = [row for row in broken if row["geometry"].startswith("gapped")]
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
        "truth_top_rate": _macro_rate(correct, "truth_top"),
        "no_target_false_alternate": _macro_rate(no_target, "reported"),
        "no_target_reports": sum(row["reported"] for row in no_target),
        "candidate_fragment_fair": all(row["candidate_fragment_fair"] for row in rows),
        "contexts": contexts,
        "gain_over_v21f3": correct_exact - V21F3_EXACT,
    }


def _selection_key(summary: dict, contract: dict) -> tuple:
    gates = contract["gates"]
    eligible = (
        summary["eligible_genomes"] >= gates["minimum_eligible_genomes"]
        and summary["eligible_positive_cells"] >= gates["minimum_eligible_positive_cells"]
        and summary["no_target_false_alternate"] <= gates["maximum_no_target_false_alternate"]
    )
    core = summary["core"]
    return (
        int(eligible),
        summary["correct_exact"],
        summary["pairing_gain"],
        summary["gapped_correct_exact"],
        summary["truth_top_rate"],
        -core["sequence_score_scale"],
        -core["geometry_score_weight"],
        -core["missing_geometry_penalty"],
        summary["minimum_log_bayes_factor"],
        summary["minimum_margin"],
    )


def run_development() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4b contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21f3 = json.loads(V21F3_CONTRACT.read_text())
    cells = [cell for cell in _long_cells(v21f3, v21b) if cell["technical_seed"] == TECHNICAL_SEED]
    cache = _generation_cache(cells, v21f3)
    cores = [
        {
            "core_id": f"s{sequence:.0f}_g{geometry:.2f}_x{missing:.1f}",
            "sequence_score_scale": sequence,
            "geometry_score_weight": geometry,
            "missing_geometry_penalty": missing,
        }
        for sequence, geometry, missing in product(
            SEQUENCE_SCALES, GEOMETRY_WEIGHTS, MISSING_PENALTIES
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
    selected_core_rows = [row for row in raw_rows if row["core_id"] == selected["core"]["core_id"]]
    repeated = _run_core(cells[:12], cache, selected["core"])
    expected = [row for row in selected_core_rows if row["cell_id"] in {cell["cell_id"] for cell in cells[:12]}]
    deterministic = json.dumps(expected, sort_keys=True) == json.dumps(repeated, sort_keys=True)
    gates = contract["gates"]
    peak = _peak_rss_gib()
    gate_results = {
        "eligible_panel": (
            selected["eligible_genomes"] >= gates["minimum_eligible_genomes"]
            and selected["eligible_positive_cells"] >= gates["minimum_eligible_positive_cells"]
        ),
        "correct_exact": selected["correct_exact"] >= gates["minimum_correct_exact"],
        "pairing_gain": selected["pairing_gain"] >= gates["minimum_pairing_gain"],
        "no_target_specificity": selected["no_target_false_alternate"] <= gates["maximum_no_target_false_alternate"],
        "gapped_exact": selected["gapped_correct_exact"] >= gates["minimum_gapped_correct_exact"],
        "gapped_pairing": selected["gapped_pairing_delta"] >= gates["minimum_gapped_pairing_delta"],
        "context_nonregression": min(row["paired_difference"] for row in selected["contexts"].values()) >= gates["minimum_context_pairing_delta"],
        "gain_over_v21f3": selected["gain_over_v21f3"] >= gates["minimum_gain_over_v21f3"],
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
        "candidate_generation": {
            "cells": len(cache),
            "positive_truth_candidate_cells": sum(
                row["eligible"] for row in cache.values()
            ),
        },
        "rows": raw_rows,
        "summaries": summaries,
        "selected": selected,
        "gates": gate_results,
        "passed": all(gate_results.values()),
        "peak_rss_gib": peak,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run_diagnostic() -> dict:
    """Attribute the frozen failure without changing selection or gates."""
    development = json.loads(DEVELOPMENT.read_text())
    if development["contract_sha256"] != CONTRACT_SHA256:
        raise RuntimeError("V21f4b development result drift")
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21f3 = json.loads(V21F3_CONTRACT.read_text())
    cells = [cell for cell in _long_cells(v21f3, v21b) if cell["technical_seed"] == TECHNICAL_SEED]
    cache = _generation_cache(cells, v21f3)
    core = development["selected"]["core"]
    counts: dict[str, int] = defaultdict(int)
    by_geometry: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    by_context: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    truth_ranks: list[int] = []
    for cell in cells:
        generated = cache[cell["cell_id"]]
        if not generated["eligible"]:
            continue
        result = score_candidate_fair_paths(
            cell["pairs"], generated["sequences"], _core_config(core, cell)
        )
        truth = cell["truth_path"]
        if result.get("reason") == "insufficient_candidate_independent_branch_fragments":
            category = "no_projection"
        elif truth in result.get("major_basin_sequences", []):
            category = "truth_in_major_basin"
        else:
            sequences = [row["sequence"] for row in result.get("rows", [])]
            if truth not in sequences:
                category = "truth_assigned_major_outside_basin"
            else:
                rank = sequences.index(truth) + 1
                truth_ranks.append(rank)
                if rank == 1:
                    category = "truth_alternate_rank1"
                elif rank <= 5:
                    category = "truth_alternate_rank2_to_5"
                else:
                    category = "truth_alternate_rank_gt5"
        counts[category] += 1
        by_geometry[cell["geometry"]][category] += 1
        by_context[cell["context"]][category] += 1
    payload = {
        "experiment": "kmer_sphere_v21f4b_posthoc_failure_attribution",
        "development_sha256": sha256(DEVELOPMENT),
        "diagnostic_only": True,
        "confirmatory_gates_changed": False,
        "selected_core": core,
        "eligible_positive_cells": sum(counts.values()),
        "failure_categories": dict(sorted(counts.items())),
        "by_geometry": {key: dict(sorted(value.items())) for key, value in sorted(by_geometry.items())},
        "by_context": {key: dict(sorted(value.items())) for key, value in sorted(by_context.items())},
        "truth_compared_as_alternate": len(truth_ranks),
        "truth_rank_counts": {
            str(rank): truth_ranks.count(rank) for rank in sorted(set(truth_ranks))
        },
        "interpretation": [
            "hard factor assignment removes some truth candidates before likelihood comparison",
            "among retained alternate candidates, fragment likelihood still ranks truth first in only six cells",
            "threshold tuning cannot repair candidate exclusion or poor within-factor ranking",
            "the next version should use soft factor responsibility plus pathlet-edge and multi-pair voting",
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
