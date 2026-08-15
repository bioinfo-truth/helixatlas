"""Freeze and run V21f3 identifiability-stratified pair constraints."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
import time
from collections import Counter, defaultdict
from dataclasses import asdict
from itertools import product
from pathlib import Path

import numpy as np

from helixatlas_path import (
    PairObservation,
    SolverConfig,
    generate_candidate_paths,
    observability,
    paired_path_constraints,
    score_secondary_candidates,
    simulate_pairs,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _cells, _load_panel, _stable_seed, _truth
from kmer_sphere_v21e_pair_geometry import _broken_links
from pilot import reverse_complement


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/34"
PREREG = Path("docs/kmer-sphere-v21f3-pair-constraint-preregistration.md")
V21B_CONTRACT = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21C_CONTRACT = Path("results/kmer_sphere_v21c_repeat_remediation_contract.json")
V21F2_CONTRACT = Path("results/kmer_sphere_v21f2_ordered_traversal_contract.json")
V21F2_DEVELOPMENT = Path("results/kmer_sphere_v21f2_ordered_traversal_development.json")
CONTRACT = Path("results/kmer_sphere_v21f3_pair_constraint_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f3_pair_constraint_development.json")
DIAGNOSTIC = Path("results/kmer_sphere_v21f3_pair_constraint_diagnostic.json")
CONTRACT_SHA256 = "5e8bf4701475a56aad89b3e999a040a5918272061d468d7b0f9e9fcc918439df"
SEED = 2026081604
LONG_START = 120
LONG_END = 480
PAIR_PREFIXES = (0, 1, 2, 4, 8, 16)


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21f2 = json.loads(V21F2_DEVELOPMENT.read_text())
    expected = {
        V21B_CONTRACT: "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477",
        V21C_CONTRACT: "923e1c2d8d593a916043994f44bf8755a3cfa564b9e0389c2daaa8b98b97c949",
        V21F2_CONTRACT: "68668731a097601a8276f2040c1762fac9d699022a328a4628342f0966505856",
    }
    for path, digest in expected.items():
        if sha256(path) != digest:
            raise RuntimeError(f"source contract drift: {path}")
    if v21f2["passed"] or v21f2["selected"]["correct"]["complete_exact_rate"] != 45 / 54:
        raise RuntimeError("V21f2 failure boundary drift")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f3_joint_pair_constraints",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "source genome; loci, library geometry, and technical seeds are nested",
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "v21f2_locked_config": v21f2["selected"]["config"],
        "strata": {
            "short_single_read_identifiable": {
                "source": "frozen V21f2 development cells",
                "path_start": 250,
                "path_end": 350,
                "path_length": 100,
                "insert_mean": 220,
                "insert_sd": 30,
            },
            "long_pair_geometry_identifiable": {
                "path_start": LONG_START,
                "path_end": LONG_END,
                "path_length": LONG_END - LONG_START,
                "entrance_start": LONG_START,
                "entrance_end": LONG_START + 20,
                "exit_start": LONG_END - 20,
                "exit_end": LONG_END,
                "library_geometries": [
                    {"geometry": "abutting", "insert_mean": 300, "insert_sd": 30},
                    {"geometry": "gapped_narrow", "insert_mean": 420, "insert_sd": 15},
                    {"geometry": "gapped_wide", "insert_mean": 420, "insert_sd": 60},
                ],
                "dominant_depth": 10.0,
                "alternate_depth": 4.0,
                "error_rate": 0.002,
                "read_length": 150,
                "sample_types": ["two_strain", "no_target"],
                "technical_seeds": v21b["parameters"]["technical_seeds"],
                "contexts": ["substitution", "tandem_repeat", "donor_segment"],
            },
        },
        "pair_geometry_weight_grid": [0.025, 0.05, 0.10],
        "candidate_constraint_prefixes": [*PAIR_PREFIXES, "all"],
        "pair_informative_eligibility": {
            "truth_candidate_present": True,
            "minimum_alternate_candidates": 2,
            "maximum_single_mate_truth_spans": 0,
            "minimum_truth_geometry_informative_pairs": 2,
        },
        "controls": {
            "broken_links": "rotate complete R2 sequence and quality by half the cell pair count",
            "wrong_orientation": "reverse each stored R2 sequence and quality before caller input",
            "no_target": True,
            "equal_length_contexts": ["substitution", "donor_segment"],
        },
        "selection_order": [
            "require short genome-macro exact >= 0.80, pooled non-repeat exact == 1.0, and no-target <= 0.02",
            "maximize long pair-informative genome-macro correct-minus-broken exact recovery",
            "maximize long pair-informative correct exact recovery",
            "prefer lower pair geometry weight",
        ],
        "gates": {
            "minimum_short_genome_macro_exact": 0.80,
            "minimum_short_nonrepeat_exact": 1.0,
            "maximum_no_target_false_alternate": 0.02,
            "minimum_pair_informative_genomes": 6,
            "minimum_pair_informative_cells": 18,
            "minimum_long_genome_macro_pairing_gain": 0.05,
            "minimum_context_pairing_delta": 0.0,
            "maximum_joint_to_one_pair_effective_candidate_ratio": 0.80,
            "minimum_truth_top_rate_gain": 0.05,
            "wrong_orientation_may_not_outperform_correct": True,
            "deterministic": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "caller_input_excludes": [
            "truth_sequence",
            "truth_candidate_rank",
            "observability",
            "fragment_start",
            "realized_insert",
            "source_label",
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21C_CONTRACT): sha256(V21C_CONTRACT),
            str(V21F2_CONTRACT): sha256(V21F2_CONTRACT),
            str(V21F2_DEVELOPMENT): sha256(V21F2_DEVELOPMENT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _long_cells(contract: dict, source: dict):
    panel, sequences = _load_panel(source)
    factors = contract["strata"]["long_pair_geometry_identifiable"]
    scheduled = []
    for genome in panel:
        for locus in genome["loci"]:
            for geometry, sample_type, technical_seed in product(
                factors["library_geometries"], factors["sample_types"], factors["technical_seeds"]
            ):
                scheduled.append((genome, locus, geometry, sample_type, technical_seed))
    rng = np.random.default_rng(_stable_seed(SEED, "long_run_order"))
    for scheduled_index in rng.permutation(len(scheduled)):
        genome, locus, geometry, sample_type, technical_seed = scheduled[int(scheduled_index)]
        local, alternate, _ = _truth(genome, locus, sequences, source)
        truth_path = alternate[LONG_START:LONG_END]
        entrance = local[LONG_START : LONG_START + 20]
        exit_node = local[LONG_END - 20 : LONG_END]
        cell_rng = np.random.default_rng(
            _stable_seed(
                SEED,
                genome["accession"],
                locus["locus_id"],
                geometry["geometry"],
                sample_type,
                technical_seed,
            )
        )
        major = simulate_pairs(
            local,
            factors["dominant_depth"],
            factors["error_rate"],
            geometry["insert_mean"],
            geometry["insert_sd"],
            cell_rng,
            "major",
            source="major",
            read_length=factors["read_length"],
        )
        minor = []
        if sample_type == "two_strain":
            minor = simulate_pairs(
                alternate,
                factors["alternate_depth"],
                factors["error_rate"],
                geometry["insert_mean"],
                geometry["insert_sd"],
                cell_rng,
                "alternate",
                source="alternate",
                read_length=factors["read_length"],
            )
        fragments = major + minor
        cell_rng.shuffle(fragments)
        pairs = [row.observation for row in fragments]
        yield {
            "cell_id": ":".join(
                (genome["accession"], locus["locus_id"], geometry["geometry"], sample_type, str(technical_seed))
            ),
            "accession": genome["accession"],
            "locus_id": locus["locus_id"],
            "context": locus["context"],
            "geometry": geometry["geometry"],
            "insert_mean": geometry["insert_mean"],
            "insert_sd": geometry["insert_sd"],
            "sample_type": sample_type,
            "technical_seed": technical_seed,
            "pairs": pairs,
            "entrance": entrance,
            "exit": exit_node,
            "truth_path": truth_path,
            "observability": observability(pairs, truth_path, source["parameters"]["kmer"]),
        }


def _short_cells(contract: dict, source: dict) -> list[dict]:
    rows = []
    for cell in _cells(json.loads(V21C_CONTRACT.read_text()), source):
        rows.append(
            {
                **cell,
                "cell_id": ":".join(
                    (cell["accession"], cell["locus_id"], "short", cell["sample_type"], str(cell["technical_seed"]))
                ),
                "geometry": "overlapping",
                "insert_mean": contract["strata"]["short_single_read_identifiable"]["insert_mean"],
                "insert_sd": contract["strata"]["short_single_read_identifiable"]["insert_sd"],
            }
        )
    return rows


def _config(contract: dict, weight: float, cell: dict, stratum: str) -> SolverConfig:
    values = dict(contract["v21f2_locked_config"])
    values.update(
        pair_geometry_weight=weight,
        expected_insert_mean=cell["insert_mean"],
        insert_sd=cell["insert_sd"],
        maximum_path_edges=220 if stratum == "short" else 440,
    )
    return SolverConfig(**values)


def _wrong_orientation(pairs: list[PairObservation]) -> list[PairObservation]:
    return [
        PairObservation(row.pair_id, row.r1, reverse_complement(row.r2), row.q1, row.q2[::-1])
        for row in pairs
    ]


def _single_mate_spans(pairs: list[PairObservation], sequence: str) -> int:
    reverse = reverse_complement(sequence)
    return sum(
        sequence in row.r1 or reverse in row.r1 or sequence in row.r2 or reverse in row.r2
        for row in pairs
    )


def _correct_eligibility(cell: dict, candidate_set, config: SolverConfig, stratum: str) -> tuple[bool, dict]:
    if cell["sample_type"] != "two_strain":
        return False, {"reason": "no_target"}
    if stratum == "short":
        return bool(cell["observability"]["all_truth_edges_observed"]), {
            "reason": "complete_truth_edges" if cell["observability"]["all_truth_edges_observed"] else "incomplete_truth_edges"
        }
    constraints = paired_path_constraints(candidate_set, config)
    truth = next((row for row in constraints["rows"] if row["sequence"] == cell["truth_path"]), None)
    spans = _single_mate_spans(cell["pairs"], cell["truth_path"])
    checks = {
        "truth_candidate_present": truth is not None,
        "alternate_candidate_count": constraints["candidate_count"],
        "single_mate_truth_spans": spans,
        "truth_geometry_informative_pairs": 0 if truth is None else truth["informative_pairs"],
    }
    eligible = (
        truth is not None
        and constraints["candidate_count"] >= 2
        and spans == 0
        and truth["informative_pairs"] >= 2
    )
    checks["reason"] = "pair_informative" if eligible else "failed_pair_informative_definition"
    return eligible, checks


def _result_row(
    cell: dict,
    config_id: str,
    arm: str,
    stratum: str,
    pairs: list[PairObservation],
    config: SolverConfig,
    eligible: bool | None = None,
    eligibility: dict | None = None,
) -> dict:
    started = time.perf_counter()
    candidate_set = generate_candidate_paths(pairs, cell["entrance"], cell["exit"], config)
    if eligible is None:
        eligible, eligibility = _correct_eligibility(cell, candidate_set, config, stratum)
    result = score_secondary_candidates(candidate_set, config)
    sequence = result.get("sequence")
    return {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "locus_id": cell["locus_id"],
        "context": cell["context"],
        "geometry": cell["geometry"],
        "sample_type": cell["sample_type"],
        "technical_seed": cell["technical_seed"],
        "stratum": stratum,
        "config_id": config_id,
        "arm": arm,
        "eligible": eligible,
        "eligibility": eligibility,
        "all_truth_edges_observed": cell["observability"]["all_truth_edges_observed"],
        "truth_edge_observable_fraction": cell["observability"]["truth_edge_observable_fraction"],
        "reported": sequence is not None,
        "exact": sequence == cell["truth_path"] and cell["sample_type"] == "two_strain",
        "result": result,
        "elapsed_seconds": time.perf_counter() - started,
    }


def _macro_rate(rows: list[dict], field: str) -> float:
    by_genome: dict[str, list[bool]] = defaultdict(list)
    for row in rows:
        by_genome[row["accession"]].append(bool(row[field]))
    if not by_genome:
        return 0.0
    return sum(sum(values) / len(values) for values in by_genome.values()) / len(by_genome)


def _summarize(rows: list[dict], config_id: str, stratum: str, arm: str) -> dict:
    group = [
        row for row in rows
        if row["config_id"] == config_id and row["stratum"] == stratum and row["arm"] == arm
    ]
    positive = [row for row in group if row["sample_type"] == "two_strain" and row["eligible"]]
    no_target = [row for row in group if row["sample_type"] == "no_target"]
    contexts = {}
    for context in ("substitution", "tandem_repeat", "donor_segment"):
        subset = [row for row in positive if row["context"] == context]
        contexts[context] = {
            "eligible_cells": len(subset),
            "genome_macro_exact_rate": _macro_rate(subset, "exact"),
        }
    nonrepeat = [row for row in positive if row["context"] != "tandem_repeat"]
    return {
        "config_id": config_id,
        "stratum": stratum,
        "arm": arm,
        "cells": len(group),
        "eligible_positive_cells": len(positive),
        "eligible_genomes": len({row["accession"] for row in positive}),
        "genome_macro_exact_rate": _macro_rate(positive, "exact"),
        "pooled_exact_rate": sum(row["exact"] for row in positive) / max(1, len(positive)),
        "pooled_nonrepeat_exact_rate": sum(row["exact"] for row in nonrepeat) / max(1, len(nonrepeat)),
        "genome_macro_no_target_false_alternate_rate": _macro_rate(no_target, "reported"),
        "contexts": contexts,
        "mean_elapsed_ms": 1000 * sum(row["elapsed_seconds"] for row in group) / max(1, len(group)),
    }


def _ordered_pairs(cell: dict, pairs: list[PairObservation]) -> list[PairObservation]:
    return sorted(
        pairs,
        key=lambda row: hashlib.sha256(f"{SEED}:{cell['cell_id']}:{row.pair_id}".encode()).digest(),
    )


def _constraint_curves(cells: list[dict], contract: dict, selected_weight: float) -> tuple[list[dict], dict]:
    rows = []
    for cell in cells:
        if cell["sample_type"] != "two_strain":
            continue
        config = _config(contract, selected_weight, cell, "long")
        candidate_set = generate_candidate_paths(cell["pairs"], cell["entrance"], cell["exit"], config)
        eligible, eligibility = _correct_eligibility(cell, candidate_set, config, "long")
        if not eligible:
            continue
        correct = _ordered_pairs(cell, cell["pairs"])
        broken = _ordered_pairs(cell, _broken_links(cell["pairs"]))
        for arm, paired in (("correct", correct), ("broken", broken)):
            budgets: list[int | str] = [*PAIR_PREFIXES, "all"]
            for budget in budgets:
                prefix = paired if budget == "all" else paired[: int(budget)]
                summary = paired_path_constraints(candidate_set, config, prefix)
                truth_rank = next(
                    (index for index, row in enumerate(summary["rows"], 1) if row["sequence"] == cell["truth_path"]),
                    None,
                )
                rows.append(
                    {
                        "cell_id": cell["cell_id"],
                        "accession": cell["accession"],
                        "context": cell["context"],
                        "geometry": cell["geometry"],
                        "technical_seed": cell["technical_seed"],
                        "arm": arm,
                        "pair_budget": budget,
                        "candidate_count": summary["candidate_count"],
                        "unique_pair_observations": summary["unique_pair_observations"],
                        "effective_candidate_count": summary["effective_candidate_count"],
                        "surviving_candidate_count": summary["surviving_candidate_count"],
                        "truth_rank": truth_rank,
                        "truth_top": truth_rank == 1,
                        "eligibility": eligibility,
                    }
                )
    eligible_ids = {
        row["cell_id"] for row in rows
        if row["arm"] == "correct" and row["pair_budget"] == "all" and row["unique_pair_observations"] >= 8
    }
    ratios_by_genome: dict[str, list[float]] = defaultdict(list)
    for cell_id in eligible_ids:
        one = next(row for row in rows if row["cell_id"] == cell_id and row["arm"] == "correct" and row["pair_budget"] == 1)
        joint = next(row for row in rows if row["cell_id"] == cell_id and row["arm"] == "correct" and row["pair_budget"] == "all")
        if one["effective_candidate_count"] > 0:
            ratios_by_genome[joint["accession"]].append(
                joint["effective_candidate_count"] / one["effective_candidate_count"]
            )
    genome_ratios = [sum(values) / len(values) for values in ratios_by_genome.values()]
    full = [row for row in rows if row["pair_budget"] == "all" and row["cell_id"] in eligible_ids]
    correct_full = [row for row in full if row["arm"] == "correct"]
    broken_full = [row for row in full if row["arm"] == "broken"]
    summary = {
        "compression_eligible_cells": len(eligible_ids),
        "compression_eligible_genomes": len(ratios_by_genome),
        "genome_macro_joint_to_one_pair_effective_candidate_ratio": (
            sum(genome_ratios) / len(genome_ratios) if genome_ratios else 1.0
        ),
        "correct_truth_top_rate": _macro_rate(correct_full, "truth_top"),
        "broken_truth_top_rate": _macro_rate(broken_full, "truth_top"),
    }
    summary["truth_top_rate_gain"] = summary["correct_truth_top_rate"] - summary["broken_truth_top_rate"]
    return rows, summary


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def run_development() -> dict:
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f3 contract changed")
    contract = json.loads(CONTRACT.read_text())
    source = json.loads(V21B_CONTRACT.read_text())
    short_cells = _short_cells(contract, source)
    long_cells = list(_long_cells(contract, source))
    rows = []
    comparisons = []
    for weight in contract["pair_geometry_weight_grid"]:
        config_id = f"joint_pair_w{weight:.3f}"
        for stratum, cells in (("short", short_cells), ("long", long_cells)):
            for cell in cells:
                config = _config(contract, weight, cell, stratum)
                correct = _result_row(cell, config_id, "correct", stratum, cell["pairs"], config)
                rows.append(correct)
                rows.append(
                    _result_row(
                        cell,
                        config_id,
                        "broken",
                        stratum,
                        _broken_links(cell["pairs"]),
                        config,
                        correct["eligible"],
                        correct["eligibility"],
                    )
                )
                if stratum == "long":
                    rows.append(
                        _result_row(
                            cell,
                            config_id,
                            "wrong_orientation",
                            stratum,
                            _wrong_orientation(cell["pairs"]),
                            config,
                            correct["eligible"],
                            correct["eligibility"],
                        )
                    )
        short_correct = _summarize(rows, config_id, "short", "correct")
        short_broken = _summarize(rows, config_id, "short", "broken")
        long_correct = _summarize(rows, config_id, "long", "correct")
        long_broken = _summarize(rows, config_id, "long", "broken")
        long_wrong = _summarize(rows, config_id, "long", "wrong_orientation")
        comparisons.append(
            {
                "config_id": config_id,
                "weight": weight,
                "short_correct": short_correct,
                "short_broken": short_broken,
                "long_correct": long_correct,
                "long_broken": long_broken,
                "long_wrong_orientation": long_wrong,
                "long_pairing_gain": long_correct["genome_macro_exact_rate"] - long_broken["genome_macro_exact_rate"],
            }
        )
    gates = contract["gates"]
    eligible = [
        row for row in comparisons
        if row["short_correct"]["genome_macro_exact_rate"] >= gates["minimum_short_genome_macro_exact"]
        and row["short_correct"]["pooled_nonrepeat_exact_rate"] >= gates["minimum_short_nonrepeat_exact"]
        and row["short_correct"]["genome_macro_no_target_false_alternate_rate"] <= gates["maximum_no_target_false_alternate"]
    ]
    selected = max(
        eligible or comparisons,
        key=lambda row: (
            row["long_pairing_gain"],
            row["long_correct"]["genome_macro_exact_rate"],
            -row["weight"],
        ),
    )
    curves, curve_summary = _constraint_curves(long_cells, contract, selected["weight"])
    context_deltas = {
        context: selected["long_correct"]["contexts"][context]["genome_macro_exact_rate"]
        - selected["long_broken"]["contexts"][context]["genome_macro_exact_rate"]
        for context in ("substitution", "tandem_repeat", "donor_segment")
    }
    determinism_cells = long_cells[:18]
    deterministic = True
    for cell in determinism_cells:
        config = _config(contract, selected["weight"], cell, "long")
        first = score_secondary_candidates(
            generate_candidate_paths(cell["pairs"], cell["entrance"], cell["exit"], config), config
        )
        second = score_secondary_candidates(
            generate_candidate_paths(cell["pairs"], cell["entrance"], cell["exit"], config), config
        )
        deterministic &= first == second
    peak = _peak_rss_gib()
    gate_results = {
        "short_genome_macro_exact": selected["short_correct"]["genome_macro_exact_rate"]
        >= gates["minimum_short_genome_macro_exact"],
        "short_nonrepeat_exact": selected["short_correct"]["pooled_nonrepeat_exact_rate"]
        >= gates["minimum_short_nonrepeat_exact"],
        "short_no_target_false_alternate": selected["short_correct"]["genome_macro_no_target_false_alternate_rate"]
        <= gates["maximum_no_target_false_alternate"],
        "long_no_target_false_alternate": selected["long_correct"]["genome_macro_no_target_false_alternate_rate"]
        <= gates["maximum_no_target_false_alternate"],
        "pair_informative_genomes": selected["long_correct"]["eligible_genomes"]
        >= gates["minimum_pair_informative_genomes"],
        "pair_informative_cells": selected["long_correct"]["eligible_positive_cells"]
        >= gates["minimum_pair_informative_cells"],
        "long_practical_pairing_gain": selected["long_pairing_gain"]
        >= gates["minimum_long_genome_macro_pairing_gain"],
        "no_context_pairing_regression": min(context_deltas.values()) >= gates["minimum_context_pairing_delta"],
        "joint_candidate_compression": curve_summary["genome_macro_joint_to_one_pair_effective_candidate_ratio"]
        <= gates["maximum_joint_to_one_pair_effective_candidate_ratio"],
        "truth_top_rate_gain": curve_summary["truth_top_rate_gain"] >= gates["minimum_truth_top_rate_gain"],
        "wrong_orientation_not_better": selected["long_correct"]["genome_macro_exact_rate"]
        >= selected["long_wrong_orientation"]["genome_macro_exact_rate"],
        "deterministic": deterministic,
        "peak_rss": peak <= gates["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"],
        "contract_sha256": sha256(CONTRACT),
        "development_only": True,
        "reserved_heldout_opened": False,
        "experimental_unit": contract["experimental_unit"],
        "rows": rows,
        "comparisons": comparisons,
        "selected": selected,
        "constraint_curves": curves,
        "constraint_summary": curve_summary,
        "context_pairing_deltas": context_deltas,
        "determinism_cells": len(determinism_cells),
        "peak_rss_gib": peak,
        "gates": gate_results,
        "passed": all(gate_results.values()),
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run_diagnostic() -> dict:
    """Write a descriptive post-outcome audit without changing frozen gates."""
    result = json.loads(DEVELOPMENT.read_text())
    if result["contract_sha256"] != CONTRACT_SHA256:
        raise RuntimeError("V21f3 development result drift")
    selected_id = result["selected"]["config_id"]
    rows = [row for row in result["rows"] if row["config_id"] == selected_id]
    correct_positive = [
        row for row in rows
        if row["stratum"] == "long"
        and row["arm"] == "correct"
        and row["sample_type"] == "two_strain"
    ]
    eligible = [row for row in correct_positive if row["eligible"]]
    no_target = [
        row for row in rows
        if row["stratum"] == "long"
        and row["arm"] == "correct"
        and row["sample_type"] == "no_target"
    ]

    def exact_summary(subset: list[dict]) -> dict:
        return {
            "cells": len(subset),
            "exact_cells": sum(row["exact"] for row in subset),
            "pooled_exact_rate": sum(row["exact"] for row in subset) / max(1, len(subset)),
            "genome_macro_exact_rate": _macro_rate(subset, "exact"),
        }

    by_geometry = {
        geometry: exact_summary([row for row in eligible if row["geometry"] == geometry])
        for geometry in ("abutting", "gapped_narrow", "gapped_wide")
    }
    by_context_geometry = {
        context: {
            geometry: exact_summary(
                [row for row in eligible if row["context"] == context and row["geometry"] == geometry]
            )
            for geometry in ("abutting", "gapped_narrow", "gapped_wide")
        }
        for context in ("substitution", "tandem_repeat", "donor_segment")
    }
    eligibility_failures = Counter()
    for row in correct_positive:
        checks = row["eligibility"]
        if not checks.get("truth_candidate_present", False):
            eligibility_failures["truth_candidate_absent"] += 1
        if checks.get("alternate_candidate_count", 0) < 2:
            eligibility_failures["fewer_than_two_alternate_candidates"] += 1
        if checks.get("single_mate_truth_spans", 0) > 0:
            eligibility_failures["single_mate_truth_span"] += 1
        if checks.get("truth_geometry_informative_pairs", 0) < 2:
            eligibility_failures["fewer_than_two_truth_geometry_pairs"] += 1
    no_target_reasons = Counter(row["result"]["reason"] or "reconstructed" for row in no_target)
    candidate_counts = {
        sample_type: {
            "cells": len(subset),
            "mean": sum(row["result"]["candidate_count"] for row in subset) / max(1, len(subset)),
            "minimum": min((row["result"]["candidate_count"] for row in subset), default=0),
            "maximum": max((row["result"]["candidate_count"] for row in subset), default=0),
        }
        for sample_type, subset in (
            ("two_strain", correct_positive),
            ("no_target", no_target),
        )
    }
    curves = result["constraint_curves"]
    curve_summary = []
    for arm in ("correct", "broken"):
        for budget in (*PAIR_PREFIXES, "all"):
            subset = [row for row in curves if row["arm"] == arm and row["pair_budget"] == budget]
            normalized = [
                row["effective_candidate_count"] / row["candidate_count"]
                for row in subset
                if row["candidate_count"]
            ]
            curve_summary.append(
                {
                    "arm": arm,
                    "pair_budget": budget,
                    "cells": len(subset),
                    "mean_effective_candidate_fraction": sum(normalized) / max(1, len(normalized)),
                    "genome_macro_truth_top_rate": _macro_rate(subset, "truth_top"),
                }
            )
    per_genome = []
    for accession in sorted({row["accession"] for row in eligible}):
        correct = [
            row for row in rows
            if row["stratum"] == "long"
            and row["arm"] == "correct"
            and row["sample_type"] == "two_strain"
            and row["eligible"]
            and row["accession"] == accession
        ]
        broken = [
            row for row in rows
            if row["stratum"] == "long"
            and row["arm"] == "broken"
            and row["sample_type"] == "two_strain"
            and row["eligible"]
            and row["accession"] == accession
        ]
        correct_rate = sum(row["exact"] for row in correct) / len(correct)
        broken_rate = sum(row["exact"] for row in broken) / len(broken)
        per_genome.append(
            {
                "accession": accession,
                "eligible_cells": len(correct),
                "correct_exact_rate": correct_rate,
                "broken_exact_rate": broken_rate,
                "paired_difference": correct_rate - broken_rate,
            }
        )
    payload = {
        "experiment": "kmer_sphere_v21f3_posthoc_failure_audit",
        "development_result_sha256": sha256(DEVELOPMENT),
        "diagnostic_only": True,
        "confirmatory_gates_changed": False,
        "selected_config_id": selected_id,
        "eligibility": {
            "positive_cells": len(correct_positive),
            "eligible_cells": len(eligible),
            "overlapping_failure_counts": dict(sorted(eligibility_failures.items())),
        },
        "exact_by_geometry": by_geometry,
        "exact_by_context_and_geometry": by_context_geometry,
        "no_target": {
            "cells": len(no_target),
            "false_alternates": sum(row["reported"] for row in no_target),
            "reason_counts": dict(sorted(no_target_reasons.items())),
        },
        "candidate_counts": candidate_counts,
        "constraint_curve": curve_summary,
        "per_genome_pairing_effect": per_genome,
        "interpretation": [
            "joint geometry modestly improves truth rank but does not materially reduce candidate entropy",
            "broken associations compress candidates more strongly but toward incorrect paths",
            "long-path no-target false branches expose path-length-dependent specificity failure",
            "the next remediation must calibrate candidate multiplicity and preserve truth under joint fragment constraints",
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
