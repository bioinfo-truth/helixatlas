"""Run the frozen V21f6g long-path calibration on development genomes."""

from __future__ import annotations

import hashlib
import json
import resource
import time
from collections import Counter, defaultdict
from pathlib import Path

from helixatlas_path import (
    FactorSetConfig,
    JointEquivalenceConfig,
    PathLanguage,
    PathletDenoiseConfig,
    discover_independent_overlapping_factor_sets,
    discover_pairwise_quality_pathlet_factors,
    infer_factor_set_union_equivalence,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _load_panel, _truth
from kmer_sphere_v21e_pair_geometry import _broken_links
import kmer_sphere_v21f3_pair_constraints as f3


CONTRACT = Path("results/kmer_sphere_v21f6g_long_path_calibration_contract.json")
RESULT = Path("results/kmer_sphere_v21f6g_long_path_calibration.json")
V21B = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21F3 = Path("results/kmer_sphere_v21f3_pair_constraint_development.json")


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _macro_rate(rows: list[dict], field: str) -> float:
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["accession"]].append(bool(row[field]))
    return float(sum(sum(values) / len(values) for values in grouped.values()) / len(grouped)) if grouped else 0.0


def _run_arm(cell: dict, local: str, truth: str | None, arm: str) -> dict:
    pairs = cell["pairs"] if arm == "correct" else _broken_links(cell["pairs"])
    started = time.perf_counter()
    denoise = PathletDenoiseConfig(
        expected_insert_mean=cell["insert_mean"],
        insert_sd=cell["insert_sd"],
    )
    set_config = FactorSetConfig()
    scope = "v21f6g:" + hashlib.sha256(
        f"{cell['cell_id']}:{arm}".encode()
    ).hexdigest()[:16]
    proposals = discover_pairwise_quality_pathlet_factors(
        pairs, local, 120, 480, denoise, set_config, scope
    )
    sets = discover_independent_overlapping_factor_sets(
        proposals.factors, set_config, scope
    ) if proposals.factors else None
    base = PathLanguage.unconstrained(
        360, entrance_anchor_bases=20, exit_anchor_bases=20
    )
    union = (
        infer_factor_set_union_equivalence(
            base,
            sets,
            JointEquivalenceConfig(maximum_component_log_weight_drop=2.0),
        )
        if sets is not None else None
    )
    h1 = bool(union and union.status == "factor_set_union_equivalence")
    resource_bound = (
        proposals.audit["status"] == "resource_bound_exceeded"
        or bool(sets and sets.audit["status"] == "resource_bound_exceeded")
        or bool(union and union.status == "resource_bound_exceeded")
    )
    source_reuse = sum(
        len(row.source_ids) != len(set(row.source_ids))
        for row in (() if sets is None else sets.factor_sets)
    )
    exact = union.exact_sequence if h1 else None
    return {
        "cell_id": cell["cell_id"],
        "accession": cell["accession"],
        "locus_id": cell["locus_id"],
        "context": cell["context"],
        "sample_type": cell["sample_type"],
        "arm": arm,
        "pair_count": len(pairs),
        "proposal_status": proposals.audit["status"],
        "proposal_factor_count": len(proposals.factors),
        "factor_set_status": None if sets is None else sets.audit["status"],
        "factor_set_count": 0 if sets is None else len(sets.factor_sets),
        "h1_emitted": h1,
        "truth_accepted": union.accepts(truth) if h1 and truth else None,
        "truth_supporting_matching_count": (
            union.supporting_alternative_count(truth)
            if h1 and truth else None
        ),
        "exact_sequence_emitted": exact is not None,
        "exact_is_truth": exact == truth if exact is not None and truth else None,
        "source_reuse_violations": source_reuse,
        "resource_bound": resource_bound,
        "rank_pruning_used": bool(
            proposals.audit.get("rank_pruning_used", False)
            or (sets and sets.audit.get("rank_pruning_used", False))
            or (union and union.audit.get("rank_pruning_used", False))
        ),
        "reference_candidate_count": (
            proposals.audit.get("reference_candidate_count", 0)
            + (0 if sets is None else sets.audit.get("reference_candidate_count", 0))
            + (0 if union is None else union.audit.get("reference_candidate_count", 0))
        ),
        "elapsed_seconds": time.perf_counter() - started,
    }


def run() -> dict:
    contract = json.loads(CONTRACT.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"frozen source drift: {name}")
    source = json.loads(V21B.read_text())
    f3_result = json.loads(V21F3.read_text())
    selected = f3_result["selected"]
    panel, sequences = _load_panel(source)
    lookup = {
        (genome["accession"], locus["locus_id"]): (genome, locus)
        for genome in panel for locus in genome["loci"]
    }
    locked = contract["locked_slice"]
    cells = [
        cell for cell in f3._long_cells(
            json.loads(f3.CONTRACT.read_text()), source
        )
        if cell["geometry"] == locked["geometry"]
        and cell["technical_seed"] == locked["technical_seed"]
    ]
    rows = []
    for index, cell in enumerate(cells, 1):
        genome, locus = lookup[(cell["accession"], cell["locus_id"])]
        local, alternate, _ = _truth(genome, locus, sequences, source)
        truth = alternate[120:480] if cell["sample_type"] == "two_strain" else None
        for arm in ("correct", "broken"):
            rows.append(_run_arm(cell, local, truth, arm))
        print(f"V21f6g cell {index}/{len(cells)}", flush=True)

    correct_positive = [
        row for row in rows
        if row["arm"] == "correct" and row["sample_type"] == "two_strain"
    ]
    broken_positive = [
        row for row in rows
        if row["arm"] == "broken" and row["sample_type"] == "two_strain"
    ]
    no_target = [
        row for row in rows
        if row["arm"] == "correct" and row["sample_type"] == "no_target"
    ]
    for row in correct_positive + broken_positive:
        row["recovered"] = bool(row["h1_emitted"] and row["truth_accepted"])
    correct_rate = _macro_rate(correct_positive, "recovered")
    broken_rate = _macro_rate(broken_positive, "recovered")
    contexts = {}
    for context in locked["contexts"]:
        correct = [row for row in correct_positive if row["context"] == context]
        broken = [row for row in broken_positive if row["context"] == context]
        contexts[context] = {
            "correct_recovery": _macro_rate(correct, "recovered"),
            "broken_recovery": _macro_rate(broken, "recovered"),
            "delta": _macro_rate(correct, "recovered") - _macro_rate(broken, "recovered"),
        }
    short = {
        "genome_macro_exact": selected["short_correct"]["genome_macro_exact_rate"],
        "nonrepeat_exact": selected["short_correct"]["pooled_nonrepeat_exact_rate"],
        "no_target_false_alternate": selected["short_correct"]["genome_macro_no_target_false_alternate_rate"],
    }
    summary = {
        "cells": len(cells),
        "rows": len(rows),
        "short": short,
        "long_correct_genome_macro_recovery": correct_rate,
        "long_broken_genome_macro_recovery": broken_rate,
        "long_pairing_gain": correct_rate - broken_rate,
        "contexts": contexts,
        "long_no_target_h1_rate": sum(row["h1_emitted"] for row in no_target) / len(no_target),
        "incorrect_exact": sum(
            row["exact_sequence_emitted"] and row["exact_is_truth"] is not True
            for row in rows if row["sample_type"] == "two_strain"
        ),
        "source_reuse_violations": sum(row["source_reuse_violations"] for row in rows),
        "resource_bound": sum(row["resource_bound"] for row in rows),
        "rank_pruning": sum(row["rank_pruning_used"] for row in rows),
        "reference_candidate_count": sum(row["reference_candidate_count"] for row in rows),
        "maximum_cell_runtime_seconds": max(row["elapsed_seconds"] for row in rows),
        "peak_rss_gib": _peak_rss_gib(),
        "correct_status_counts": dict(sorted(Counter(
            row["factor_set_status"] or row["proposal_status"]
            for row in rows if row["arm"] == "correct"
        ).items())),
    }
    gates = contract["gates"]
    checks = {
        "short_genome_macro_exact": short["genome_macro_exact"] >= gates["minimum_short_genome_macro_exact"],
        "short_nonrepeat_exact": short["nonrepeat_exact"] >= gates["minimum_short_nonrepeat_exact"],
        "short_no_target": short["no_target_false_alternate"] <= gates["maximum_short_no_target_false_alternate"],
        "long_correct_recovery": correct_rate >= gates["minimum_long_correct_genome_macro_recovery"],
        "long_pairing_gain": summary["long_pairing_gain"] >= gates["minimum_long_pairing_gain"],
        "context_nonregression": min(row["delta"] for row in contexts.values()) >= gates["maximum_context_pairing_delta_floor"],
        "long_no_target": summary["long_no_target_h1_rate"] <= gates["maximum_long_no_target_h1_rate"],
        "no_incorrect_exact": summary["incorrect_exact"] <= gates["maximum_incorrect_exact"],
        "no_source_reuse": summary["source_reuse_violations"] <= gates["maximum_source_reuse_violations"],
        "no_resource_bound": summary["resource_bound"] <= gates["maximum_resource_bound"],
        "no_rank_pruning": summary["rank_pruning"] <= gates["maximum_rank_pruning"],
        "zero_reference_candidates": summary["reference_candidate_count"] <= gates["maximum_reference_candidates"],
        "runtime": summary["maximum_cell_runtime_seconds"] <= gates["maximum_cell_runtime_seconds"],
        "rss": summary["peak_rss_gib"] <= gates["maximum_peak_rss_gib"],
        "reserved_heldout_sealed": not any(
            row["accession"] in set(contract["reserved_heldout_accessions"])
            for row in rows
        ),
    }
    return {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "issue": contract["issue"],
        "status": "locked_development_calibration_not_heldout",
        "contract_sha256": sha256(CONTRACT),
        "passed": all(checks.values()),
        "checks": checks,
        "summary": summary,
        "row_count": len(rows),
        "rows_sha256": hashlib.sha256(json.dumps(
            rows, sort_keys=True, separators=(",", ":")
        ).encode()).hexdigest(),
        "reserved_heldout_opened": False,
        "decision": "authorize_v21g_contract" if all(checks.values()) else "keep_v21g_sealed",
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
