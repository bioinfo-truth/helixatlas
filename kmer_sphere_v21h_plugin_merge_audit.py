"""Run the frozen V21h plugin-opinion and merge-boundary development audit."""

from __future__ import annotations

import copy
import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

from helixatlas_path import (
    BaseConstraintPlugin,
    FragmentIntervalConstraint,
    PairedPathletConstraintPlugin,
    PathLanguage,
    SoftEvidencePlugin,
    apply_constraint_plugins,
    certify_plugin_order_invariance,
    merge_constraint_opinions,
    publish_constraint_opinions,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _load_panel, _truth
from kmer_sphere_v21f6g_long_path_calibration import _peak_rss_gib
from kmer_sphere_v21f6h_implicit_witness import _run_arm
import kmer_sphere_v21f3_pair_constraints as f3


CONTRACT = Path("results/kmer_sphere_v21h_plugin_merge_audit_contract.json")
RESULT = Path("results/kmer_sphere_v21h_plugin_merge_audit.json")
V21B = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21F3 = Path("results/kmer_sphere_v21f3_pair_constraint_development.json")


def _macro_rate(rows: list[dict], field: str) -> float:
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["accession"]].append(bool(row[field]))
    if not grouped:
        return 0.0
    return float(sum(sum(values) / len(values) for values in grouped.values()) / len(grouped))


def _architecture_audit() -> dict:
    initial = PathLanguage.unconstrained(4)
    hard = BaseConstraintPlugin("local-path", ("A", "ACGT", "ACGT", "T"))
    paired = PairedPathletConstraintPlugin(
        "paired-link",
        (),
        (FragmentIntervalConstraint(
            "fragment:1", "pair:1", 0, 2, 1, 2, 0.5
        ),),
    )
    soft = SoftEvidencePlugin("quality", "phred", 0.0, "quality-payload")
    plugins = (hard, paired, soft)
    opinions = publish_constraint_opinions(initial, plugins)
    merged, merge_audit = merge_constraint_opinions(initial, opinions)
    certificate = certify_plugin_order_invariance(initial, plugins)

    sequences = tuple("".join(values) for values in itertools.product("ACGT", repeat=4))
    input_members = {sequence for sequence in sequences if initial.accepts(sequence)}
    output_members = {sequence for sequence in sequences if merged.accepts(sequence)}

    stale_rejected = False
    changed, _ = apply_constraint_plugins(initial, (soft,))
    try:
        merge_constraint_opinions(changed, opinions)
    except ValueError as error:
        stale_rejected = "stale plugin opinion" in str(error)

    first = BaseConstraintPlugin("conflict-a", ("A", "ACGT", "ACGT", "ACGT"))
    second = BaseConstraintPlugin("conflict-c", ("C", "ACGT", "ACGT", "ACGT"))
    conflict_opinions = publish_constraint_opinions(initial, (first, second))
    conflict, conflict_audit = merge_constraint_opinions(initial, conflict_opinions)

    checks = {
        "same_input_snapshot": len({row.input_state_sha256 for row in opinions}) == 1,
        "merged_output_is_input_subset": output_members <= input_members,
        "merge_subset_certificate": merge_audit.output_is_input_subset,
        "plugin_order_invariant": (
            certificate["membership_order_invariant"]
            and certificate["state_order_invariant"]
        ),
        "stale_opinion_rejected": stale_rejected,
        "joint_conflict_explicit": (
            conflict.is_empty
            and conflict_audit.empty_after
            and set(conflict_audit.conflict_constraint_ids)
            == {"conflict-a", "conflict-c"}
        ),
        "paired_does_not_create_members": output_members <= input_members,
        "paired_provenance_retained": opinions[1].evidence_ids == ("pair:1",),
    }
    return {
        "passed": all(checks.values()),
        "checks": checks,
        "input_member_count": len(input_members),
        "output_member_count": len(output_members),
        "opinions": [row.to_dict() for row in opinions],
        "merge": merge_audit.to_dict(),
        "order_count": certificate["order_count"],
    }


def _geometry_summary(rows: list[dict], geometry: str, contexts: list[str]) -> dict:
    selected = [row for row in rows if row["geometry"] == geometry]
    correct = [
        row for row in selected
        if row["arm"] == "correct" and row["sample_type"] == "two_strain"
    ]
    broken = [
        row for row in selected
        if row["arm"] == "broken" and row["sample_type"] == "two_strain"
    ]
    no_target = [
        row for row in selected
        if row["arm"] == "correct" and row["sample_type"] == "no_target"
    ]
    context_rows = {}
    for context in contexts:
        left = [row for row in correct if row["context"] == context]
        right = [row for row in broken if row["context"] == context]
        correct_rate = _macro_rate(left, "recovered")
        broken_rate = _macro_rate(right, "recovered")
        context_rows[context] = {
            "correct_recovery": correct_rate,
            "broken_recovery": broken_rate,
            "delta": correct_rate - broken_rate,
        }
    correct_rate = _macro_rate(correct, "recovered")
    broken_rate = _macro_rate(broken, "recovered")
    return {
        "correct_recovery": correct_rate,
        "broken_recovery": broken_rate,
        "delta": correct_rate - broken_rate,
        "contexts": context_rows,
        "no_target_h1_rate": sum(row["h1_emitted"] for row in no_target) / len(no_target),
        "resource_bound_arms": sum(row["resource_bound"] for row in selected),
        "status_counts": dict(sorted(Counter(
            row["witness_status"] or row["proposal_status"] for row in selected
        ).items())),
    }


def run(contract_path: Path = CONTRACT) -> dict:
    contract = json.loads(contract_path.read_text())
    for name, expected in contract["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"frozen source drift: {name}")

    architecture = _architecture_audit()
    source = json.loads(V21B.read_text())
    panel, sequences = _load_panel(source)
    reserved = set(contract["reserved_heldout_accessions"])
    if any(genome["accession"] in reserved for genome in panel):
        raise RuntimeError("reserved heldout genome entered V21h development panel")
    lookup = {
        (genome["accession"], locus["locus_id"]): (genome, locus)
        for genome in panel for locus in genome["loci"]
    }
    generator_contract = copy.deepcopy(json.loads(f3.CONTRACT.read_text()))
    generator_contract["strata"]["long_pair_geometry_identifiable"]["technical_seeds"] = [
        contract["locked_slice"]["technical_seed"]
    ]
    geometries = set(contract["locked_slice"]["geometries"])
    cells = [
        cell for cell in f3._long_cells(generator_contract, source)
        if cell["geometry"] in geometries
    ]

    rows = []
    for index, cell in enumerate(cells, 1):
        genome, locus = lookup[(cell["accession"], cell["locus_id"])]
        local, alternate, _ = _truth(genome, locus, sequences, source)
        truth = alternate[120:480] if cell["sample_type"] == "two_strain" else None
        for arm in ("correct", "broken"):
            row = _run_arm(cell, local, truth, arm, contract)
            row["geometry"] = cell["geometry"]
            row["recovered"] = bool(row["h1_emitted"] and row["truth_accepted"])
            rows.append(row)
        print(f"V21h cell {index}/{len(cells)}", flush=True)

    contexts = contract["locked_slice"]["contexts"]
    narrow = _geometry_summary(rows, "gapped_narrow", contexts)
    wide = _geometry_summary(rows, "gapped_wide", contexts)
    positive = [row for row in rows if row["sample_type"] == "two_strain"]
    summary = {
        "architecture": architecture,
        "cells": len(cells),
        "rows": len(rows),
        "narrow": narrow,
        "wide": wide,
        "all_input_languages_accept_truth": all(
            row["input_language_truth_accepted"] is True for row in positive
        ),
        "all_emitted_plugin_inputs_match": all(
            row["plugin_inputs_match"] is True
            for row in positive if row["h1_emitted"]
        ),
        "all_emitted_outputs_are_input_subsets": all(
            row["merged_outputs_are_input_subsets"] is True
            for row in positive if row["h1_emitted"]
        ),
        "input_language_status_counts": dict(sorted(Counter(
            row["input_language_status"] for row in positive
        ).items())),
        "resource_bound_arms": sum(row["resource_bound"] for row in rows),
        "maximum_cell_runtime_seconds": max(row["elapsed_seconds"] for row in rows),
        "peak_rss_gib": _peak_rss_gib(),
        "rank_pruning": sum(row["rank_pruning_used"] for row in rows),
        "reference_candidate_count": sum(row["reference_candidate_count"] for row in rows),
        "source_reuse_violations": sum(row["source_reuse_violations"] for row in rows),
    }
    gates = contract["gates"]
    checks = {
        "architecture_contract": architecture["passed"],
        "plugin_inputs_match": summary["all_emitted_plugin_inputs_match"],
        "merged_outputs_are_subsets": summary["all_emitted_outputs_are_input_subsets"],
        "wide_pairing_gain": wide["delta"] >= gates["minimum_wide_pairing_gain"],
        "wide_context_nonregression": min(
            row["delta"] for row in wide["contexts"].values()
        ) >= gates["minimum_context_pairing_delta"],
        "narrow_pairing_gain": narrow["delta"] >= gates["minimum_narrow_pairing_gain"],
        "narrow_context_nonregression": min(
            row["delta"] for row in narrow["contexts"].values()
        ) >= gates["minimum_context_pairing_delta"],
        "no_target_safety": max(
            narrow["no_target_h1_rate"], wide["no_target_h1_rate"]
        ) <= gates["maximum_no_target_h1_rate"],
        "no_resource_bound": summary["resource_bound_arms"] <= gates["maximum_resource_bound"],
        "no_rank_pruning": summary["rank_pruning"] <= gates["maximum_rank_pruning"],
        "zero_reference_candidates": summary["reference_candidate_count"] <= gates["maximum_reference_candidates"],
        "no_source_reuse": summary["source_reuse_violations"] <= gates["maximum_source_reuse_violations"],
        "runtime": summary["maximum_cell_runtime_seconds"] <= gates["maximum_cell_runtime_seconds"],
        "rss": summary["peak_rss_gib"] < gates["maximum_peak_rss_gib"],
        "reserved_heldout_sealed": not any(row["accession"] in reserved for row in rows),
    }
    rows_hash = hashlib.sha256(json.dumps(
        rows, sort_keys=True, separators=(",", ":")
    ).encode()).hexdigest()
    return {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "issue": contract["issue"],
        "status": "completed_development_audit",
        "contract_sha256": sha256(contract_path),
        "passed": all(checks.values()),
        "checks": checks,
        "summary": summary,
        "row_count": len(rows),
        "rows_sha256": rows_hash,
        "reserved_heldout_opened": False,
        "decision": (
            "authorize_new_disjoint_requalification_design"
            if all(checks.values())
            else "retain_v19_and_repair_pair_independent_path_input"
        ),
    }


if __name__ == "__main__":
    payload = run()
    encoded = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    RESULT.write_text(encoded)
    print(encoded, end="")
