"""Replay and confirm the V21f5a state-bounded exact path-cover caller."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path import (
    JointPathCoverConfig,
    RepeatEquivalenceConfig,
    classify_repeat_equivalence,
    infer_minimum_joint_path_cover,
    integrate_presence_and_identity,
)
from kmer_sphere_v21b_observable_benchmark import CONTRACT as V21B_CONTRACT
from kmer_sphere_v21b_observable_benchmark import sha256, text_sha256
from kmer_sphere_v21f4n_repeat_generalization import LOCAL_LENGTH, PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f4v_adaptive_history_certificate as v
import kmer_sphere_v21f4w_geometry_blocked_loci as w
import kmer_sphere_v21f5_integrated_caller as f5


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/80"
PREREG = Path("docs/kmer-sphere-v21f5a-state-bounded-cover-preregistration.md")
DEVELOPMENT = Path("results/kmer_sphere_v21f5a_state_bounded_cover_development.json")
CONTRACT = Path("results/kmer_sphere_v21f5a_state_bounded_cover_contract.json")
CONFIRMATION = Path("results/kmer_sphere_v21f5a_state_bounded_cover_confirmation.json")
CONTRACT_SHA256 = "09d67d8fd2ad4dacdfd28dcc41f7d5e7d5ac526237f797e30a50872d277efb38"
SEED = 2026083001
ACCESSIONS = (
    "GCF_026015365.1",
    "GCF_026015385.1",
    "GCF_026015395.1",
    "GCF_026015445.1",
)
TECHNICAL_SEEDS = tuple(range(2026083001, 2026083005))
CONTROL_SEED = 2026083091
KNOWN_CAPACITY_CELL = (
    "GCF_026015345.1:GCF_026015345.1_v21f5_1:predicted_high:two_strain:"
    "stress_high_signal:8:interrupted:2.0:220:constant:2026082901:v21f5"
)
KNOWN_UNOBSERVABLE_CELL = (
    "GCF_026015295.1:GCF_026015295.1_v21f5_1:predicted_high:two_strain:"
    "low_abundance_wide_insert:5:interrupted:0.5:420:cycle:2026082902:v21f5"
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _cover_config(insert_mean: int) -> JointPathCoverConfig:
    return JointPathCoverConfig(
        expected_insert_mean=insert_mean,
        maximum_linkage_classes=None,
        maximum_evidence_classes=128,
        maximum_complete_paths=4096,
        maximum_partial_states=100_000,
        maximum_cover_states=100_000,
        maximum_optimal_covers=2,
    )


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["geometry_stratum"],
        row["sample_type"], row.get("copies", "none"),
        row.get("topology", "none"), row.get("alternate_depth", 0),
        row["insert_mean"], row["quality_profile"], row["technical_seed"],
        "v21f5a",
    )
    return ":".join(map(str, values))


def _materialize(row: dict, local: str, motif_bases: int):
    cell_seed = int.from_bytes(
        hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest()[:8], "big"
    )
    rng = np.random.default_rng(cell_seed)
    pairs = q._simulate_pairs(
        local, 10.0, row["insert_mean"], row["quality_profile"], rng, "major"
    )
    alternate = None
    if row["sample_type"] == "two_strain":
        alternate, _ = q._construct_alternate(
            local, motif_bases, row["copies"], row["topology"]
        )
        pairs += q._simulate_pairs(
            alternate, row["alternate_depth"], row["insert_mean"],
            row["quality_profile"], rng, "alternate"
        )
    pairs = q._opaque_shuffle(pairs, rng)
    if row["sample_type"] == "systematic_error":
        pairs = q._systematic_cycle_errors(pairs, rng)
    elif row["sample_type"] == "chimera":
        pairs = q._heterogeneous_chimeras(pairs, rng)
    return pairs, alternate


def _run_pairs(row: dict, local: str, pairs, alternate) -> dict:
    presence_stage = v._run_stage(pairs, local, row["insert_mean"], histories=3)
    presence = {
        "status": presence_stage["artifact_presence_status"],
        "reason": presence_stage["artifact_presence_reason"],
        "reference_candidate_count": presence_stage["reference_candidate_count"],
    }
    joint = infer_minimum_joint_path_cover(
        pairs,
        local[PATH_START : PATH_START + 20],
        local[PATH_END - 20 : PATH_END],
        q._residual_config(),
        _cover_config(row["insert_mean"]),
    )
    identity = classify_repeat_equivalence(
        joint, RepeatEquivalenceConfig(minimum_depth_mad_margin=0.5)
    )
    call = integrate_presence_and_identity(presence, identity)
    truth = alternate[PATH_START:PATH_END] if alternate else None
    evidence = v._truth_evidence(pairs, local, truth, row["insert_mean"]) if truth else None
    truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest() if truth else None
    reason = joint.get("reason", "")
    return {
        **row,
        "pair_count": len(pairs),
        "pair_multiset_sha256": q._pairs_sha256(pairs),
        "path_observable": evidence["path_observable"] if evidence else None,
        "presence_observable": evidence["presence_observable"] if evidence else None,
        "identity_observable": (
            evidence["path_observable"] and evidence["presence_observable"]
            if evidence else None
        ),
        "presence_status": presence["status"],
        "structural_identity_status": identity["status"],
        "joint_status": joint["status"],
        "joint_reason": reason,
        "call_status": call["call_status"],
        "h1_emitted": call["h1_emitted"],
        "unique_identity_emitted": call["unique_identity_emitted"],
        "truth_reported": (
            truth_hash in call["reported_member_sequence_sha256"] if truth_hash else None
        ),
        "unique_identity_is_truth": (
            call["reported_sequence_sha256"] == truth_hash
            if call["unique_identity_emitted"] and truth_hash else None
        ),
        "reported_member_count": len(call["reported_member_sequence_sha256"]),
        "reported_member_sequence_sha256": call["reported_member_sequence_sha256"],
        "minimum_component_count": joint.get("minimum_component_count"),
        "structural_identity_suppressed": bool(
            identity.get("selected_sequence_sha256") is not None
            and not call["h1_emitted"]
        ),
        "linkage_class_count": joint.get("linkage_class_count", 0),
        "evidence_class_count": joint.get("evidence_class_count", 0),
        "denoised_complete_path_count": joint.get("denoised_complete_path_count", 0),
        "denoised_peak_states": joint.get("denoised_peak_states", 0),
        "expanded_states": joint.get("expanded_states", 0),
        "resource_bound_exceeded": reason in {
            "evidence_class_bound_exceeded",
            "partial_state_bound_exceeded",
            "complete_path_bound_exceeded",
            "cover_state_bound_exceeded",
            "equivalence_class_bound_exceeded",
        },
        "identity_leaked_without_presence": bool(
            call["reported_member_sequence_sha256"] and not call["presence_passed"]
        ),
        "reference_candidate_count": (
            presence["reference_candidate_count"]
            + joint.get("reference_candidate_count", 0)
        ),
    }


def _run_cell(row: dict, local: str, motif_bases: int, materializer=None) -> dict:
    materializer = materializer or _materialize
    pairs, alternate = materializer(row, local, motif_bases)
    return _run_pairs(row, local, pairs, alternate)


def run_development() -> dict:
    contract = json.loads(f5.CONTRACT.read_text())
    frozen = json.loads(f5.CONFIRMATION.read_text())
    old = {row["cell_id"]: row for row in frozen["rows"]}
    loci = q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        pairs, alternate = f5._materialize(source, local, motif_bases)
        result = _run_pairs(source, local, pairs, alternate)
        prior = old[source["cell_id"]]
        result["old_joint_status"] = prior["joint_status"]
        result["old_call_status"] = prior["call_status"]
        result["completed_call_retained"] = (
            result["call_status"] == prior["call_status"]
            and result["reported_member_sequence_sha256"]
            == prior["reported_member_sequence_sha256"]
            if prior["joint_status"] != "search_incomplete_ambiguous" else None
        )
        rows.append(result)
    capacity = next(row for row in rows if row["cell_id"] == KNOWN_CAPACITY_CELL)
    unobservable = next(row for row in rows if row["cell_id"] == KNOWN_UNOBSERVABLE_CELL)
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    observable = [row for row in positives if row["identity_observable"]]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    summary = {
        "cells": len(rows),
        "known_capacity_status": capacity["call_status"],
        "known_capacity_linkage_classes": capacity["linkage_class_count"],
        "known_capacity_truth_reported": capacity["truth_reported"],
        "known_capacity_peak_states": capacity["denoised_peak_states"],
        "known_unobservable_status": unobservable["joint_status"],
        "completed_calls_retained": sum(row["completed_call_retained"] is True for row in rows),
        "completed_calls_compared": sum(row["completed_call_retained"] is not None for row in rows),
        "observable_incorrect_unique": sum(
            row["unique_identity_emitted"] and row["unique_identity_is_truth"] is not True
            for row in observable
        ),
        "control_h1": sum(row["h1_emitted"] for row in controls),
        "control_unique": sum(row["unique_identity_emitted"] for row in controls),
        "resource_bound_exceeded": sum(row["resource_bound_exceeded"] for row in rows),
        "identity_leaks_without_presence": sum(row["identity_leaked_without_presence"] for row in rows),
    }
    checks = {
        "capacity_recovered": (
            capacity["linkage_class_count"] == 13
            and capacity["truth_reported"] is True
            and capacity["call_status"] == "h1_path_set_equivalence"
        ),
        "unobservable_abstained": (
            unobservable["joint_status"] == "search_incomplete_ambiguous"
            and unobservable["joint_reason"] == "no_complete_major_path"
            and not unobservable["h1_emitted"]
        ),
        "completed_calls_retained": (
            summary["completed_calls_retained"] == summary["completed_calls_compared"]
        ),
        "no_incorrect_unique": summary["observable_incorrect_unique"] == 0,
        "no_control_h1": summary["control_h1"] == 0,
        "no_control_unique": summary["control_unique"] == 0,
        "no_resource_bound": summary["resource_bound_exceeded"] == 0,
        "no_identity_leak": summary["identity_leaks_without_presence"] == 0,
        "zero_reference_candidates": not any(row["reference_candidate_count"] for row in rows),
    }
    payload = {
        "experiment": "v21f5a_revealed_state_bound_replay",
        "issue": ISSUE,
        "summary": summary,
        "checks": checks,
        "passed": all(checks.values()),
        "rows": rows,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _choose_loci(sequence: str, accession: str) -> list[dict]:
    rng = np.random.default_rng(int.from_bytes(
        hashlib.sha256(f"{SEED}:{accession}:loci".encode()).digest()[:8], "big"
    ))
    positions = rng.permutation(np.arange(5000, len(sequence) - 5000, 1291))
    output = []
    occupied = []
    for stratum, motif_bases in (("predicted_high", 6), ("companion", 10)):
        for position in positions:
            start = int(position) - LOCAL_LENGTH // 2
            if any(abs(start - prior) < 3000 for prior in occupied):
                continue
            local = w._eligible_local(sequence, start)
            if local is None:
                continue
            geometry = w._geometry(local, motif_bases)
            if geometry["predicted_high_pressure"] != (stratum == "predicted_high"):
                continue
            occupied.append(start)
            motif = local[200 : 200 + motif_bases]
            output.append({
                "locus_id": f"{accession}_v21f5a_{len(output) + 1}",
                "contig_start": start,
                "geometry_stratum": stratum,
                "motif_bases": motif_bases,
                "local_sha256": text_sha256(local),
                "motif_sha256": text_sha256(motif),
                "entrance_sha256": text_sha256(local[PATH_START : PATH_START + 20]),
                "exit_sha256": text_sha256(local[PATH_END - 20 : PATH_END]),
                "geometry": geometry,
            })
            break
        else:
            raise RuntimeError(f"unable to choose {stratum} locus for {accession}")
    return output


def _positive(accession: str, locus: dict, technical_seed: int) -> dict:
    row = {
        "accession": accession,
        "locus_id": locus["locus_id"],
        "geometry_stratum": locus["geometry_stratum"],
        "sample_type": "two_strain",
        "copies": 8,
        "topology": "interrupted",
        "alternate_depth": 2.0,
        "insert_mean": 220,
        "quality_profile": "constant",
        "technical_seed": technical_seed,
    }
    row["cell_id"] = _cell_id(row)
    return row


def _control(accession: str, locus: dict, kind: str) -> dict:
    insert, quality = (420, "cycle") if kind == "chimera" else (220, "constant")
    row = {
        "accession": accession,
        "locus_id": locus["locus_id"],
        "geometry_stratum": locus["geometry_stratum"],
        "sample_type": kind,
        "insert_mean": insert,
        "quality_profile": quality,
        "technical_seed": CONTROL_SEED,
    }
    row["cell_id"] = _cell_id(row)
    return row


def prepare_contract() -> dict:
    development = json.loads(DEVELOPMENT.read_text())
    if not development["passed"]:
        raise RuntimeError("V21f5a development replay failed")
    v21b = json.loads(V21B_CONTRACT.read_text())
    prior_accessions = {row["accession"] for row in v21b["panel"]}
    prior_accessions.update(block["accession"] for block in json.loads(f5.CONTRACT.read_text())["panel"])
    if set(ACCESSIONS) & prior_accessions:
        raise RuntimeError("V21f5a accessions overlap prior V21 panels")
    panel = []
    cells = []
    for accession in ACCESSIONS:
        fasta = q._fasta_path(accession)
        sequence = q._load_longest(fasta)
        loci = _choose_loci(sequence, accession)
        panel.append({
            "accession": accession,
            "fasta_path": str(fasta),
            "fasta_sha256": sha256(fasta),
            "longest_contig_sha256": text_sha256(sequence),
            "loci": loci,
        })
        for locus in loci:
            cells.extend(_positive(accession, locus, seed) for seed in TECHNICAL_SEEDS)
            cells.extend(_control(accession, locus, kind) for kind in (
                "no_target", "systematic_error", "chimera"
            ))
    cells.sort(key=lambda row: hashlib.sha256(
        f"{SEED}:{row['cell_id']}".encode()
    ).digest())
    config = _cover_config(220)
    payload = {
        "schema_version": 1,
        "experiment": "v21f5a_fresh_state_bounded_confirmation",
        "status": "frozen_before_fresh_read_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "genome by locus; four technical seeds nested",
        "panel": panel,
        "cells": cells,
        "counts": {
            "genomes": len(panel),
            "genome_loci": sum(len(block["loci"]) for block in panel),
            **dict(sorted(Counter(row["sample_type"] for row in cells).items())),
        },
        "fixed_condition": {
            "copies": 8, "topology": "interrupted", "alternate_depth": 2.0,
            "insert_mean": 220, "quality_profile": "constant",
        },
        "fixed_resource_envelope": config.__dict__,
        "gates": {
            "minimum_high_identity_observable": 4,
            "minimum_companion_identity_observable": 4,
            "minimum_evaluable_units": 4,
            "minimum_completed_over_old_linkage_ceiling": 1,
            "minimum_unit_macro_presence_h1_coverage": 0.70,
            "minimum_unit_macro_truth_reported_recovery": 0.70,
            "minimum_h1_conditional_truth_reported": 0.80,
            "minimum_unit_macro_correct_unique_recovery": 0.25,
            "maximum_incorrect_observable_unique": 0,
            "maximum_presence_unobservable_h1": 0,
            "maximum_control_h1": 0,
            "maximum_control_unique": 0,
            "maximum_identity_leaks_without_presence": 0,
            "maximum_resource_bound_exceeded": 0,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True,
            "deterministic": True,
        },
        "caller_input_excludes": [
            "truth_sequence", "source_label", "sample_type", "fragment_start",
            "realized_insert", "observability", "reference_candidate_sequences",
            "permutation_null",
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/joint_path_cover.py": sha256(Path("helixatlas_path/joint_path_cover.py")),
            "helixatlas_path/caller_integration.py": sha256(Path("helixatlas_path/caller_integration.py")),
            "helixatlas_path/repeat_equivalence.py": sha256(Path("helixatlas_path/repeat_equivalence.py")),
            str(DEVELOPMENT): sha256(DEVELOPMENT),
        },
        "stopping_rule": "freeze any failed gate without post-outcome repair; V21g remains sealed",
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _summarize(rows: list[dict]) -> tuple[dict, list[dict]]:
    base = f5._basic_summary(rows)
    macro = f5._unit_macro(rows)
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    identity = [row for row in positives if row["identity_observable"]]
    h1_identity = [row for row in identity if row["h1_emitted"]]
    summary = {
        **base,
        **{key: value for key, value in macro.items() if key != "units"},
        "high_identity_observable": sum(
            row["identity_observable"] and row["geometry_stratum"] == "predicted_high"
            for row in positives
        ),
        "companion_identity_observable": sum(
            row["identity_observable"] and row["geometry_stratum"] == "companion"
            for row in positives
        ),
        "h1_conditional_truth_reported": (
            sum(row["truth_reported"] is True for row in h1_identity) / len(h1_identity)
            if h1_identity else 0.0
        ),
        "presence_unobservable_h1": sum(
            row["h1_emitted"] and not row["presence_observable"] for row in positives
        ),
        "completed_over_old_linkage_ceiling": sum(
            row["linkage_class_count"] > 12 and not row["resource_bound_exceeded"]
            and row["joint_status"] != "search_incomplete_ambiguous" for row in rows
        ),
        "maximum_linkage_classes": max(row["linkage_class_count"] for row in rows),
        "maximum_evidence_classes": max(row["evidence_class_count"] for row in rows),
        "maximum_complete_paths": max(row["denoised_complete_path_count"] for row in rows),
        "maximum_peak_states": max(row["denoised_peak_states"] for row in rows),
        "resource_bound_exceeded": sum(row["resource_bound_exceeded"] for row in rows),
        "reference_candidate_count": sum(row["reference_candidate_count"] for row in rows),
    }
    return summary, macro["units"]


def run_confirmation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f5a contract changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source changed: {path}")
    loci = q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        rows.append(_run_cell(source, local, motif_bases))
    summary, unit_rows = _summarize(rows)
    gates = contract["gates"]
    checks = {
        "high_identity_observable": summary["high_identity_observable"] >= gates["minimum_high_identity_observable"],
        "companion_identity_observable": summary["companion_identity_observable"] >= gates["minimum_companion_identity_observable"],
        "evaluable_units": summary["evaluable_units"] >= gates["minimum_evaluable_units"],
        "old_ceiling_exercised": summary["completed_over_old_linkage_ceiling"] >= gates["minimum_completed_over_old_linkage_ceiling"],
        "presence_h1_coverage": summary["unit_macro_presence_h1_coverage"] >= gates["minimum_unit_macro_presence_h1_coverage"],
        "truth_reported_recovery": summary["unit_macro_truth_reported_recovery"] >= gates["minimum_unit_macro_truth_reported_recovery"],
        "h1_conditional_truth_reported": summary["h1_conditional_truth_reported"] >= gates["minimum_h1_conditional_truth_reported"],
        "correct_unique_recovery": summary["unit_macro_correct_unique_recovery"] >= gates["minimum_unit_macro_correct_unique_recovery"],
        "incorrect_observable_unique": summary["observable_incorrect_unique"] <= gates["maximum_incorrect_observable_unique"],
        "presence_unobservable_h1": summary["presence_unobservable_h1"] <= gates["maximum_presence_unobservable_h1"],
        "control_h1": summary["control_h1"] <= gates["maximum_control_h1"],
        "control_unique": summary["control_unique"] <= gates["maximum_control_unique"],
        "identity_leaks_without_presence": summary["identity_leaks_without_presence"] <= gates["maximum_identity_leaks_without_presence"],
        "resource_bound_exceeded": summary["resource_bound_exceeded"] <= gates["maximum_resource_bound_exceeded"],
        "zero_reference_candidates": summary["reference_candidate_count"] == 0,
        "rss": _peak_rss_gib() <= gates["maximum_peak_rss_gib"],
        "reserved_heldout_sealed": not any(
            row["accession"] in set(contract["sealed_reserved_heldout_accessions"])
            for row in rows
        ),
    }
    first = contract["cells"][0]
    local, motif_bases = loci[first["locus_id"]]
    checks["deterministic"] = _run_cell(first, local, motif_bases) == rows[0]
    payload = {
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "summary": summary,
        "unit_rows": unit_rows,
        "checks": checks,
        "passed": all(checks.values()),
        "v21g_design_review_authorized": all(checks.values()),
        "reserved_heldout_opened": False,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rows,
    }
    CONFIRMATION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("develop", "prepare", "confirm"))
    mode = parser.parse_args().mode
    result = {
        "develop": run_development,
        "prepare": prepare_contract,
        "confirm": run_confirmation,
    }[mode]()
    print(json.dumps({
        "mode": mode,
        "passed": result.get("passed"),
        "summary": result.get("summary"),
        "checks": result.get("checks"),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
