"""Develop, freeze, and confirm V21f5b error-aware hypothesis classes."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from helixatlas_path import (
    FragmentJackknifeConfig,
    JointPathCoverConfig,
    RepeatEquivalenceConfig,
    build_fragment_error_hypothesis_class,
    infer_minimum_joint_path_cover,
    integrate_presence_and_identity,
    resolve_fragment_error_hypothesis_class,
)
from kmer_sphere_v21b_observable_benchmark import CONTRACT as V21B_CONTRACT
from kmer_sphere_v21b_observable_benchmark import sha256, text_sha256
from kmer_sphere_v21f4n_repeat_generalization import LOCAL_LENGTH, PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f4v_adaptive_history_certificate as v
import kmer_sphere_v21f4w_geometry_blocked_loci as w
import kmer_sphere_v21f5_integrated_caller as f5
import kmer_sphere_v21f5a_state_bounded_cover as a


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/82"
PREREG = Path("docs/kmer-sphere-v21f5b-fragment-error-class-preregistration.md")
DEVELOPMENT = Path("results/kmer_sphere_v21f5b_fragment_error_class_development.json")
CONTRACT = Path("results/kmer_sphere_v21f5b_fragment_error_class_contract.json")
CONFIRMATION = Path("results/kmer_sphere_v21f5b_fragment_error_class_confirmation.json")
CONTRACT_SHA256 = "9520da1af7c9ed9d63557d5d8cf6dc856dd630902404a38b3a82ec263be647ef"
SEED = 2026090101
ACCESSIONS = (
    "GCF_026015465.1",
    "GCF_026015485.1",
    "GCF_026015515.1",
    "GCF_026015545.1",
)
TECHNICAL_SEEDS = (2026090101, 2026090102)
CONTROL_SEED = 2026090191
KNOWN_FALSE_UNIQUE_CELL = (
    "GCF_026015395.1:GCF_026015395.1_v21f5a_2:companion:two_strain:"
    "8:interrupted:2.0:220:constant:2026083003:v21f5a"
)
CONDITIONS = (
    ("singleton_sensitive", 8, "interrupted", 1.0, 220, "constant"),
    ("wide_linkage", 8, "interrupted", 2.0, 420, "cycle"),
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


def _jackknife_config() -> FragmentJackknifeConfig:
    return FragmentJackknifeConfig(
        maximum_alternative_identity_sets=256,
        maximum_cover_states=100_000,
    )


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["geometry_stratum"],
        row["sample_type"], row.get("condition", "control"),
        row.get("copies", "none"), row.get("topology", "none"),
        row.get("alternate_depth", 0), row["insert_mean"],
        row["quality_profile"], row["technical_seed"], "v21f5b",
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
    hypothesis = build_fragment_error_hypothesis_class(joint, _jackknife_config())
    identity = resolve_fragment_error_hypothesis_class(
        joint,
        hypothesis,
        RepeatEquivalenceConfig(minimum_depth_mad_margin=0.5),
    )
    call = integrate_presence_and_identity(presence, identity)
    truth = alternate[PATH_START:PATH_END] if alternate else None
    truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest() if truth else None
    evidence = v._truth_evidence(pairs, local, truth, row["insert_mean"]) if truth else None
    reason = joint.get("reason", "")
    state_cover_failures = sum(
        not state["cover_complete"] for state in hypothesis["states"]
    )
    state_resource_bound_exceeded = sum(
        state["cover_reason"] == "cover_state_bound_exceeded"
        for state in hypothesis["states"]
    )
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
        "truth_sequence_sha256": truth_hash,
        "presence_status": presence["status"],
        "joint_status": joint.get("status"),
        "joint_reason": reason,
        "hypothesis_status": hypothesis["status"],
        "hypothesis_identity_set_count": hypothesis["identity_set_count"],
        "hypothesis_member_count": hypothesis["member_count"],
        "hypothesis_identity_sets": hypothesis["optimal_identity_sets"],
        "tested_singleton_fragment_count": hypothesis["tested_singleton_fragment_count"],
        "state_cover_failures": state_cover_failures,
        "state_resource_bound_exceeded": state_resource_bound_exceeded,
        "structural_identity_status": identity["status"],
        "state_resolution": identity.get("state_resolution", []),
        "call_status": call["call_status"],
        "h1_emitted": call["h1_emitted"],
        "unique_identity_emitted": call["unique_identity_emitted"],
        "unique_identity_set_emitted": call["unique_identity_set_emitted"],
        "truth_reported": (
            truth_hash in call["reported_member_sequence_sha256"] if truth_hash else None
        ),
        "unique_identity_is_truth": (
            call["reported_sequence_sha256"] == truth_hash
            if call["unique_identity_emitted"] and truth_hash else None
        ),
        "reported_member_count": len(call["reported_member_sequence_sha256"]),
        "reported_member_sequence_sha256": call["reported_member_sequence_sha256"],
        "reported_identity_sets_capped": call["reported_identity_sets_capped"],
        "minimum_component_count": joint.get("minimum_component_count"),
        "linkage_class_count": joint.get("linkage_class_count", 0),
        "evidence_class_count": joint.get("evidence_class_count", 0),
        "denoised_complete_path_count": joint.get("denoised_complete_path_count", 0),
        "denoised_peak_states": joint.get("denoised_peak_states", 0),
        "resource_bound_exceeded": bool(
            reason in {
                "evidence_class_bound_exceeded", "partial_state_bound_exceeded",
                "complete_path_bound_exceeded", "cover_state_bound_exceeded",
            } or state_resource_bound_exceeded
        ),
        "identity_leaked_without_presence": bool(
            call["reported_member_sequence_sha256"] and not call["presence_passed"]
        ),
        "reference_candidate_count": (
            presence["reference_candidate_count"]
            + joint.get("reference_candidate_count", 0)
            + hypothesis.get("reference_candidate_count", 0)
        ),
    }


def _run_cell(row: dict, local: str, motif_bases: int, materializer=None) -> dict:
    pairs, alternate = (materializer or _materialize)(row, local, motif_bases)
    return _run_pairs(row, local, pairs, alternate)


def run_development() -> dict:
    contract = json.loads(a.CONTRACT.read_text())
    prior_rows = {
        row["cell_id"]: row for row in json.loads(a.CONFIRMATION.read_text())["rows"]
    }
    loci = q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        pairs, alternate = a._materialize(source, local, motif_bases)
        result = _run_pairs(source, local, pairs, alternate)
        prior = prior_rows[source["cell_id"]]
        result["pair_multiset_replayed"] = (
            result["pair_multiset_sha256"] == prior["pair_multiset_sha256"]
        )
        result["prior_call_status"] = prior["call_status"]
        result["prior_truth_reported"] = prior["truth_reported"]
        result["prior_unique_identity_is_truth"] = prior["unique_identity_is_truth"]
        rows.append(result)

    known = next(row for row in rows if row["cell_id"] == KNOWN_FALSE_UNIQUE_CELL)
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    observable = [row for row in positives if row["identity_observable"]]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    prior_correct_unique = [
        row for row in observable if row["prior_unique_identity_is_truth"] is True
    ]
    prior_truth_calls = [row for row in observable if row["prior_truth_reported"] is True]
    summary = {
        "cells": len(rows),
        "identity_observable": len(observable),
        "known_false_unique_call": known["call_status"],
        "known_false_unique_truth_reported": known["truth_reported"],
        "known_false_unique_member_count": known["reported_member_count"],
        "observable_incorrect_unique": sum(
            row["unique_identity_emitted"] and row["unique_identity_is_truth"] is not True
            for row in observable
        ),
        "prior_correct_unique": len(prior_correct_unique),
        "prior_correct_unique_stable": sum(
            row["unique_identity_is_truth"] is True for row in prior_correct_unique
        ),
        "prior_correct_unique_truth_retained": sum(
            row["truth_reported"] is True for row in prior_correct_unique
        ),
        "prior_truth_calls": len(prior_truth_calls),
        "prior_truth_calls_retained": sum(
            row["truth_reported"] is True for row in prior_truth_calls
        ),
        "expanded_hypothesis_classes": sum(
            row["hypothesis_identity_set_count"] > 1 for row in rows
        ),
        "singleton_fragments_tested": sum(
            row["tested_singleton_fragment_count"] for row in rows
        ),
        "control_h1": sum(row["h1_emitted"] for row in controls),
        "control_unique": sum(row["unique_identity_emitted"] for row in controls),
        "resource_bound_exceeded": sum(row["resource_bound_exceeded"] for row in rows),
        "identity_leaks_without_presence": sum(
            row["identity_leaked_without_presence"] for row in rows
        ),
    }
    checks = {
        "exact_pair_replay": all(row["pair_multiset_replayed"] for row in rows),
        "known_false_unique_demoted": (
            not known["unique_identity_emitted"]
            and known["truth_reported"] is True
            and known["reported_member_count"] >= 2
        ),
        "no_incorrect_unique": summary["observable_incorrect_unique"] == 0,
        "prior_correct_truth_retained": (
            summary["prior_correct_unique_truth_retained"] == summary["prior_correct_unique"]
        ),
        "prior_truth_calls_retained": (
            summary["prior_truth_calls_retained"] == summary["prior_truth_calls"]
        ),
        "hypothesis_expansion_exercised": summary["expanded_hypothesis_classes"] > 0,
        "singleton_fragments_exercised": summary["singleton_fragments_tested"] > 0,
        "no_control_h1": summary["control_h1"] == 0,
        "no_control_unique": summary["control_unique"] == 0,
        "no_resource_bound": summary["resource_bound_exceeded"] == 0,
        "no_identity_leak": summary["identity_leaks_without_presence"] == 0,
        "zero_reference_candidates": not any(row["reference_candidate_count"] for row in rows),
    }
    payload = {
        "experiment": "v21f5b_revealed_error_class_replay",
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
                "locus_id": f"{accession}_v21f5b_{len(output) + 1}",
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


def _positive(accession: str, locus: dict, condition: tuple, seed: int) -> dict:
    name, copies, topology, depth, insert, quality = condition
    row = {
        "accession": accession,
        "locus_id": locus["locus_id"],
        "geometry_stratum": locus["geometry_stratum"],
        "sample_type": "two_strain",
        "condition": name,
        "copies": copies,
        "topology": topology,
        "alternate_depth": depth,
        "insert_mean": insert,
        "quality_profile": quality,
        "technical_seed": seed,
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
        raise RuntimeError("V21f5b development replay failed")
    prior_accessions = set()
    for path in Path("results").glob("*contract.json"):
        payload = json.loads(path.read_text())
        prior_accessions.update(
            row["accession"] for row in payload.get("panel", []) if "accession" in row
        )
    if set(ACCESSIONS) & prior_accessions:
        raise RuntimeError("V21f5b accessions overlap prior contracts")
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
            for condition in CONDITIONS:
                cells.extend(
                    _positive(accession, locus, condition, seed)
                    for seed in TECHNICAL_SEEDS
                )
            cells.extend(
                _control(accession, locus, kind)
                for kind in ("no_target", "systematic_error", "chimera")
            )
    cells.sort(key=lambda row: hashlib.sha256(
        f"{SEED}:{row['cell_id']}".encode()
    ).digest())
    heldout = [
        row["accession"] for row in json.loads(V21B_CONTRACT.read_text())["panel"]
        if row["split"] == "reserved_heldout"
    ]
    payload = {
        "schema_version": 1,
        "experiment": "v21f5b_fresh_fragment_error_class_confirmation",
        "status": "frozen_before_fresh_read_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "genome by locus by condition; two technical seeds nested",
        "panel": panel,
        "cells": cells,
        "counts": {
            "genomes": len(panel),
            "genome_loci": sum(len(block["loci"]) for block in panel),
            **dict(sorted(Counter(row["sample_type"] for row in cells).items())),
        },
        "positive_conditions": [
            {
                "condition": name, "copies": copies, "topology": topology,
                "alternate_depth": depth, "insert_mean": insert,
                "quality_profile": quality,
            }
            for name, copies, topology, depth, insert, quality in CONDITIONS
        ],
        "fixed_resource_envelope": {
            "joint_cover": _cover_config(220).__dict__,
            "fragment_error_class": _jackknife_config().__dict__,
            "peak_rss_gib": 2.0,
        },
        "fixed_resolution": {
            "minimum_depth_mad_margin": 0.5,
            "minimum_event_depths": 3,
            "same_winner_required_in_every_admissible_state": True,
        },
        "gates": {
            "minimum_singleton_sensitive_identity_observable": 4,
            "minimum_wide_linkage_identity_observable": 4,
            "minimum_evaluable_units": 4,
            "minimum_cells_testing_singleton_fragments": 8,
            "minimum_expanded_hypothesis_classes": 1,
            "minimum_unit_macro_presence_h1_coverage": 0.65,
            "minimum_unit_macro_truth_reported_recovery": 0.70,
            "minimum_h1_conditional_truth_reported": 0.80,
            "minimum_unit_macro_correct_unique_recovery": 0.20,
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
        "sealed_reserved_heldout_accessions": heldout,
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/fragment_jackknife.py": sha256(Path("helixatlas_path/fragment_jackknife.py")),
            "helixatlas_path/joint_path_cover.py": sha256(Path("helixatlas_path/joint_path_cover.py")),
            "helixatlas_path/caller_integration.py": sha256(Path("helixatlas_path/caller_integration.py")),
            str(DEVELOPMENT): sha256(DEVELOPMENT),
        },
        "stopping_rule": "freeze any failed gate without post-outcome repair; V21g remains sealed",
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _unit_macro(rows: list[dict]) -> dict:
    grouped = defaultdict(list)
    for row in rows:
        if row["sample_type"] == "two_strain" and row["identity_observable"]:
            grouped[(row["accession"], row["locus_id"], row["condition"])].append(row)
    units = []
    for key, values in sorted(grouped.items()):
        units.append({
            "accession": key[0], "locus_id": key[1], "condition": key[2],
            "presence_h1_coverage": sum(row["h1_emitted"] for row in values) / len(values),
            "truth_reported_recovery": sum(row["truth_reported"] is True for row in values) / len(values),
            "correct_unique_recovery": sum(row["unique_identity_is_truth"] is True for row in values) / len(values),
        })
    return {
        "evaluable_units": len(units),
        "unit_macro_presence_h1_coverage": (
            sum(row["presence_h1_coverage"] for row in units) / len(units) if units else 0.0
        ),
        "unit_macro_truth_reported_recovery": (
            sum(row["truth_reported_recovery"] for row in units) / len(units) if units else 0.0
        ),
        "unit_macro_correct_unique_recovery": (
            sum(row["correct_unique_recovery"] for row in units) / len(units) if units else 0.0
        ),
        "units": units,
    }


def _summarize(rows: list[dict]) -> tuple[dict, list[dict]]:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    observable = [row for row in positives if row["identity_observable"]]
    h1_observable = [row for row in observable if row["h1_emitted"]]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    macro = _unit_macro(rows)
    summary = {
        "cells": len(rows),
        "identity_observable": len(observable),
        "singleton_sensitive_identity_observable": sum(
            row["identity_observable"] and row["condition"] == "singleton_sensitive"
            for row in positives
        ),
        "wide_linkage_identity_observable": sum(
            row["identity_observable"] and row["condition"] == "wide_linkage"
            for row in positives
        ),
        **{key: value for key, value in macro.items() if key != "units"},
        "h1_conditional_truth_reported": (
            sum(row["truth_reported"] is True for row in h1_observable) / len(h1_observable)
            if h1_observable else 0.0
        ),
        "observable_incorrect_unique": sum(
            row["unique_identity_emitted"] and row["unique_identity_is_truth"] is not True
            for row in observable
        ),
        "presence_unobservable_h1": sum(
            row["h1_emitted"] and not row["presence_observable"] for row in positives
        ),
        "cells_testing_singleton_fragments": sum(
            row["tested_singleton_fragment_count"] > 0 for row in rows
        ),
        "expanded_hypothesis_classes": sum(
            row["hypothesis_identity_set_count"] > 1 for row in rows
        ),
        "control_h1": sum(row["h1_emitted"] for row in controls),
        "control_unique": sum(row["unique_identity_emitted"] for row in controls),
        "identity_leaks_without_presence": sum(
            row["identity_leaked_without_presence"] for row in rows
        ),
        "resource_bound_exceeded": sum(row["resource_bound_exceeded"] for row in rows),
        "reference_candidate_count": sum(row["reference_candidate_count"] for row in rows),
        "call_status_counts": dict(sorted(Counter(row["call_status"] for row in rows).items())),
    }
    return summary, macro["units"]


def run_confirmation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f5b contract changed")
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
        "singleton_sensitive_observable": summary["singleton_sensitive_identity_observable"] >= gates["minimum_singleton_sensitive_identity_observable"],
        "wide_linkage_observable": summary["wide_linkage_identity_observable"] >= gates["minimum_wide_linkage_identity_observable"],
        "evaluable_units": summary["evaluable_units"] >= gates["minimum_evaluable_units"],
        "singleton_fragments_exercised": summary["cells_testing_singleton_fragments"] >= gates["minimum_cells_testing_singleton_fragments"],
        "hypothesis_expansion_exercised": summary["expanded_hypothesis_classes"] >= gates["minimum_expanded_hypothesis_classes"],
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
