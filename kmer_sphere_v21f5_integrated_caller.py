"""Develop, freeze, and confirm the V21f5 integrated short-read caller."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from collections import Counter, defaultdict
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
import kmer_sphere_v21f4y_joint_path_cover as y
import kmer_sphere_v21f4z_repeat_equivalence as z


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/78"
PREREG = Path("docs/kmer-sphere-v21f5-integrated-caller-preregistration.md")
DEVELOPMENT = Path("results/kmer_sphere_v21f5_integrated_caller_development.json")
CONTRACT = Path("results/kmer_sphere_v21f5_integrated_caller_contract.json")
CONFIRMATION = Path("results/kmer_sphere_v21f5_integrated_caller_confirmation.json")
CONTRACT_SHA256 = "231e7bb8deee87d1c704b327a5f6d40003ff92102b4b5a3d4ea0f0c9e91bb556"
SEED = 2026082901
ACCESSIONS = (
    "GCF_026015285.1",
    "GCF_026015295.1",
    "GCF_026015325.1",
    "GCF_026015345.1",
)
TECHNICAL_SEEDS = (2026082901, 2026082902)
CONTROL_SEED = 2026082991
CONDITIONS = (
    ("stress_high_signal", 8, "interrupted", 2.0, 220, "constant"),
    ("low_abundance_wide_insert", 5, "interrupted", 0.5, 420, "cycle"),
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["geometry_stratum"],
        row["sample_type"], row.get("condition", "control"),
        row.get("copies", "none"), row.get("topology", "none"),
        row.get("alternate_depth", 0), row["insert_mean"],
        row["quality_profile"], row["technical_seed"], "v21f5",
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


def _run_pairs(row: dict, local: str, motif_bases: int, pairs, alternate) -> dict:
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
        JointPathCoverConfig(expected_insert_mean=row["insert_mean"]),
    )
    identity = classify_repeat_equivalence(
        joint, RepeatEquivalenceConfig(minimum_depth_mad_margin=0.5)
    )
    call = integrate_presence_and_identity(presence, identity)
    truth = alternate[PATH_START:PATH_END] if alternate else None
    evidence = v._truth_evidence(pairs, local, truth, row["insert_mean"]) if truth else None
    truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest() if truth else None
    truth_reported = (
        truth_hash in call["reported_member_sequence_sha256"] if truth_hash else None
    )
    bound_exceeded = bool(
        "bound_exceeded" in joint.get("reason", "")
        or joint.get("status") == "search_incomplete_ambiguous"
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
        "presence_status": presence["status"],
        "structural_identity_status": identity["status"],
        "call_status": call["call_status"],
        "h1_emitted": call["h1_emitted"],
        "unique_identity_emitted": call["unique_identity_emitted"],
        "truth_reported": truth_reported,
        "unique_identity_is_truth": (
            call["reported_sequence_sha256"] == truth_hash
            if call["unique_identity_emitted"] and truth_hash else None
        ),
        "reported_member_count": len(call["reported_member_sequence_sha256"]),
        "reported_member_sequence_sha256": call["reported_member_sequence_sha256"],
        "class_id": call["class_id"],
        "joint_status": joint["status"],
        "minimum_component_count": joint.get("minimum_component_count"),
        "structural_unique": identity.get("selected_sequence_sha256") is not None,
        "structural_identity_suppressed": bool(
            identity.get("selected_sequence_sha256") is not None and not call["h1_emitted"]
        ),
        "identity_leaked_without_presence": bool(
            call["reported_member_sequence_sha256"] and not call["presence_passed"]
        ),
        "bound_exceeded": bound_exceeded,
        "reference_candidate_count": (
            presence["reference_candidate_count"]
            + joint.get("reference_candidate_count", 0)
        ),
    }


def _run_cell(row: dict, local: str, motif_bases: int, materializer=None) -> dict:
    materializer = materializer or _materialize
    pairs, alternate = materializer(row, local, motif_bases)
    return _run_pairs(row, local, motif_bases, pairs, alternate)


def _basic_summary(rows: list[dict]) -> dict:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    observable = [row for row in positives if row["identity_observable"]]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    return {
        "cells": len(rows),
        "identity_observable": len(observable),
        "observable_h1": sum(row["h1_emitted"] for row in observable),
        "observable_truth_reported": sum(row["truth_reported"] is True for row in observable),
        "observable_correct_unique": sum(
            row["unique_identity_is_truth"] is True for row in observable
        ),
        "observable_incorrect_unique": sum(
            row["unique_identity_emitted"]
            and row["unique_identity_is_truth"] is not True for row in observable
        ),
        "control_h1": sum(row["h1_emitted"] for row in controls),
        "control_unique": sum(row["unique_identity_emitted"] for row in controls),
        "structural_unique_suppressed": sum(
            row["structural_identity_suppressed"] for row in rows
        ),
        "identity_leaks_without_presence": sum(
            row["identity_leaked_without_presence"] for row in rows
        ),
        "call_status_counts": dict(sorted(Counter(row["call_status"] for row in rows).items())),
    }


def run_development() -> dict:
    contract = json.loads(z.CONTRACT.read_text())
    loci = q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        pairs, alternate = y._materialize(source, local, motif_bases)
        rows.append(_run_pairs(source, local, motif_bases, pairs, alternate))
    summary = _basic_summary(rows)
    checks = {
        "observable_h1_exists": summary["observable_h1"] > 0,
        "no_incorrect_observable_unique": summary["observable_incorrect_unique"] == 0,
        "no_control_h1": summary["control_h1"] == 0,
        "no_control_unique": summary["control_unique"] == 0,
        "no_identity_leak": summary["identity_leaks_without_presence"] == 0,
        "no_bound_exceeded": not any(row["bound_exceeded"] for row in rows),
        "zero_reference_candidates": not any(row["reference_candidate_count"] for row in rows),
    }
    payload = {
        "experiment": "v21f5_revealed_integration_audit",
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
                "locus_id": f"{accession}_v21f5_{len(output) + 1}",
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


def _positive(accession: str, locus: dict, condition: tuple, technical_seed: int) -> dict:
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
        raise RuntimeError("development integration audit failed")
    v21b = json.loads(V21B_CONTRACT.read_text())
    prohibited = {row["accession"] for row in v21b["panel"]} | set(y.ACCESSIONS)
    if set(ACCESSIONS) & prohibited:
        raise RuntimeError("fresh V21f5 accessions overlap prior V21 panels")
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
                for technical_seed in TECHNICAL_SEEDS:
                    cells.append(_positive(accession, locus, condition, technical_seed))
            cells.extend(_control(accession, locus, kind) for kind in (
                "no_target", "systematic_error", "chimera"
            ))
    cells.sort(key=lambda row: hashlib.sha256(
        f"{SEED}:{row['cell_id']}".encode()
    ).digest())
    payload = {
        "schema_version": 1,
        "experiment": "v21f5_fresh_genome_blocked_integrated_caller",
        "status": "frozen_before_fresh_read_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "genome by locus; conditions and technical seeds nested",
        "panel": panel,
        "cells": cells,
        "counts": {
            "genomes": len(panel),
            "genome_loci": sum(len(block["loci"]) for block in panel),
            **dict(sorted(Counter(row["sample_type"] for row in cells).items())),
        },
        "conditions": [
            {
                "name": name, "copies": copies, "topology": topology,
                "alternate_depth": depth, "insert_mean": insert,
                "quality_profile": quality,
            }
            for name, copies, topology, depth, insert, quality in CONDITIONS
        ],
        "fixed_stack": {
            "presence": "V21f4s artifact-aware adaptive fragment frontier at histories=3",
            "identity": "V21f4y rank-free exact joint minimum path cover",
            "uncertainty": "V21f4z repeat/path-set equivalence",
            "depth_mad_margin": 0.5,
            "reference_candidate_count": 0,
        },
        "gates": {
            "minimum_high_identity_observable": 4,
            "minimum_companion_identity_observable": 4,
            "minimum_evaluable_units": 4,
            "minimum_unit_macro_presence_h1_coverage": 0.70,
            "minimum_unit_macro_truth_reported_recovery": 0.70,
            "minimum_h1_conditional_truth_reported": 0.80,
            "minimum_unit_macro_correct_unique_recovery": 0.25,
            "maximum_incorrect_observable_unique": 0,
            "maximum_presence_unobservable_h1": 0,
            "maximum_control_h1": 0,
            "maximum_control_unique": 0,
            "maximum_identity_leaks_without_presence": 0,
            "maximum_bound_exceeded": 0,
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
            row["accession"] for row in v21b["panel"]
            if row["split"] == "reserved_heldout"
        ],
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/caller_integration.py": sha256(Path("helixatlas_path/caller_integration.py")),
            "helixatlas_path/joint_path_cover.py": sha256(Path("helixatlas_path/joint_path_cover.py")),
            "helixatlas_path/repeat_equivalence.py": sha256(Path("helixatlas_path/repeat_equivalence.py")),
            str(DEVELOPMENT): sha256(DEVELOPMENT),
        },
        "stopping_rule": "freeze any failed gate without post-outcome repair; V21g remains sealed",
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _unit_macro(rows: list[dict]) -> dict:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    grouped = defaultdict(list)
    for row in positives:
        grouped[(row["accession"], row["locus_id"])].append(row)
    units = []
    for (accession, locus_id), values in sorted(grouped.items()):
        presence = [row for row in values if row["presence_observable"]]
        identity = [row for row in values if row["identity_observable"]]
        h1_identity = [row for row in identity if row["h1_emitted"]]
        units.append({
            "accession": accession,
            "locus_id": locus_id,
            "presence_observable": len(presence),
            "identity_observable": len(identity),
            "presence_h1_coverage": (
                sum(row["h1_emitted"] for row in presence) / len(presence)
                if presence else None
            ),
            "truth_reported_recovery": (
                sum(row["truth_reported"] is True for row in identity) / len(identity)
                if identity else None
            ),
            "correct_unique_recovery": (
                sum(row["unique_identity_is_truth"] is True for row in identity) / len(identity)
                if identity else None
            ),
            "h1_conditional_truth_reported": (
                sum(row["truth_reported"] is True for row in h1_identity) / len(h1_identity)
                if h1_identity else None
            ),
        })
    def mean(key: str) -> float:
        values = [row[key] for row in units if row[key] is not None]
        return float(np.mean(values)) if values else 0.0
    return {
        "units": units,
        "evaluable_units": sum(row["identity_observable"] > 0 for row in units),
        "unit_macro_presence_h1_coverage": mean("presence_h1_coverage"),
        "unit_macro_truth_reported_recovery": mean("truth_reported_recovery"),
        "unit_macro_correct_unique_recovery": mean("correct_unique_recovery"),
        "unit_macro_h1_conditional_truth_reported": mean("h1_conditional_truth_reported"),
    }


def run_confirmation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f5 contract changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source changed: {path}")
    loci = q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        rows.append(_run_cell(source, local, motif_bases))
    basic = _basic_summary(rows)
    macro = _unit_macro(rows)
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    identity = [row for row in positives if row["identity_observable"]]
    h1_identity = [row for row in identity if row["h1_emitted"]]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    summary = {
        **basic,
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
        "bound_exceeded": sum(row["bound_exceeded"] for row in rows),
        "reference_candidate_count": sum(row["reference_candidate_count"] for row in rows),
        "median_h1_reported_member_count": (
            float(np.median([row["reported_member_count"] for row in h1_identity]))
            if h1_identity else None
        ),
        "control_status_counts": dict(sorted(Counter(
            row["call_status"] for row in controls
        ).items())),
    }
    gates = contract["gates"]
    checks = {
        "high_identity_observable": summary["high_identity_observable"] >= gates["minimum_high_identity_observable"],
        "companion_identity_observable": summary["companion_identity_observable"] >= gates["minimum_companion_identity_observable"],
        "evaluable_units": summary["evaluable_units"] >= gates["minimum_evaluable_units"],
        "presence_h1_coverage": summary["unit_macro_presence_h1_coverage"] >= gates["minimum_unit_macro_presence_h1_coverage"],
        "truth_reported_recovery": summary["unit_macro_truth_reported_recovery"] >= gates["minimum_unit_macro_truth_reported_recovery"],
        "h1_conditional_truth_reported": summary["h1_conditional_truth_reported"] >= gates["minimum_h1_conditional_truth_reported"],
        "correct_unique_recovery": summary["unit_macro_correct_unique_recovery"] >= gates["minimum_unit_macro_correct_unique_recovery"],
        "incorrect_observable_unique": summary["observable_incorrect_unique"] <= gates["maximum_incorrect_observable_unique"],
        "presence_unobservable_h1": summary["presence_unobservable_h1"] <= gates["maximum_presence_unobservable_h1"],
        "control_h1": summary["control_h1"] <= gates["maximum_control_h1"],
        "control_unique": summary["control_unique"] <= gates["maximum_control_unique"],
        "identity_leaks_without_presence": summary["identity_leaks_without_presence"] <= gates["maximum_identity_leaks_without_presence"],
        "bound_exceeded": summary["bound_exceeded"] <= gates["maximum_bound_exceeded"],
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
        "unit_rows": macro["units"],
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
