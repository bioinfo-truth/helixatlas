"""Freeze and confirm V21f4z repeat equivalence classes."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from collections import Counter
from pathlib import Path

from helixatlas_path import (
    JointPathCoverConfig, RepeatEquivalenceConfig,
    classify_repeat_equivalence, infer_minimum_joint_path_cover,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4n_repeat_generalization import PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f4t_fresh_locus_validation as t
import kmer_sphere_v21f4v_adaptive_history_certificate as v
import kmer_sphere_v21f4w_geometry_blocked_loci as w
import kmer_sphere_v21f4x_evidence_closure as x
import kmer_sphere_v21f4y_joint_path_cover as y


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/76"
PREREG = Path("docs/kmer-sphere-v21f4z-repeat-equivalence-preregistration.md")
DEVELOPMENT = Path("results/kmer_sphere_v21f4z_repeat_equivalence_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4z_repeat_equivalence_contract.json")
CONFIRMATION = Path("results/kmer_sphere_v21f4z_repeat_equivalence_confirmation.json")
CONTRACT_SHA256 = "ee3a2268661ddfbcd5978dde71c909135971e7defeeea63e067962bc2a34af64"
SEED = 2026082801
TECHNICAL_SEEDS = (2026082801, 2026082802)
CONTROL_SEED = 2026082891


def _rss() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _cell_id(row: dict) -> str:
    return ":".join(map(str, (
        row["accession"], row["locus_id"], row["geometry_stratum"],
        row["sample_type"], row.get("copies", "none"),
        row.get("topology", "none"), row.get("alternate_depth", 0),
        row["insert_mean"], row["quality_profile"], row["technical_seed"], "v21f4z",
    )))


def _positive(accession: str, locus: dict, seed: int) -> dict:
    row = {"accession": accession, "locus_id": locus["locus_id"],
           "geometry_stratum": locus["geometry_stratum"], "sample_type": "two_strain",
           "copies": 8, "topology": "interrupted", "alternate_depth": 2.0,
           "insert_mean": 220, "quality_profile": "constant", "technical_seed": seed}
    row["cell_id"] = _cell_id(row)
    return row


def _control(accession: str, locus: dict, kind: str) -> dict:
    insert, quality = (420, "cycle") if kind == "chimera" else (220, "constant")
    row = {"accession": accession, "locus_id": locus["locus_id"],
           "geometry_stratum": locus["geometry_stratum"], "sample_type": kind,
           "insert_mean": insert, "quality_profile": quality, "technical_seed": CONTROL_SEED}
    row["cell_id"] = _cell_id(row)
    return row


def _run(row: dict, local: str, motif: int) -> dict:
    pairs, alternate = y._materialize(row, local, motif)
    joint = infer_minimum_joint_path_cover(
        pairs, local[PATH_START:PATH_START + 20], local[PATH_END - 20:PATH_END],
        q._residual_config(), JointPathCoverConfig(expected_insert_mean=row["insert_mean"]),
    )
    equivalence = classify_repeat_equivalence(
        joint, RepeatEquivalenceConfig(minimum_depth_mad_margin=0.5)
    )
    truth = alternate[PATH_START:PATH_END] if alternate else None
    evidence = v._truth_evidence(pairs, local, truth, row["insert_mean"]) if truth else None
    truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest() if truth else None
    members = equivalence.get("member_sequence_sha256", [])
    selected = equivalence.get("selected_sequence_sha256")
    return {**row, "identity_observable": (
                evidence["path_observable"] and evidence["presence_observable"] if evidence else None),
            "path_observable": evidence["path_observable"] if evidence else None,
            "presence_observable": evidence["presence_observable"] if evidence else None,
            "status": equivalence["status"], "reason": equivalence["reason"],
            "member_count": equivalence.get("member_count", 0),
            "truth_in_equivalence": truth_hash in members if truth_hash else None,
            "selected_is_truth": selected == truth_hash if selected and truth_hash else None,
            "unique_selected": selected is not None,
            "depth_band_split": equivalence.get("depth_band_split", False),
            "depth_mad_margin": equivalence.get("depth_mad_margin"),
            "invariant_base_fraction": equivalence.get("invariant_base_fraction"),
            "variable_intervals": equivalence.get("variable_intervals", []),
            "joint_status": joint["status"],
            "bound_exceeded": "bound_exceeded" in joint.get("reason", ""),
            "reference_candidate_count": joint["reference_candidate_count"]}


def run_development() -> dict:
    contract = json.loads(y.CONTRACT.read_text()); loci = q._load_loci(contract)
    old = json.loads(y.CONFIRMATION.read_text())["rows"]
    rows = []
    for source in contract["cells"]:
        if not any(row["cell_id"] == source["cell_id"] and row["identity_observable"] for row in old):
            continue
        local, motif = loci[source["locus_id"]]
        rows.append(_run(source, local, motif))
    unresolved = [row for row in rows if row["member_count"] > 1]
    payload = {"experiment": "v21f4z_revealed_development", "issue": ISSUE, "rows": rows,
               "summary": {"cells": len(rows), "multi_member_classes": len(unresolved),
                   "truth_in_class": sum(row["truth_in_equivalence"] is True for row in rows),
                   "depth_splits_of_multi_member_classes": sum(row["depth_band_split"] for row in unresolved),
                   "incorrect_depth_splits": sum(row["depth_band_split"] and row["selected_is_truth"] is not True for row in unresolved)},
               "passed": not any(row["depth_band_split"] and row["selected_is_truth"] is not True for row in unresolved)}
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def prepare_contract() -> dict:
    if not json.loads(DEVELOPMENT.read_text())["passed"]:
        raise RuntimeError("development failed")
    priors = [json.loads(p.read_text()) for p in (t.CONTRACT, w.CONTRACT, x.CONTRACT, y.CONTRACT)]
    panel = []; cells = []
    for accession in t.ACCESSIONS:
        starts = [locus["contig_start"] for c in priors for block in c["panel"]
                  if block["accession"] == accession for locus in block["loci"]]
        fasta = q._fasta_path(accession); sequence = q._load_longest(fasta)
        loci = y._choose_loci(sequence, accession, starts)
        for index, locus in enumerate(loci, 1):
            locus["locus_id"] = f"{accession}_v21f4z_{index}"
        block = {"accession": accession, "fasta_path": str(fasta),
                 "fasta_sha256": sha256(fasta), "longest_contig_sha256": q.text_sha256(sequence),
                 "loci": loci}
        panel.append(block)
        for locus in loci:
            cells.extend(_positive(accession, locus, seed) for seed in TECHNICAL_SEEDS)
            cells.extend(_control(accession, locus, kind) for kind in ("no_target", "systematic_error", "chimera"))
    cells.sort(key=lambda row: hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest())
    payload = {"schema_version": 1, "experiment": "v21f4z_fresh_confirmation",
               "status": "frozen_before_read_outcomes", "issue": ISSUE, "seed": SEED,
               "panel": panel, "cells": cells,
               "gates": {"minimum_high_observable": 4, "minimum_companion_observable": 4,
                   "minimum_truth_class_fraction": 0.8, "maximum_incorrect_unique": 0,
                   "maximum_control_unique": 0, "maximum_bound_exceeded": 0,
                   "maximum_rss_gib": 2.0, "zero_reference_candidates": True},
               "source_artifacts": {str(PREREG): sha256(PREREG),
                   "helixatlas_path/joint_path_cover.py": sha256(Path("helixatlas_path/joint_path_cover.py")),
                   "helixatlas_path/repeat_equivalence.py": sha256(Path("helixatlas_path/repeat_equivalence.py")),
                   str(DEVELOPMENT): sha256(DEVELOPMENT)},
               "stopping_rule": "freeze failures without threshold, seed, or locus repair"}
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run_confirmation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("contract changed")
    contract = json.loads(CONTRACT.read_text())
    for artifact, expected in contract["source_artifacts"].items():
        if sha256(Path(artifact)) != expected: raise RuntimeError(f"source changed: {artifact}")
    loci = q._load_loci(contract); rows = []
    for source in contract["cells"]:
        local, motif = loci[source["locus_id"]]; rows.append(_run(source, local, motif))
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    observable = [row for row in positives if row["identity_observable"]]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    high = [row for row in observable if row["geometry_stratum"] == "predicted_high"]
    companion = [row for row in observable if row["geometry_stratum"] == "companion"]
    summary = {"cells": len(rows), "identity_observable": len(observable),
        "high_observable": len(high), "companion_observable": len(companion),
        "truth_class_fraction": sum(row["truth_in_equivalence"] is True or row["selected_is_truth"] is True for row in observable) / len(observable) if observable else 0,
        "incorrect_unique": sum(row["unique_selected"] and row["selected_is_truth"] is not True for row in observable),
        "control_unique": sum(row["unique_selected"] for row in controls),
        "depth_splits": sum(row["depth_band_split"] for row in observable),
        "equivalence_classes": sum(row["status"] == "repeat_equivalence_class" for row in observable),
        "path_set_equivalence": sum(row["status"] == "path_set_equivalence" for row in observable),
        "bound_exceeded": sum(row["bound_exceeded"] for row in rows),
        "reference_candidate_count": sum(row["reference_candidate_count"] for row in rows),
        "status_counts": dict(sorted(Counter(row["status"] for row in rows).items()))}
    gates = contract["gates"]
    checks = {"high_observable": summary["high_observable"] >= gates["minimum_high_observable"],
        "companion_observable": summary["companion_observable"] >= gates["minimum_companion_observable"],
        "truth_class_fraction": summary["truth_class_fraction"] >= gates["minimum_truth_class_fraction"],
        "incorrect_unique": summary["incorrect_unique"] <= gates["maximum_incorrect_unique"],
        "control_unique": summary["control_unique"] <= gates["maximum_control_unique"],
        "bound_exceeded": summary["bound_exceeded"] <= gates["maximum_bound_exceeded"],
        "rss": _rss() <= gates["maximum_rss_gib"],
        "zero_reference_candidates": summary["reference_candidate_count"] == 0}
    first = contract["cells"][0]
    first_local, first_motif = loci[first["locus_id"]]
    checks["deterministic"] = _run(first, first_local, first_motif) == rows[0]
    payload = {"experiment": contract["experiment"], "issue": ISSUE, "rows": rows,
               "summary": summary, "checks": checks, "passed": all(checks.values()),
               "peak_rss_gib": _rss(),
               "interpretation_boundary": "equivalence representation only; V21g sealed"}
    CONFIRMATION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(); parser.add_argument("mode", choices=("develop", "prepare", "confirm")); mode = parser.parse_args().mode
    result = {"develop": run_development, "prepare": prepare_contract, "confirm": run_confirmation}[mode]()
    print(json.dumps({"mode": mode, "passed": result.get("passed"), "summary": result.get("summary"), "checks": result.get("checks")}, indent=2, sort_keys=True))


if __name__ == "__main__": main()
