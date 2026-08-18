"""Develop, freeze, and confirm V21f4y joint minimum path-set inference."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
import time
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path import JointPathCoverConfig, infer_minimum_joint_path_cover
from kmer_sphere_v21b_observable_benchmark import sha256, text_sha256
from kmer_sphere_v21f4n_repeat_generalization import LOCAL_LENGTH, PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as v21f4q
import kmer_sphere_v21f4t_fresh_locus_validation as v21f4t
import kmer_sphere_v21f4v_adaptive_history_certificate as v21f4v
import kmer_sphere_v21f4w_geometry_blocked_loci as v21f4w
import kmer_sphere_v21f4x_evidence_closure as v21f4x


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/74"
PREREG = Path("docs/kmer-sphere-v21f4y-joint-path-cover-preregistration.md")
DEVELOPMENT = Path("results/kmer_sphere_v21f4y_joint_path_cover_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4y_joint_path_cover_contract.json")
CONFIRMATION = Path("results/kmer_sphere_v21f4y_joint_path_cover_confirmation.json")
ATTRIBUTION = Path("results/kmer_sphere_v21f4y_joint_path_cover_attribution.json")
CONTRACT_SHA256 = "7ea14f84e499bd8e96e6982266f3ae90d52ac77589f61615458b00cbb374c765"
SEED = 2026082701
ACCESSIONS = v21f4t.ACCESSIONS
TECHNICAL_SEEDS = tuple(range(2026082701, 2026082705))
CONTROL_SEED = 2026082791
CONDITION = (8, "interrupted", 2.0, 220, "constant")


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["geometry_stratum"],
        row["sample_type"], row.get("copies", "none"),
        row.get("topology", "none"), row.get("alternate_depth", 0),
        row["insert_mean"], row["quality_profile"], row["technical_seed"],
        "v21f4y",
    )
    return ":".join(map(str, values))


def _materialize(row: dict, local: str, motif_bases: int):
    cell_seed = int.from_bytes(
        hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest()[:8], "big"
    )
    rng = np.random.default_rng(cell_seed)
    pairs = v21f4q._simulate_pairs(
        local, 10.0, row["insert_mean"], row["quality_profile"], rng, "major"
    )
    alternate = None
    if row["sample_type"] == "two_strain":
        alternate, _ = v21f4q._construct_alternate(
            local, motif_bases, row["copies"], row["topology"]
        )
        pairs += v21f4q._simulate_pairs(
            alternate, row["alternate_depth"], row["insert_mean"],
            row["quality_profile"], rng, "alternate"
        )
    pairs = v21f4q._opaque_shuffle(pairs, rng)
    if row["sample_type"] == "systematic_error":
        pairs = v21f4q._systematic_cycle_errors(pairs, rng)
    elif row["sample_type"] == "chimera":
        pairs = v21f4q._heterogeneous_chimeras(pairs, rng)
    return pairs, alternate


def _run_cell(row: dict, local: str, motif_bases: int, materializer=None) -> dict:
    started = time.perf_counter()
    materializer = materializer or _materialize
    pairs, alternate = materializer(row, local, motif_bases)
    result = infer_minimum_joint_path_cover(
        pairs,
        local[PATH_START : PATH_START + 20],
        local[PATH_END - 20 : PATH_END],
        v21f4q._residual_config(),
        JointPathCoverConfig(expected_insert_mean=row["insert_mean"]),
    )
    truth = alternate[PATH_START:PATH_END] if alternate else None
    truth_evidence = (
        v21f4v._truth_evidence(pairs, local, truth, row["insert_mean"])
        if truth else None
    )
    truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest() if truth else None
    witness = result.get("witness_sequence_sha256", [])
    unique = result.get("unique_path_set", False)
    return {
        **row,
        "pair_count": len(pairs),
        "pair_multiset_sha256": v21f4q._pairs_sha256(pairs),
        "path_observable": truth_evidence["path_observable"] if truth_evidence else None,
        "presence_observable": truth_evidence["presence_observable"] if truth_evidence else None,
        "identity_observable": (
            truth_evidence["path_observable"] and truth_evidence["presence_observable"]
            if truth_evidence else None
        ),
        "truth_edge_observable_fraction": (
            truth_evidence["truth_edge_observable_fraction"] if truth_evidence else None
        ),
        "status": result["status"],
        "reason": result["reason"],
        "minimum_component_count": result.get("minimum_component_count"),
        "optimal_cover_count_capped": result.get("optimal_cover_count_capped", 0),
        "unique_path_set": unique,
        "truth_in_witness": truth_hash in witness if truth_hash else None,
        "unique_path_set_is_truth": (
            unique and witness == [truth_hash] if truth_hash else None
        ),
        "evidence_class_count": result.get("evidence_class_count", 0),
        "linkage_class_count": result.get("linkage_class_count", 0),
        "two_mate_interval_class_count": result.get("two_mate_interval_class_count", 0),
        "structurally_incompatible_class_count": result.get(
            "structurally_incompatible_class_count", 0
        ),
        "structurally_incompatible_event_class_count": result.get(
            "structurally_incompatible_event_class_count", 0
        ),
        "denoised_complete_path_count": result.get("denoised_complete_path_count", 0),
        "denoised_peak_states": result.get("denoised_peak_states", 0),
        "expanded_states": result.get("expanded_states", 0),
        "rank_pruning_used": result.get("rank_pruning_used", False),
        "reference_candidate_count": result["reference_candidate_count"],
        "runtime_seconds": time.perf_counter() - started,
    }


def _positive_row(accession: str, locus: dict, seed: int) -> dict:
    copies, topology, depth, insert, quality = CONDITION
    row = {
        "accession": accession, "locus_id": locus["locus_id"],
        "geometry_stratum": locus["geometry_stratum"], "sample_type": "two_strain",
        "copies": copies, "topology": topology, "alternate_depth": depth,
        "insert_mean": insert, "quality_profile": quality, "technical_seed": seed,
    }
    row["cell_id"] = _cell_id(row)
    return row


def _control_row(accession: str, locus: dict, kind: str) -> dict:
    insert, quality = (420, "cycle") if kind == "chimera" else (220, "constant")
    row = {
        "accession": accession, "locus_id": locus["locus_id"],
        "geometry_stratum": locus["geometry_stratum"], "sample_type": kind,
        "insert_mean": insert, "quality_profile": quality,
        "technical_seed": CONTROL_SEED,
    }
    row["cell_id"] = _cell_id(row)
    return row


def run_development() -> dict:
    rows = []
    w_contract = json.loads(v21f4w.CONTRACT.read_text())
    w_loci = v21f4q._load_loci(w_contract)
    w_old = json.loads(v21f4w.CONFIRMATION.read_text())["rows"]
    for old in [row for row in w_old if row["history_stage_count"] > 1]:
        source = next(row for row in w_contract["cells"] if row["cell_id"] == old["cell_id"])
        local, motif = w_loci[source["locus_id"]]
        result = _run_cell(source, local, motif, v21f4w._materialize_cell)
        result["development_stratum"] = "revealed_adaptive_failure"
        rows.append(result)

    x_contract = json.loads(v21f4x.CONTRACT.read_text())
    x_loci = v21f4q._load_loci(x_contract)
    for panel in x_contract["panel"]:
        for locus in panel["loci"]:
            source = _positive_row(panel["accession"], locus, 2026082601)
            local, motif = x_loci[source["locus_id"]]
            result = _run_cell(source, local, motif)
            result["development_stratum"] = "revealed_high_depth_signal"
            rows.append(result)
    x_old = json.loads(v21f4x.CONFIRMATION.read_text())["rows"]
    for kind in ("no_target", "systematic_error", "chimera"):
        for old in [row for row in x_old if row["sample_type"] == kind][:2]:
            source = next(row for row in x_contract["cells"] if row["cell_id"] == old["cell_id"])
            local, motif = x_loci[source["locus_id"]]
            result = _run_cell(source, local, motif, v21f4x._materialize_cell)
            result["development_stratum"] = "revealed_control"
            rows.append(result)
    observable = [row for row in rows if row["identity_observable"]]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    checks = {
        "minimum_two_correct_unique": sum(
            row["unique_path_set_is_truth"] is True for row in observable
        ) >= 2,
        "no_incorrect_observable_unique": not any(
            row["unique_path_set"] and row["unique_path_set_is_truth"] is not True
            for row in observable
        ),
        "no_control_unique": not any(row["unique_path_set"] for row in controls),
        "no_rank_pruning": not any(row["rank_pruning_used"] for row in rows),
        "zero_reference_candidates": not any(row["reference_candidate_count"] for row in rows),
    }
    payload = {
        "experiment": "kmer_sphere_v21f4y_joint_path_cover_development",
        "issue": ISSUE, "rows": rows,
        "summary": {
            "cells": len(rows), "identity_observable_cells": len(observable),
            "correct_unique_identity": sum(
                row["unique_path_set_is_truth"] is True for row in observable
            ),
            "observable_truth_in_witness": sum(
                row["truth_in_witness"] is True for row in observable
            ),
            "control_unique_identity": sum(row["unique_path_set"] for row in controls),
            "status_counts": dict(sorted(Counter(row["status"] for row in rows).items())),
            "maximum_denoised_peak_states": max(row["denoised_peak_states"] for row in rows),
            "runtime_seconds_total": sum(row["runtime_seconds"] for row in rows),
        },
        "checks": checks, "passed": all(checks.values()),
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _choose_loci(sequence: str, accession: str, prior_starts: list[int]) -> list[dict]:
    rng = np.random.default_rng(int.from_bytes(
        hashlib.sha256(f"{SEED}:{accession}:loci".encode()).digest()[:8], "big"
    ))
    output = []
    occupied = list(prior_starts)
    positions = rng.permutation(np.arange(5000, len(sequence) - 5000, 1291))
    for stratum, motif_bases in (("predicted_high", 6), ("companion", 10)):
        for position in positions:
            start = int(position) - LOCAL_LENGTH // 2
            if any(abs(start - previous) < 3000 for previous in occupied):
                continue
            local = v21f4w._eligible_local(sequence, start)
            if local is None:
                continue
            geometry = v21f4w._geometry(local, motif_bases)
            if geometry["predicted_high_pressure"] != (stratum == "predicted_high"):
                continue
            occupied.append(start)
            motif = local[200 : 200 + motif_bases]
            output.append({
                "locus_id": f"{accession}_v21f4y_{len(output) + 1}",
                "contig_start": start, "geometry_stratum": stratum,
                "motif_bases": motif_bases, "local_sha256": text_sha256(local),
                "motif_sha256": text_sha256(motif),
                "entrance_sha256": text_sha256(local[PATH_START : PATH_START + 20]),
                "exit_sha256": text_sha256(local[PATH_END - 20 : PATH_END]),
                "geometry": geometry,
            })
            break
        else:
            raise RuntimeError(f"unable to select {stratum} locus for {accession}")
    return output


def prepare_contract() -> dict:
    development = json.loads(DEVELOPMENT.read_text())
    if not development["passed"]:
        raise RuntimeError("development gates failed")
    prior_contracts = [
        json.loads(v21f4t.CONTRACT.read_text()),
        json.loads(v21f4w.CONTRACT.read_text()),
        json.loads(v21f4x.CONTRACT.read_text()),
    ]
    panel = []
    cells = []
    for accession in ACCESSIONS:
        prior = [
            locus["contig_start"]
            for contract in prior_contracts
            for block in contract["panel"] if block["accession"] == accession
            for locus in block["loci"]
        ]
        fasta = v21f4q._fasta_path(accession)
        sequence = v21f4q._load_longest(fasta)
        loci = _choose_loci(sequence, accession, prior)
        block = {
            "accession": accession, "fasta_path": str(fasta),
            "fasta_sha256": sha256(fasta),
            "longest_contig_sha256": text_sha256(sequence), "loci": loci,
        }
        panel.append(block)
        for locus in loci:
            cells.extend(_positive_row(accession, locus, seed) for seed in TECHNICAL_SEEDS)
            cells.extend(_control_row(accession, locus, kind) for kind in (
                "no_target", "systematic_error", "chimera"
            ))
    cells.sort(key=lambda row: hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest())
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4y_joint_path_cover_confirmation",
        "status": "frozen_before_fresh_read_outcomes", "issue": ISSUE,
        "seed": SEED, "panel": panel, "cells": cells,
        "experimental_unit": "genome by locus; four technical seeds nested",
        "counts": {
            "genomes": 4, "genome_loci": 8,
            **dict(sorted(Counter(row["sample_type"] for row in cells).items())),
        },
        "fixed_condition": {
            "copies": 8, "topology": "interrupted", "alternate_depth": 2.0,
            "insert_mean": 220, "quality_profile": "constant",
        },
        "fixed_bounds": {
            "maximum_linkage_classes": 12, "maximum_evidence_classes": 128,
            "maximum_complete_paths": 4096, "maximum_partial_states": 100000,
            "maximum_cover_states": 100000, "maximum_optimal_covers": 2,
            "maximum_insert_z": 3.0, "rank_pruning": False,
        },
        "gates": {
            "minimum_high_identity_observable_cells": 4,
            "minimum_companion_identity_observable_cells": 4,
            "minimum_observable_unique_truth_fraction": 0.40,
            "minimum_observable_truth_in_witness_fraction": 0.70,
            "maximum_incorrect_observable_unique": 0,
            "maximum_control_unique": 0,
            "maximum_bounded_search_cells": 0,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True, "deterministic": True,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/evidence_closure.py": sha256(Path("helixatlas_path/evidence_closure.py")),
            "helixatlas_path/joint_path_cover.py": sha256(Path("helixatlas_path/joint_path_cover.py")),
            str(DEVELOPMENT): sha256(DEVELOPMENT),
            str(v21f4x.CONTRACT): sha256(v21f4x.CONTRACT),
        },
        "stopping_rule": "freeze any failed gate without post-outcome repair; V21g sealed",
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _summarize(rows: list[dict]) -> dict:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    observable = [row for row in positives if row["identity_observable"]]
    high = [row for row in observable if row["geometry_stratum"] == "predicted_high"]
    companion = [row for row in observable if row["geometry_stratum"] == "companion"]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    bounded = [row for row in rows if row["reason"] in {
        "partial_state_bound_exceeded", "complete_path_bound_exceeded",
        "cover_state_bound_exceeded", "linkage_class_bound_exceeded",
        "evidence_class_bound_exceeded",
    }]
    return {
        "cells": len(rows), "positive_cells": len(positives),
        "identity_observable_cells": len(observable),
        "high_identity_observable_cells": len(high),
        "companion_identity_observable_cells": len(companion),
        "observable_unique_truth_fraction": (
            sum(row["unique_path_set_is_truth"] is True for row in observable) / len(observable)
            if observable else 0.0
        ),
        "observable_truth_in_witness_fraction": (
            sum(row["truth_in_witness"] is True for row in observable) / len(observable)
            if observable else 0.0
        ),
        "incorrect_observable_unique": sum(
            row["unique_path_set"] and row["unique_path_set_is_truth"] is not True
            for row in observable
        ),
        "control_unique": sum(row["unique_path_set"] for row in controls),
        "bounded_search_cells": len(bounded),
        "status_counts": dict(sorted(Counter(row["status"] for row in rows).items())),
        "observable_status_counts": dict(sorted(Counter(row["status"] for row in observable).items())),
        "maximum_denoised_peak_states": max(row["denoised_peak_states"] for row in rows),
        "reference_candidate_count": sum(row["reference_candidate_count"] for row in rows),
        "runtime_seconds_total": sum(row["runtime_seconds"] for row in rows),
        "runtime_seconds_median": float(np.median([row["runtime_seconds"] for row in rows])),
    }


def run_confirmation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4y contract changed")
    contract = json.loads(CONTRACT.read_text())
    for artifact, expected in contract["source_artifacts"].items():
        if sha256(Path(artifact)) != expected:
            raise RuntimeError(f"frozen source changed: {artifact}")
    loci = v21f4q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif = loci[source["locus_id"]]
        rows.append(_run_cell(source, local, motif))
    summary = _summarize(rows)
    gates = contract["gates"]
    checks = {
        "high_identity_observable_cells": summary["high_identity_observable_cells"] >= gates["minimum_high_identity_observable_cells"],
        "companion_identity_observable_cells": summary["companion_identity_observable_cells"] >= gates["minimum_companion_identity_observable_cells"],
        "observable_unique_truth_fraction": summary["observable_unique_truth_fraction"] >= gates["minimum_observable_unique_truth_fraction"],
        "observable_truth_in_witness_fraction": summary["observable_truth_in_witness_fraction"] >= gates["minimum_observable_truth_in_witness_fraction"],
        "incorrect_observable_unique": summary["incorrect_observable_unique"] <= gates["maximum_incorrect_observable_unique"],
        "control_unique": summary["control_unique"] <= gates["maximum_control_unique"],
        "bounded_search_cells": summary["bounded_search_cells"] <= gates["maximum_bounded_search_cells"],
        "peak_rss_gib": _peak_rss_gib() <= gates["maximum_peak_rss_gib"],
        "zero_reference_candidates": summary["reference_candidate_count"] == 0,
    }
    first = contract["cells"][0]
    local, motif = loci[first["locus_id"]]
    repeated = _run_cell(first, local, motif)
    checks["deterministic"] = all(
        repeated[key] == rows[0][key] for key in repeated if key != "runtime_seconds"
    )
    payload = {
        "experiment": contract["experiment"], "issue": ISSUE,
        "contract_sha256": CONTRACT_SHA256, "rows": rows, "summary": summary,
        "checks": checks, "passed": all(checks.values()),
        "peak_rss_gib": _peak_rss_gib(),
        "interpretation_boundary": "mechanism evidence only; V21g and production remain sealed",
    }
    CONFIRMATION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run_attribution() -> dict:
    """Post-confirmation insert-interval ablation on the observable subset."""
    contract = json.loads(CONTRACT.read_text())
    confirmation = json.loads(CONFIRMATION.read_text())
    selected = {
        row["cell_id"] for row in confirmation["rows"] if row["identity_observable"]
    }
    loci = v21f4q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        if source["cell_id"] not in selected:
            continue
        local, motif = loci[source["locus_id"]]
        pairs, alternate = _materialize(source, local, motif)
        result = infer_minimum_joint_path_cover(
            pairs,
            local[PATH_START : PATH_START + 20],
            local[PATH_END - 20 : PATH_END],
            v21f4q._residual_config(),
            JointPathCoverConfig(
                expected_insert_mean=source["insert_mean"],
                maximum_insert_z=1e9,
            ),
        )
        truth = alternate[PATH_START:PATH_END]
        truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest()
        witness = result.get("witness_sequence_sha256", [])
        rows.append({
            "cell_id": source["cell_id"],
            "geometry_stratum": source["geometry_stratum"],
            "status": result["status"],
            "unique_path_set": result.get("unique_path_set", False),
            "unique_path_set_is_truth": (
                result.get("unique_path_set", False) and witness == [truth_hash]
            ),
            "truth_in_witness": truth_hash in witness,
            "two_mate_interval_class_count": result.get(
                "two_mate_interval_class_count", 0
            ),
        })
    summary = {
        "cells": len(rows),
        "unique_truth": sum(row["unique_path_set_is_truth"] for row in rows),
        "incorrect_unique": sum(
            row["unique_path_set"] and not row["unique_path_set_is_truth"]
            for row in rows
        ),
        "truth_in_witness": sum(row["truth_in_witness"] for row in rows),
        "status_counts": dict(sorted(Counter(row["status"] for row in rows).items())),
        "matches_primary_unique_truth_count": (
            sum(row["unique_path_set_is_truth"] for row in rows)
            == round(
                confirmation["summary"]["observable_unique_truth_fraction"]
                * confirmation["summary"]["identity_observable_cells"]
            )
        ),
    }
    payload = {
        "experiment": "kmer_sphere_v21f4y_insert_interval_ablation",
        "stage": "post_confirmation_diagnostic_only",
        "change": "maximum_insert_z set to an effectively unbounded value",
        "rows": rows, "summary": summary,
        "interpretation": (
            "unchanged outcomes imply that ordered multi-fragment path cover, "
            "not the insert cutoff, drove this panel's gain"
        ),
    }
    ATTRIBUTION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("develop", "prepare", "confirm", "attribute"))
    mode = parser.parse_args().mode
    result = {"develop": run_development, "prepare": prepare_contract,
              "confirm": run_confirmation, "attribute": run_attribution}[mode]()
    print(json.dumps({"mode": mode, "passed": result.get("passed"),
                      "summary": result.get("summary"),
                      "checks": result.get("checks")}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
