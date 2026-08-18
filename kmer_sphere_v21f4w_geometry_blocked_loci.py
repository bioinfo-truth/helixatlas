"""Freeze and run V21f4w geometry-blocked fresh-locus confirmation."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path import score_reconvergence_geometry
from kmer_sphere_v21b_observable_benchmark import sha256, text_sha256
from kmer_sphere_v21f4n_repeat_generalization import LOCAL_LENGTH, PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as v21f4q
import kmer_sphere_v21f4t_fresh_locus_validation as v21f4t
import kmer_sphere_v21f4v_adaptive_history_certificate as v21f4v


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/70"
PREREG = Path("docs/kmer-sphere-v21f4w-geometry-blocked-loci-preregistration.md")
DEVELOPMENT = Path("results/kmer_sphere_v21f4w_geometry_blocked_loci_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4w_geometry_blocked_loci_contract.json")
CONFIRMATION = Path("results/kmer_sphere_v21f4w_geometry_blocked_loci_confirmation.json")
CONTRACT_SHA256 = "0fcf352813a3d88b87181200fe61caa4d650b82b0eba1e6eb7dd3946a5fa5be6"
SEED = 2026082401
ACCESSIONS = v21f4t.ACCESSIONS
STRESS_TECHNICAL_SEEDS = tuple(range(2026082401, 2026082409))
SENTINEL_TECHNICAL_SEED = 2026082491
CONTROL_TECHNICAL_SEED = 2026082492
STRESS_CONDITION = (8, "interrupted", 0.5, 220, "constant")
SENTINEL_CONDITION = (3, "interrupted", 2.0, 420, "constant")


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["geometry_stratum"],
        row["design_condition"], row["sample_type"],
        row.get("copies", "none"), row.get("topology", "none"),
        row.get("alternate_depth", 0), row["insert_mean"],
        row["quality_profile"], row["technical_seed"], "v21f4w",
    )
    return ":".join(map(str, values))


def _materialize_cell(row: dict, local: str, motif_bases: int):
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
            alternate,
            row["alternate_depth"],
            row["insert_mean"],
            row["quality_profile"],
            rng,
            "alternate",
        )
    pairs = v21f4q._opaque_shuffle(pairs, rng)
    if row["sample_type"] == "systematic_error":
        pairs = v21f4q._systematic_cycle_errors(pairs, rng)
    elif row["sample_type"] == "chimera":
        pairs = v21f4q._heterogeneous_chimeras(pairs, rng)
    return pairs, alternate


def _geometry(local: str, motif_bases: int) -> dict:
    alternate, _ = v21f4q._construct_alternate(
        local, motif_bases, *STRESS_CONDITION[:2]
    )
    return score_reconvergence_geometry([
        local[PATH_START:PATH_END],
        alternate[PATH_START:PATH_END],
    ])


def _eligible_local(sequence: str, start: int) -> str | None:
    local = sequence[start : start + LOCAL_LENGTH]
    if len(local) != LOCAL_LENGTH or set(local) - set("ACGT"):
        return None
    for motif_bases in (6, 10):
        motif = local[200 : 200 + motif_bases]
        if v21f4t._minimal_period(motif) != motif_bases:
            return None
    entrance = local[PATH_START : PATH_START + 20]
    exit_node = local[PATH_END - 20 : PATH_END]
    if sequence.count(entrance) != 1 or sequence.count(exit_node) != 1:
        return None
    return local


def _choose_geometry_blocked_loci(
    sequence: str,
    accession: str,
    prior_starts: list[int],
) -> list[dict]:
    rng = np.random.default_rng(
        int.from_bytes(
            hashlib.sha256(f"{SEED}:{accession}:candidate-order".encode()).digest()[:8],
            "big",
        )
    )
    selected: list[tuple[int, str]] = []
    occupied = list(prior_starts)
    positions = rng.permutation(np.arange(5000, len(sequence) - 5000, 1291))
    for position in positions:
        if len(selected) == 4:
            break
        start = int(position) - LOCAL_LENGTH // 2
        if any(abs(start - previous) < 3000 for previous in occupied):
            continue
        local = _eligible_local(sequence, start)
        if local is None:
            continue
        occupied.append(start)
        selected.append((start, local))
    if len(selected) != 4:
        raise RuntimeError(f"unable to select four fresh loci for {accession}")

    allocation_rng = np.random.default_rng(
        int.from_bytes(
            hashlib.sha256(f"{SEED}:{accession}:stratum-allocation".encode()).digest()[:8],
            "big",
        )
    )
    labels = np.asarray(["predicted_high", "predicted_high", "companion", "companion"])
    labels = labels[allocation_rng.permutation(len(labels))]
    output = []
    for index, ((start, local), stratum) in enumerate(zip(selected, labels, strict=True), 1):
        motif_bases = 6 if stratum == "predicted_high" else 10
        geometry = _geometry(local, motif_bases)
        if geometry["predicted_high_pressure"] != (stratum == "predicted_high"):
            raise RuntimeError("geometry stratum did not match the frozen allocation")
        motif = local[200 : 200 + motif_bases]
        output.append({
            "locus_id": f"{accession}_v21f4w_{index}",
            "contig_start": start,
            "geometry_stratum": stratum,
            "motif_bases": motif_bases,
            "local_sha256": text_sha256(local),
            "motif_sha256": text_sha256(motif),
            "entrance_sha256": text_sha256(local[PATH_START : PATH_START + 20]),
            "exit_sha256": text_sha256(local[PATH_END - 20 : PATH_END]),
            "geometry": geometry,
        })
    return output


def run_development() -> dict:
    contract = json.loads(v21f4t.CONTRACT.read_text())
    loci = v21f4q._load_loci(contract)
    rows = []
    for panel in contract["panel"]:
        for locus in panel["loci"]:
            local, motif_bases = loci[locus["locus_id"]]
            rows.append({
                "accession": panel["accession"],
                "locus_id": locus["locus_id"],
                "motif_bases": motif_bases,
                "geometry": _geometry(local, motif_bases),
            })
    known = json.loads(v21f4v.DEVELOPMENT.read_text())["known_misses"]
    known_ids = {row["locus_id"] for row in known}
    known_rows = [row for row in rows if row["locus_id"] in known_ids]
    payload = {
        "experiment": "kmer_sphere_v21f4w_geometry_development",
        "stage": "revealed_loci_geometry_calibration_only",
        "geometry_threshold": 512,
        "revealed_loci": rows,
        "known_miss_locus_ids": sorted(known_ids),
        "known_misses_predicted_high_pressure": sum(
            row["geometry"]["predicted_high_pressure"] for row in known_rows
        ),
        "known_miss_count": len(known_ids),
        "selection_inputs_exclude_reads_and_caller_outcomes": True,
        "prior_failures_reclassified": False,
        "reserved_heldout_opened": False,
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _positive_row(panel: dict, locus: dict, condition: tuple, seed: int, label: str) -> dict:
    copies, topology, depth, insert, quality = condition
    row = {
        "accession": panel["accession"],
        "locus_id": locus["locus_id"],
        "geometry_stratum": locus["geometry_stratum"],
        "design_condition": label,
        "sample_type": "two_strain",
        "copies": copies,
        "topology": topology,
        "alternate_depth": depth,
        "insert_mean": insert,
        "quality_profile": quality,
        "technical_seed": seed,
    }
    row["cell_id"] = _cell_id(row)
    return row


def _control_row(panel: dict, locus: dict, sample_type: str) -> dict:
    insert, quality = (420, "cycle") if sample_type == "chimera" else (220, "constant")
    row = {
        "accession": panel["accession"],
        "locus_id": locus["locus_id"],
        "geometry_stratum": locus["geometry_stratum"],
        "design_condition": sample_type,
        "sample_type": sample_type,
        "insert_mean": insert,
        "quality_profile": quality,
        "technical_seed": CONTROL_TECHNICAL_SEED,
    }
    row["cell_id"] = _cell_id(row)
    return row


def prepare_contract() -> dict:
    development = json.loads(DEVELOPMENT.read_text())
    if development["known_misses_predicted_high_pressure"] != development["known_miss_count"]:
        raise RuntimeError("geometry score did not include both revealed misses")
    if not development["selection_inputs_exclude_reads_and_caller_outcomes"]:
        raise RuntimeError("geometry development violated the selection boundary")

    prior = json.loads(v21f4t.CONTRACT.read_text())
    prior_by_accession = {
        panel["accession"]: [locus["contig_start"] for locus in panel["loci"]]
        for panel in prior["panel"]
    }
    v21b = json.loads(v21f4q.V21B_CONTRACT.read_text())
    reserved = {
        row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
    }
    if set(ACCESSIONS) & reserved:
        raise RuntimeError("V21f4w accession overlaps the sealed V21g panel")

    panel = []
    cells = []
    for accession in ACCESSIONS:
        path = v21f4q._fasta_path(accession)
        sequence = v21f4q._load_longest(path)
        loci = _choose_geometry_blocked_loci(
            sequence, accession, prior_by_accession[accession]
        )
        panel_row = {
            "accession": accession,
            "fasta_path": str(path),
            "fasta_sha256": sha256(path),
            "longest_contig_sha256": text_sha256(sequence),
            "loci": loci,
        }
        panel.append(panel_row)
        for locus in loci:
            for technical_seed in STRESS_TECHNICAL_SEEDS:
                cells.append(_positive_row(
                    panel_row, locus, STRESS_CONDITION, technical_seed, "stress"
                ))
            cells.append(_positive_row(
                panel_row,
                locus,
                SENTINEL_CONDITION,
                SENTINEL_TECHNICAL_SEED,
                "sentinel",
            ))
            for sample_type in ("no_target", "systematic_error", "chimera"):
                cells.append(_control_row(panel_row, locus, sample_type))
    cells.sort(key=lambda row: hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest())
    counts = Counter(row["sample_type"] for row in cells)
    stratum_counts = Counter(
        (row["geometry_stratum"], row["design_condition"]) for row in cells
    )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4w_geometry_blocked_loci_confirmation",
        "status": "frozen_before_simulated_read_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "genome by locus, blocked by genome; technical seeds nested",
        "panel_selection": {
            "genome_blocks": list(ACCESSIONS),
            "fresh_loci_per_genome": 4,
            "within_genome_allocation": "seeded two predicted-high and two companion",
            "prior_locus_exclusion_bases": 3000,
            "geometry_inputs": "major and predefined alternate path sequences only",
            "simulated_reads_or_caller_outcomes_used": False,
        },
        "panel": panel,
        "cells": cells,
        "counts": {
            "genomes": len(panel),
            "genome_loci": sum(len(row["loci"]) for row in panel),
            **dict(sorted(counts.items())),
            "predicted_high_stress": stratum_counts[("predicted_high", "stress")],
            "companion_stress": stratum_counts[("companion", "stress")],
        },
        "fixed_geometry": {
            "kmer": 21,
            "stress_condition": {
                "copies": 8, "topology": "interrupted", "alternate_depth": 0.5,
                "insert_mean": 220, "quality_profile": "constant",
            },
            "high_pressure_motif_bases": 6,
            "companion_motif_bases": 10,
            "predicted_high_threshold": 512,
            "reads_or_caller_outcomes_accepted": False,
        },
        "fixed_caller": {
            "history_schedule": list(v21f4v.STABILITY_CONFIG.history_schedule),
            "minimum_stable_terminal_levels": v21f4v.STABILITY_CONFIG.minimum_stable_terminal_levels,
            "initial_beam_width": 512,
            "expanded_beam_width": 768,
            "artifact_presence": "unchanged V21f4v",
            "unstable_output": "search_incomplete_ambiguous",
            "reference_candidates": 0,
        },
        "technical_seeds": {
            "stress": list(STRESS_TECHNICAL_SEEDS),
            "sentinel": SENTINEL_TECHNICAL_SEED,
            "controls": CONTROL_TECHNICAL_SEED,
            "nested_not_independent": True,
        },
        "gates": {
            "minimum_high_stress_path_observable_cells": 4,
            "minimum_companion_stress_path_observable_cells": 4,
            "minimum_high_pressure_escalated_cells": 2,
            "minimum_high_pressure_escalating_units": 2,
            "minimum_high_minus_companion_escalation_rate": 0.02,
            "minimum_presence_observable_escalated_high_cells": 1,
            "minimum_escalated_terminal_stability_rate": 0.80,
            "minimum_presence_observable_escalated_h1_truth_rate": 0.95,
            "minimum_path_observable_proposal_recall": 0.90,
            "maximum_lost_fixed_three_path_hits": 0,
            "minimum_presence_observable_h1_coverage": 0.80,
            "minimum_presence_observable_h1_conditional_truth_in_component_set": 0.95,
            "maximum_presence_unobservable_h1": 0,
            "maximum_uncertified_reported_h1": 0,
            "maximum_no_target_h1": 0,
            "maximum_systematic_error_h1": 0,
            "maximum_chimera_h1": 0,
            "maximum_control_false_unique": 0,
            "maximum_selected_histories_per_node": 8,
            "maximum_expanded_state_ratio_vs_fixed_three": 2.0,
            "maximum_peak_rss_gib": 2.0,
            "zero_reference_candidates": True,
            "deterministic": True,
        },
        "caller_input_excludes": [
            "truth_sequence", "geometry_stratum", "design_condition", "sample_type",
            "path_observable", "presence_observable", "source_label", "fragment_start",
            "realized_insert", "reference_candidates", "permutation_null",
        ],
        "sealed_reserved_heldout_accessions": sorted(reserved),
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            "helixatlas_path/reconvergence_geometry.py": sha256(Path("helixatlas_path/reconvergence_geometry.py")),
            "helixatlas_path/fragment_frontier.py": sha256(Path("helixatlas_path/fragment_frontier.py")),
            "helixatlas_path/search_certificate.py": sha256(Path("helixatlas_path/search_certificate.py")),
            "kmer_sphere_v21f4v_adaptive_history_certificate.py": sha256(Path("kmer_sphere_v21f4v_adaptive_history_certificate.py")),
            str(DEVELOPMENT): sha256(DEVELOPMENT),
            str(v21f4t.CONTRACT): sha256(v21f4t.CONTRACT),
            str(v21f4v.CONTRACT): sha256(v21f4v.CONTRACT),
            str(v21f4v.CONFIRMATION): sha256(v21f4v.CONFIRMATION),
        },
        "stopping_rule": (
            "any failed gate freezes V21f4w without schedule, geometry, seed, or threshold repair; "
            "a pass supports only a separate V21g readiness decision"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _compact_row(row: dict) -> dict:
    compact = dict(row)
    compact["stages"] = [
        {key: value for key, value in stage.items() if key not in {"major_path", "frontier_sequences"}}
        for stage in row["stages"]
    ]
    return compact


def _summarize(rows: list[dict]) -> dict:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    stress = [row for row in positives if row["design_condition"] == "stress"]
    high = [row for row in stress if row["geometry_stratum"] == "predicted_high"]
    companion = [row for row in stress if row["geometry_stratum"] == "companion"]
    escalated = [row for row in stress if row["history_stage_count"] > 1]
    high_escalated = [row for row in high if row["history_stage_count"] > 1]
    companion_escalated = [row for row in companion if row["history_stage_count"] > 1]
    presence_escalated_high = [row for row in high_escalated if row["presence_observable"]]
    presence_reported_h1 = [
        row for row in presence_escalated_high if row["artifact_presence_status"] == "h1_added"
    ]
    path_observable = [row for row in positives if row["path_observable"]]
    presence_observable = [row for row in positives if row["presence_observable"]]
    presence_h1 = [
        row for row in presence_observable if row["artifact_presence_status"] == "h1_added"
    ]
    fixed_hits = [row for row in path_observable if row["fixed_three_truth_in_proposal"]]
    controls = {
        kind: [row for row in rows if row["sample_type"] == kind]
        for kind in ("no_target", "systematic_error", "chimera")
    }
    high_rate = len(high_escalated) / len(high)
    companion_rate = len(companion_escalated) / len(companion)
    return {
        "cells": len(rows),
        "positive_cells": len(positives),
        "stress_cells": len(stress),
        "high_stress_cells": len(high),
        "companion_stress_cells": len(companion),
        "high_stress_path_observable_cells": sum(row["path_observable"] for row in high),
        "companion_stress_path_observable_cells": sum(row["path_observable"] for row in companion),
        "high_pressure_escalated_cells": len(high_escalated),
        "companion_escalated_cells": len(companion_escalated),
        "high_pressure_escalating_units": len({
            (row["accession"], row["locus_id"]) for row in high_escalated
        }),
        "companion_escalating_units": len({
            (row["accession"], row["locus_id"]) for row in companion_escalated
        }),
        "high_pressure_escalation_rate": high_rate,
        "companion_escalation_rate": companion_rate,
        "high_minus_companion_escalation_rate": high_rate - companion_rate,
        "presence_observable_escalated_high_cells": len(presence_escalated_high),
        "escalated_terminal_stability_rate": (
            sum(row["search_certificate_status"] == "search_stable_within_schedule" for row in escalated)
            / len(escalated) if escalated else 0.0
        ),
        "presence_observable_escalated_h1_truth_rate": (
            sum(row["truth_in_component_set"] is True for row in presence_reported_h1)
            / len(presence_reported_h1) if presence_reported_h1 else 0.0
        ),
        "path_observable_cells": len(path_observable),
        "path_observable_proposal_recall": (
            sum(row["truth_in_proposal"] is True for row in path_observable)
            / len(path_observable) if path_observable else 0.0
        ),
        "lost_fixed_three_path_hits": sum(not row["truth_in_proposal"] for row in fixed_hits),
        "presence_observable_cells": len(presence_observable),
        "presence_observable_h1_coverage": (
            len(presence_h1) / len(presence_observable) if presence_observable else 0.0
        ),
        "presence_observable_h1_conditional_truth_in_component_set": (
            sum(row["truth_in_component_set"] is True for row in presence_h1)
            / len(presence_h1) if presence_h1 else 0.0
        ),
        "presence_unobservable_h1": sum(
            not row["presence_observable"] and row["artifact_presence_status"] == "h1_added"
            for row in positives
        ),
        "uncertified_reported_h1": sum(
            row["artifact_presence_status"] == "h1_added" and not row["h1_emission_allowed"]
            for row in rows
        ),
        "search_incomplete_ambiguous": sum(
            row["search_certificate_status"] == "search_incomplete_ambiguous" for row in rows
        ),
        "no_target_h1": sum(row["artifact_presence_status"] == "h1_added" for row in controls["no_target"]),
        "systematic_error_h1": sum(row["artifact_presence_status"] == "h1_added" for row in controls["systematic_error"]),
        "chimera_h1": sum(row["artifact_presence_status"] == "h1_added" for row in controls["chimera"]),
        "control_false_unique": sum(
            row["artifact_presence_status"] == "h1_added" and row["class_status"] == "resolved"
            for values in controls.values() for row in values
        ),
        "control_status_counts": {
            kind: dict(sorted(Counter(row["artifact_presence_status"] for row in values).items()))
            for kind, values in controls.items()
        },
        "maximum_selected_histories_per_node": max(row["selected_histories_per_node"] for row in rows),
        "expanded_state_ratio_vs_fixed_three": (
            sum(row["expanded_states"] for row in rows)
            / sum(row["fixed_three_expanded_states"] for row in rows)
        ),
        "expanded_states_total": sum(row["expanded_states"] for row in rows),
        "runtime_seconds_total": sum(row["runtime_seconds"] for row in rows),
        "runtime_seconds_median": float(np.median([row["runtime_seconds"] for row in rows])),
    }


def run_confirmation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4w contract changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source changed: {path}")
    loci = v21f4q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        rows.append(_compact_row(v21f4v._run_cell(
            source, local, motif_bases, materializer=_materialize_cell
        )))
    summary = _summarize(rows)
    gates = contract["gates"]
    checks = {
        "high_stress_path_observable_cells": summary["high_stress_path_observable_cells"] >= gates["minimum_high_stress_path_observable_cells"],
        "companion_stress_path_observable_cells": summary["companion_stress_path_observable_cells"] >= gates["minimum_companion_stress_path_observable_cells"],
        "high_pressure_escalated_cells": summary["high_pressure_escalated_cells"] >= gates["minimum_high_pressure_escalated_cells"],
        "high_pressure_escalating_units": summary["high_pressure_escalating_units"] >= gates["minimum_high_pressure_escalating_units"],
        "high_minus_companion_escalation_rate": summary["high_minus_companion_escalation_rate"] >= gates["minimum_high_minus_companion_escalation_rate"],
        "presence_observable_escalated_high_cells": summary["presence_observable_escalated_high_cells"] >= gates["minimum_presence_observable_escalated_high_cells"],
        "escalated_terminal_stability_rate": summary["escalated_terminal_stability_rate"] >= gates["minimum_escalated_terminal_stability_rate"],
        "presence_observable_escalated_h1_truth_rate": summary["presence_observable_escalated_h1_truth_rate"] >= gates["minimum_presence_observable_escalated_h1_truth_rate"],
        "path_observable_proposal_recall": summary["path_observable_proposal_recall"] >= gates["minimum_path_observable_proposal_recall"],
        "lost_fixed_three_path_hits": summary["lost_fixed_three_path_hits"] <= gates["maximum_lost_fixed_three_path_hits"],
        "presence_observable_h1_coverage": summary["presence_observable_h1_coverage"] >= gates["minimum_presence_observable_h1_coverage"],
        "presence_observable_h1_conditional_truth_in_component_set": summary["presence_observable_h1_conditional_truth_in_component_set"] >= gates["minimum_presence_observable_h1_conditional_truth_in_component_set"],
        "presence_unobservable_h1": summary["presence_unobservable_h1"] <= gates["maximum_presence_unobservable_h1"],
        "uncertified_reported_h1": summary["uncertified_reported_h1"] <= gates["maximum_uncertified_reported_h1"],
        "no_target_h1": summary["no_target_h1"] <= gates["maximum_no_target_h1"],
        "systematic_error_h1": summary["systematic_error_h1"] <= gates["maximum_systematic_error_h1"],
        "chimera_h1": summary["chimera_h1"] <= gates["maximum_chimera_h1"],
        "control_false_unique": summary["control_false_unique"] <= gates["maximum_control_false_unique"],
        "selected_histories_per_node": summary["maximum_selected_histories_per_node"] <= gates["maximum_selected_histories_per_node"],
        "expanded_state_ratio_vs_fixed_three": summary["expanded_state_ratio_vs_fixed_three"] <= gates["maximum_expanded_state_ratio_vs_fixed_three"],
    }
    first = contract["cells"][0]
    local, motif_bases = loci[first["locus_id"]]
    repeated = _compact_row(v21f4v._run_cell(
        first, local, motif_bases, materializer=_materialize_cell
    ))
    deterministic = all(
        repeated[key] == rows[0][key] for key in repeated if key != "runtime_seconds"
    )
    cross_cutting = {
        "zero_reference_candidates": all(row["reference_candidate_count"] == 0 for row in rows),
        "deterministic": deterministic,
        "memory": _peak_rss_gib() <= gates["maximum_peak_rss_gib"],
        "reserved_heldout_sealed": not any(
            row["accession"] in set(contract["sealed_reserved_heldout_accessions"])
            for row in rows
        ),
    }
    passed = all(checks.values()) and all(cross_cutting.values())
    payload = {
        "experiment": contract["experiment"],
        "stage": "geometry_blocked_fresh_locus_confirmation",
        "contract_sha256": CONTRACT_SHA256,
        "passed": passed,
        "adaptive_branch_coverage_gap_closed": passed,
        "v21g_readiness_review_authorized": passed,
        "v21g_opened": False,
        "prior_failures_reclassified": False,
        "reserved_heldout_opened": False,
        "summary": summary,
        "gates": checks,
        "cross_cutting": cross_cutting,
        "peak_rss_gib": _peak_rss_gib(),
        "rows": rows,
    }
    CONFIRMATION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--development", action="store_true")
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--confirmation", action="store_true")
    arguments = parser.parse_args()
    if sum((arguments.development, arguments.prepare_contract, arguments.confirmation)) != 1:
        parser.error("choose exactly one action")
    if arguments.development:
        run_development()
    elif arguments.prepare_contract:
        prepare_contract()
    else:
        run_confirmation()


if __name__ == "__main__":
    main()
