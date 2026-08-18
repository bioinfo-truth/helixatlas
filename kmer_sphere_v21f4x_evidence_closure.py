"""Develop, freeze, and confirm V21f4x observed evidence closure."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
import time
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path import (
    FragmentFrontierConfig,
    certify_observed_evidence_closure,
    propose_evidence_closed_frontier,
)
from kmer_sphere_v21b_observable_benchmark import sha256, text_sha256
from kmer_sphere_v21f4n_repeat_generalization import LOCAL_LENGTH, PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as v21f4q
import kmer_sphere_v21f4t_fresh_locus_validation as v21f4t
import kmer_sphere_v21f4v_adaptive_history_certificate as v21f4v
import kmer_sphere_v21f4w_geometry_blocked_loci as v21f4w


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/72"
PREREG = Path("docs/kmer-sphere-v21f4x-evidence-closure-preregistration.md")
DEVELOPMENT = Path("results/kmer_sphere_v21f4x_evidence_closure_development.json")
CONTRACT = Path("results/kmer_sphere_v21f4x_evidence_closure_contract.json")
CONFIRMATION = Path("results/kmer_sphere_v21f4x_evidence_closure_confirmation.json")
CONTRACT_SHA256 = "cdb3bef5e7197d5b881e0f677f97372a82c382160ddc3208b966acf1246b5d20"
AMENDMENT = Path("docs/kmer-sphere-v21f4x-evidence-closure-amendment-v2.md")
SEED = 2026082501
ACCESSIONS = v21f4t.ACCESSIONS
STRESS_TECHNICAL_SEEDS = tuple(range(2026082501, 2026082505))
CONTROL_TECHNICAL_SEED = 2026082591
STRESS_CONDITION = (8, "interrupted", 0.5, 220, "constant")


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _cell_id(row: dict) -> str:
    values = (
        row["accession"], row["locus_id"], row["geometry_stratum"],
        row["sample_type"], row.get("copies", "none"),
        row.get("topology", "none"), row.get("alternate_depth", 0),
        row["insert_mean"], row["quality_profile"], row["technical_seed"],
        "v21f4x",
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
            alternate, row["alternate_depth"], row["insert_mean"],
            row["quality_profile"], rng, "alternate"
        )
    pairs = v21f4q._opaque_shuffle(pairs, rng)
    if row["sample_type"] == "systematic_error":
        pairs = v21f4q._systematic_cycle_errors(pairs, rng)
    elif row["sample_type"] == "chimera":
        pairs = v21f4q._heterogeneous_chimeras(pairs, rng)
    return pairs, alternate


def _frontier_config() -> FragmentFrontierConfig:
    return FragmentFrontierConfig(
        portfolio_beam_width=768,
        maximum_paths=1024,
        maximum_evidence_states=4096,
        edge_quota_fraction=0.25,
        coherence_quota_fraction=0.50,
        fragment_coherence_weight=1.0,
    )


def _run_cell(
    row: dict,
    local: str,
    motif_bases: int,
    *,
    full_frontier: bool,
    materializer=None,
) -> dict:
    started = time.perf_counter()
    materializer = materializer or _materialize_cell
    pairs, alternate = materializer(row, local, motif_bases)
    entrance = local[PATH_START : PATH_START + 20]
    exit_node = local[PATH_END - 20 : PATH_END]
    if full_frontier:
        result = propose_evidence_closed_frontier(
            pairs, entrance, exit_node, v21f4q._residual_config(), _frontier_config()
        )
    else:
        result = certify_observed_evidence_closure(
            pairs, entrance, exit_node, v21f4q._residual_config()
        )
    truth = alternate[PATH_START:PATH_END] if alternate else None
    truth_evidence = (
        v21f4v._truth_evidence(pairs, local, truth, row["insert_mean"])
        if truth else None
    )
    closure = result.get("closure") or {}
    evidence = result.get("evidence") or {"classes": []}
    unique = closure.get("unique_identity_sequence")
    truth_hash = hashlib.sha256(truth.encode("ascii")).hexdigest() if truth else None
    unique_hash = hashlib.sha256(unique.encode("ascii")).hexdigest() if unique else None
    language_counts = Counter(
        item["language"]["language_status"] for item in evidence["classes"]
    )
    peak = max(
        (item["language"]["product_automaton_peak_states"]
         for item in evidence["classes"]),
        default=0,
    )
    output = {
        **row,
        "pair_count": len(pairs),
        "pair_multiset_sha256": v21f4q._pairs_sha256(pairs),
        "path_observable": truth_evidence["path_observable"] if truth_evidence else None,
        "presence_observable": (
            truth_evidence["presence_observable"] if truth_evidence else None
        ),
        "identity_observable": (
            truth_evidence["path_observable"] and truth_evidence["presence_observable"]
            if truth_evidence else None
        ),
        "truth_edge_observable_fraction": (
            truth_evidence["truth_edge_observable_fraction"] if truth_evidence else None
        ),
        "closure_status": result["status"],
        "closure_reason": result["reason"],
        "evidence_closed": closure.get("evidence_closed", False),
        "identity_emission_allowed": closure.get("identity_emission_allowed", False),
        "unique_identity_sha256": unique_hash,
        "unique_identity_is_truth": unique_hash == truth_hash if unique_hash else None,
        "evidence_class_count": evidence.get("retained_class_count", 0),
        "replicated_edge_class_count": evidence.get("replicated_edge_class_count", 0),
        "fragment_linkage_class_count": evidence.get("fragment_linkage_class_count", 0),
        "language_status_counts": dict(sorted(language_counts.items())),
        "ambiguous_linkage_class_count": len(
            closure.get("ambiguous_linkage_class_ids", [])
        ),
        "product_automaton_peak_states": peak,
        "rank_pruning_used_for_certificate": closure.get(
            "rank_pruning_used_for_certificate", False
        ),
        "full_frontier_run": full_frontier,
        "ranked_truth_in_proposal": (
            result.get("major_path") == truth
            or any(item["sequence"] == truth for item in result.get("rows", []))
            if truth and full_frontier else None
        ),
        "ranked_completed_path_count": len(result.get("rows", [])),
        "ranked_frontier_evidence_cap_hit": result.get(
            "evidence_reservation_cap_hit", False
        ),
        "reference_candidate_count": result["reference_candidate_count"],
        "runtime_seconds": time.perf_counter() - started,
    }
    return output


def run_development() -> dict:
    contract = json.loads(v21f4w.CONTRACT.read_text())
    loci = v21f4q._load_loci(contract)
    old_rows = json.loads(v21f4w.CONFIRMATION.read_text())["rows"]
    selected = [row for row in old_rows if row["history_stage_count"] > 1]
    for kind in ("no_target", "systematic_error", "chimera"):
        selected.extend([row for row in old_rows if row["sample_type"] == kind][:2])
    rows = []
    for old in selected:
        source = next(row for row in contract["cells"] if row["cell_id"] == old["cell_id"])
        local, motif_bases = loci[source["locus_id"]]
        rows.append(_run_cell(
            source,
            local,
            motif_bases,
            full_frontier=True,
            materializer=v21f4w._materialize_cell,
        ))
    adaptive = [row for row in rows if row["sample_type"] == "two_strain"]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    checks = {
        "all_adaptive_recovered_or_conservatively_withheld": all(
            row["unique_identity_is_truth"] is True
            or row["closure_status"] in {
                "evidence_closed_multi_explanation", "search_incomplete_ambiguous"
            }
            for row in adaptive
        ),
        "no_incorrect_adaptive_unique_identity": not any(
            row["unique_identity_is_truth"] is False for row in adaptive
        ),
        "no_control_unique_identity": not any(
            row["identity_emission_allowed"] for row in controls
        ),
        "no_rank_certificate": not any(
            row["rank_pruning_used_for_certificate"] for row in rows
        ),
        "zero_reference_candidates": not any(
            row["reference_candidate_count"] for row in rows
        ),
    }
    payload = {
        "experiment": "kmer_sphere_v21f4x_evidence_closure_development",
        "issue": ISSUE,
        "stage": "revealed_three_adaptive_cells_plus_six_controls",
        "rows": rows,
        "summary": {
            "cells": len(rows),
            "adaptive_cells": len(adaptive),
            "adaptive_status_counts": dict(sorted(Counter(
                row["closure_status"] for row in adaptive
            ).items())),
            "adaptive_ranked_truth_recovery": sum(
                row["ranked_truth_in_proposal"] is True for row in adaptive
            ),
            "adaptive_conservative_withholding": sum(
                not row["identity_emission_allowed"] for row in adaptive
            ),
            "control_unique_identity": sum(
                row["identity_emission_allowed"] for row in controls
            ),
            "maximum_product_automaton_peak_states": max(
                row["product_automaton_peak_states"] for row in rows
            ),
            "runtime_seconds_total": sum(row["runtime_seconds"] for row in rows),
        },
        "checks": checks,
        "passed": all(checks.values()),
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _choose_fresh_loci(sequence: str, accession: str, prior_starts: list[int]) -> list[dict]:
    rng = np.random.default_rng(int.from_bytes(
        hashlib.sha256(f"{SEED}:{accession}:fresh-loci".encode()).digest()[:8], "big"
    ))
    wanted = [("predicted_high", 6), ("companion", 10)]
    output = []
    occupied = list(prior_starts)
    positions = rng.permutation(np.arange(5000, len(sequence) - 5000, 1291))
    for stratum, motif_bases in wanted:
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
                "locus_id": f"{accession}_v21f4x_{len(output) + 1}",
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
            raise RuntimeError(f"unable to select {stratum} locus for {accession}")
    return output


def _positive_row(panel: dict, locus: dict, seed: int) -> dict:
    copies, topology, depth, insert, quality = STRESS_CONDITION
    row = {
        "accession": panel["accession"], "locus_id": locus["locus_id"],
        "geometry_stratum": locus["geometry_stratum"], "sample_type": "two_strain",
        "copies": copies, "topology": topology, "alternate_depth": depth,
        "insert_mean": insert, "quality_profile": quality, "technical_seed": seed,
    }
    row["cell_id"] = _cell_id(row)
    return row


def _control_row(panel: dict, locus: dict, sample_type: str) -> dict:
    insert, quality = (420, "cycle") if sample_type == "chimera" else (220, "constant")
    row = {
        "accession": panel["accession"], "locus_id": locus["locus_id"],
        "geometry_stratum": locus["geometry_stratum"], "sample_type": sample_type,
        "insert_mean": insert, "quality_profile": quality,
        "technical_seed": CONTROL_TECHNICAL_SEED,
    }
    row["cell_id"] = _cell_id(row)
    return row


def prepare_contract() -> dict:
    development = json.loads(DEVELOPMENT.read_text())
    if not development["passed"]:
        raise RuntimeError("development gates did not pass")
    prior_contracts = [
        json.loads(v21f4t.CONTRACT.read_text()),
        json.loads(v21f4w.CONTRACT.read_text()),
    ]
    prior_starts = {
        accession: [
            locus["contig_start"]
            for contract in prior_contracts
            for panel in contract["panel"] if panel["accession"] == accession
            for locus in panel["loci"]
        ]
        for accession in ACCESSIONS
    }
    panel = []
    cells = []
    for accession in ACCESSIONS:
        path = v21f4q._fasta_path(accession)
        sequence = v21f4q._load_longest(path)
        loci = _choose_fresh_loci(sequence, accession, prior_starts[accession])
        panel_row = {
            "accession": accession, "fasta_path": str(path),
            "fasta_sha256": sha256(path),
            "longest_contig_sha256": text_sha256(sequence), "loci": loci,
        }
        panel.append(panel_row)
        for locus in loci:
            cells.extend(_positive_row(panel_row, locus, seed) for seed in STRESS_TECHNICAL_SEEDS)
            cells.extend(_control_row(panel_row, locus, kind) for kind in (
                "no_target", "systematic_error", "chimera"
            ))
    cells.sort(key=lambda row: hashlib.sha256(f"{SEED}:{row['cell_id']}".encode()).digest())
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f4x_evidence_closure_confirmation",
        "status": "frozen_before_fresh_read_outcomes",
        "contract_amendment": (
            "v2 retains full per-trace progress and names empty evidence explicitly; "
            "panel, cells, gates, and original failed decision unchanged"
        ),
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "genome by fresh locus; technical seeds nested",
        "panel": panel,
        "cells": cells,
        "counts": {
            "genomes": len(panel), "genome_loci": 8,
            **dict(sorted(Counter(row["sample_type"] for row in cells).items())),
        },
        "fixed_mechanism": {
            "kmer": 21, "minimum_edge_fragments": 2,
            "minimum_linked_edges": 2, "maximum_classes": 512,
            "language_count_cap": 2, "product_automaton_peak_state_bound": 4096,
            "rank_pruning_used_for_certificate": False,
            "exact_identity_rule": "all linkage languages unique and same path",
            "reference_candidates": 0,
        },
        "gates": {
            "minimum_high_identity_observable_cells": 2,
            "minimum_companion_identity_observable_cells": 2,
            "minimum_identity_observable_closed_fraction": 1.0,
            "maximum_incorrect_unique_identity": 0,
            "maximum_control_unique_identity": 0,
            "maximum_product_automaton_peak_states": 4096,
            "zero_reference_candidates": True,
            "deterministic": True,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(AMENDMENT): sha256(AMENDMENT),
            "helixatlas_path/evidence_closure.py": sha256(Path("helixatlas_path/evidence_closure.py")),
            "helixatlas_path/fragment_frontier.py": sha256(Path("helixatlas_path/fragment_frontier.py")),
            str(DEVELOPMENT): sha256(DEVELOPMENT),
            str(v21f4t.CONTRACT): sha256(v21f4t.CONTRACT),
            str(v21f4w.CONTRACT): sha256(v21f4w.CONTRACT),
        },
        "stopping_rule": "freeze failed gates without tuning; V21g remains sealed",
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _summarize(rows: list[dict]) -> dict:
    positives = [row for row in rows if row["sample_type"] == "two_strain"]
    observable = [row for row in positives if row["identity_observable"]]
    high = [row for row in observable if row["geometry_stratum"] == "predicted_high"]
    companion = [row for row in observable if row["geometry_stratum"] == "companion"]
    controls = [row for row in rows if row["sample_type"] != "two_strain"]
    return {
        "cells": len(rows), "positive_cells": len(positives),
        "identity_observable_cells": len(observable),
        "high_identity_observable_cells": len(high),
        "companion_identity_observable_cells": len(companion),
        "identity_observable_closed_fraction": (
            sum(row["evidence_closed"] for row in observable) / len(observable)
            if observable else 0.0
        ),
        "identity_observable_status_counts": dict(sorted(Counter(
            row["closure_status"] for row in observable
        ).items())),
        "identity_observable_unique_identity": sum(
            row["identity_emission_allowed"] for row in observable
        ),
        "identity_observable_multi_explanation": sum(
            row["closure_status"] == "evidence_closed_multi_explanation"
            for row in observable
        ),
        "incorrect_unique_identity": sum(
            row["unique_identity_is_truth"] is False for row in positives
        ),
        "control_unique_identity": sum(
            row["identity_emission_allowed"] for row in controls
        ),
        "control_status_counts": {
            kind: dict(sorted(Counter(
                row["closure_status"] for row in controls if row["sample_type"] == kind
            ).items()))
            for kind in ("no_target", "systematic_error", "chimera")
        },
        "maximum_product_automaton_peak_states": max(
            row["product_automaton_peak_states"] for row in rows
        ),
        "rank_pruning_certificate_violations": sum(
            row["rank_pruning_used_for_certificate"] for row in rows
        ),
        "reference_candidate_count": sum(row["reference_candidate_count"] for row in rows),
        "runtime_seconds_total": sum(row["runtime_seconds"] for row in rows),
        "runtime_seconds_median": float(np.median([row["runtime_seconds"] for row in rows])),
    }


def run_confirmation() -> dict:
    if CONTRACT_SHA256 == "TO_BE_FROZEN" or sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f4x contract changed")
    contract = json.loads(CONTRACT.read_text())
    for path, expected in contract["source_artifacts"].items():
        if sha256(Path(path)) != expected:
            raise RuntimeError(f"frozen source changed: {path}")
    loci = v21f4q._load_loci(contract)
    rows = []
    for source in contract["cells"]:
        local, motif_bases = loci[source["locus_id"]]
        rows.append(_run_cell(source, local, motif_bases, full_frontier=False))
    summary = _summarize(rows)
    gates = contract["gates"]
    checks = {
        "high_identity_observable_cells": summary["high_identity_observable_cells"] >= gates["minimum_high_identity_observable_cells"],
        "companion_identity_observable_cells": summary["companion_identity_observable_cells"] >= gates["minimum_companion_identity_observable_cells"],
        "identity_observable_closed_fraction": summary["identity_observable_closed_fraction"] >= gates["minimum_identity_observable_closed_fraction"],
        "incorrect_unique_identity": summary["incorrect_unique_identity"] <= gates["maximum_incorrect_unique_identity"],
        "control_unique_identity": summary["control_unique_identity"] <= gates["maximum_control_unique_identity"],
        "product_automaton_peak_states": summary["maximum_product_automaton_peak_states"] <= gates["maximum_product_automaton_peak_states"],
        "no_rank_pruning_in_certificate": summary["rank_pruning_certificate_violations"] == 0,
        "zero_reference_candidates": summary["reference_candidate_count"] == 0,
        "peak_rss_gib": _peak_rss_gib() <= 2.0,
    }
    first = contract["cells"][0]
    local, motif_bases = loci[first["locus_id"]]
    repeated = _run_cell(first, local, motif_bases, full_frontier=False)
    deterministic = all(
        repeated[key] == rows[0][key] for key in repeated if key != "runtime_seconds"
    )
    checks["deterministic"] = deterministic
    payload = {
        "experiment": contract["experiment"], "issue": ISSUE,
        "contract_sha256": CONTRACT_SHA256, "rows": rows, "summary": summary,
        "checks": checks, "passed": all(checks.values()),
        "peak_rss_gib": _peak_rss_gib(), "deterministic_replay": deterministic,
        "interpretation_boundary": (
            "closed multi-explanation is positive closure behavior but not exact identity; "
            "no production-readiness or V21g claim"
        ),
    }
    CONFIRMATION.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("develop", "prepare", "confirm"))
    args = parser.parse_args()
    result = {
        "develop": run_development,
        "prepare": prepare_contract,
        "confirm": run_confirmation,
    }[args.mode]()
    print(json.dumps({
        "mode": args.mode, "passed": result.get("passed"),
        "summary": result.get("summary"), "checks": result.get("checks"),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
