"""Freeze and run V21c repeat-aware development selection."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
import time
from dataclasses import asdict
from itertools import product
from pathlib import Path

import numpy as np

from helixatlas_path import SolverConfig, observability, reconstruct_secondary_path, simulate_pairs
from kmer_sphere_v21b_observable_benchmark import load_longest, mutate, sha256, text_sha256


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/20"
PREREG = Path("docs/kmer-sphere-v21c-repeat-remediation-preregistration.md")
V21B_CONTRACT = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
CONTRACT = Path("results/kmer_sphere_v21c_repeat_remediation_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21c_repeat_remediation_development.json")
SEED = 2026081601
CONTRACT_SHA256 = "923e1c2d8d593a916043994f44bf8755a3cfa564b9e0389c2daaa8b98b97c949"


def _stable_seed(*values: object) -> int:
    encoded = ":".join(map(str, values)).encode()
    return int.from_bytes(hashlib.sha256(encoded).digest()[:8], "big")


def prepare_contract() -> dict:
    source = json.loads(V21B_CONTRACT.read_text())
    source_sha = sha256(V21B_CONTRACT)
    if source_sha != "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477":
        raise RuntimeError("V21b contract drift")
    development = [row["accession"] for row in source["panel"] if row["split"] == "development"]
    sealed = [row["accession"] for row in source["panel"] if row["split"] == "reserved_heldout"]
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21c_repeat_remediation",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "authorized_development_accessions": development,
        "sealed_reserved_heldout_accessions": sealed,
        "screening_slice": {
            "alternate_depth": 4.0,
            "error_rate": 0.002,
            "insert_mean": 220,
            "sample_types": ["two_strain", "no_target"],
            "technical_seeds": source["parameters"]["technical_seeds"],
            "contexts": ["substitution", "tandem_repeat", "donor_segment"],
        },
        "simple_control": asdict(SolverConfig(beam_width=128)),
        "repeat_grid": {
            "beam_width": [64, 128],
            "maximum_node_visits": 6,
            "maximum_edge_visits": 5,
            "maximum_repeat_edges": [40, 60],
            "repeat_copy_penalty_weight": [3.0, 6.0],
            "maximum_path_edges": 220,
        },
        "selection_order": [
            "maximize fully-observable tandem-repeat exact recovery",
            "maximize fully-observable pooled non-repeat exact recovery",
            "minimize no-target false alternate rate",
            "minimize mean elapsed milliseconds",
        ],
        "gates": {
            "strict_repeat_exact_gain": True,
            "minimum_nonrepeat_exact_delta": 0.0,
            "maximum_no_target_false_alternate_delta": 0.0,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V21B_CONTRACT): source_sha,
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _load_panel(source: dict) -> tuple[list[dict], dict[str, str]]:
    panel = [row for row in source["panel"] if row["split"] == "development"]
    sequences = {}
    for row in panel:
        path = Path(row["fasta_path"])
        if sha256(path) != row["fasta_sha256"]:
            raise RuntimeError(f"FASTA drift: {row['accession']}")
        sequence = load_longest(path)
        if text_sha256(sequence) != row["longest_contig_sha256"]:
            raise RuntimeError(f"contig drift: {row['accession']}")
        sequences[row["accession"]] = sequence
    # Donors may reside in the sealed split; loading sequence to reproduce frozen
    # synthetic truth does not run or inspect any heldout caller outcome.
    for row in source["panel"]:
        if row["accession"] not in sequences:
            sequences[row["accession"]] = load_longest(Path(row["fasta_path"]))
    return panel, sequences


def _truth(genome: dict, locus: dict, sequences: dict[str, str], source: dict) -> tuple[str, str, str]:
    local = sequences[genome["accession"]][locus["contig_start"] : locus["contig_start"] + locus["local_length"]]
    donor = None
    if locus["context"] == "donor_segment":
        donor_sequence = sequences[locus["donor_accession"]]
        position = locus["contig_start"] + locus["local_length"] // 2
        donor_start = 1000 + (position % (len(donor_sequence) - 2050))
        donor = donor_sequence[donor_start : donor_start + 50]
    alternate, _ = mutate(local, locus["context"], donor)
    if text_sha256(local) != locus["local_sha256"] or text_sha256(alternate) != locus["alternate_sha256"]:
        raise RuntimeError(f"truth drift: {locus['locus_id']}")
    start = source["parameters"]["truth_path_start"]
    end = source["parameters"]["truth_path_end"]
    return local, alternate, alternate[start:end]


def _cells(contract: dict, source: dict):
    panel, sequences = _load_panel(source)
    factors = contract["screening_slice"]
    scheduled = []
    for genome in panel:
        for locus in genome["loci"]:
            for sample_type, technical_seed in product(factors["sample_types"], factors["technical_seeds"]):
                scheduled.append((genome, locus, sample_type, technical_seed))
    rng = np.random.default_rng(_stable_seed(SEED, "run_order"))
    for scheduled_index in rng.permutation(len(scheduled)):
        genome, locus, sample_type, technical_seed = scheduled[int(scheduled_index)]
        local, alternate, truth_path = _truth(genome, locus, sequences, source)
        cell_rng = np.random.default_rng(
            _stable_seed(SEED, genome["accession"], locus["locus_id"], sample_type, technical_seed)
        )
        major = simulate_pairs(
            local,
            source["parameters"]["dominant_depth"],
            factors["error_rate"],
            factors["insert_mean"],
            source["parameters"]["insert_sd"],
            cell_rng,
            "major",
            source="major",
        )
        minor = []
        if sample_type == "two_strain":
            minor = simulate_pairs(
                alternate,
                factors["alternate_depth"],
                factors["error_rate"],
                factors["insert_mean"],
                source["parameters"]["insert_sd"],
                cell_rng,
                "alternate",
                source="alternate",
            )
        rows = major + minor
        cell_rng.shuffle(rows)
        pairs = [row.observation for row in rows]
        observable = observability(pairs, truth_path, source["parameters"]["kmer"])
        yield {
            "accession": genome["accession"],
            "locus_id": locus["locus_id"],
            "context": locus["context"],
            "sample_type": sample_type,
            "technical_seed": technical_seed,
            "pairs": pairs,
            "entrance": locus["entrance_node"],
            "exit": locus["exit_node"],
            "truth_path": truth_path,
            "observability": observable,
        }


def _configurations(contract: dict) -> list[tuple[str, SolverConfig]]:
    control = SolverConfig(**contract["simple_control"])
    grid = contract["repeat_grid"]
    output = [("simple_control", control)]
    for beam, repeat_edges, weight in product(
        grid["beam_width"], grid["maximum_repeat_edges"], grid["repeat_copy_penalty_weight"]
    ):
        config = SolverConfig(
            beam_width=beam,
            maximum_path_edges=grid["maximum_path_edges"],
            maximum_node_visits=grid["maximum_node_visits"],
            maximum_edge_visits=grid["maximum_edge_visits"],
            maximum_repeat_edges=repeat_edges,
            repeat_copy_penalty_weight=weight,
        )
        name = f"repeat_b{beam}_r{repeat_edges}_w{weight:.1f}"
        output.append((name, config))
    return output


def _summarize(rows: list[dict], config_id: str) -> dict:
    group = [row for row in rows if row["config_id"] == config_id]
    positive = [row for row in group if row["sample_type"] == "two_strain"]
    complete = [row for row in positive if row["all_truth_edges_observed"]]
    no_target = [row for row in group if row["sample_type"] == "no_target"]
    contexts = {}
    for context in ("substitution", "tandem_repeat", "donor_segment"):
        subset = [row for row in complete if row["context"] == context]
        contexts[context] = {
            "complete_cells": len(subset),
            "exact_rate": sum(row["exact"] for row in subset) / max(1, len(subset)),
        }
    nonrepeat = [row for row in complete if row["context"] != "tandem_repeat"]
    return {
        "config_id": config_id,
        "cells": len(group),
        "complete_positive_cells": len(complete),
        "complete_exact_rate": sum(row["exact"] for row in complete) / max(1, len(complete)),
        "repeat_exact_rate": contexts["tandem_repeat"]["exact_rate"],
        "nonrepeat_exact_rate": sum(row["exact"] for row in nonrepeat) / max(1, len(nonrepeat)),
        "no_target_false_alternate_rate": sum(row["reported"] for row in no_target) / max(1, len(no_target)),
        "contexts": contexts,
        "mean_elapsed_ms": 1000 * sum(row["elapsed_seconds"] for row in group) / max(1, len(group)),
    }


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def run_development() -> dict:
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21c contract changed")
    contract = json.loads(CONTRACT.read_text())
    source = json.loads(V21B_CONTRACT.read_text())
    cells = list(_cells(contract, source))
    rows = []
    for config_id, config in _configurations(contract):
        for cell in cells:
            started = time.perf_counter()
            result = reconstruct_secondary_path(cell["pairs"], cell["entrance"], cell["exit"], config)
            elapsed = time.perf_counter() - started
            sequence = result.get("sequence")
            rows.append(
                {
                    "accession": cell["accession"],
                    "locus_id": cell["locus_id"],
                    "context": cell["context"],
                    "sample_type": cell["sample_type"],
                    "technical_seed": cell["technical_seed"],
                    "config_id": config_id,
                    "all_truth_edges_observed": cell["observability"]["all_truth_edges_observed"],
                    "truth_edge_observable_fraction": cell["observability"]["truth_edge_observable_fraction"],
                    "reported": sequence is not None,
                    "exact": sequence == cell["truth_path"] and cell["sample_type"] == "two_strain",
                    "result": result,
                    "elapsed_seconds": elapsed,
                }
            )
    summaries = [_summarize(rows, config_id) for config_id, _ in _configurations(contract)]
    control = next(row for row in summaries if row["config_id"] == "simple_control")
    candidates = [row for row in summaries if row["config_id"] != "simple_control"]
    selected = max(
        candidates,
        key=lambda row: (
            row["repeat_exact_rate"],
            row["nonrepeat_exact_rate"],
            -row["no_target_false_alternate_rate"],
            -row["mean_elapsed_ms"],
        ),
    )
    peak_rss_gib = _peak_rss_gib()
    gates = {
        "strict_repeat_exact_gain": selected["repeat_exact_rate"] > control["repeat_exact_rate"],
        "nonrepeat_not_worse": selected["nonrepeat_exact_rate"] >= control["nonrepeat_exact_rate"],
        "no_target_not_worse": selected["no_target_false_alternate_rate"] <= control["no_target_false_alternate_rate"],
        "peak_rss": peak_rss_gib <= contract["gates"]["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"],
        "contract_sha256": sha256(CONTRACT),
        "development_only": True,
        "reserved_heldout_opened": False,
        "rows": rows,
        "summaries": summaries,
        "selected": selected,
        "control": control,
        "peak_rss_gib": peak_rss_gib,
        "gates": gates,
        "passed": all(gates.values()),
    }
    DEVELOPMENT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--development", action="store_true")
    arguments = parser.parse_args()
    if arguments.prepare_contract == arguments.development:
        parser.error("choose exactly one action")
    if arguments.prepare_contract:
        prepare_contract()
    else:
        run_development()


if __name__ == "__main__":
    main()
