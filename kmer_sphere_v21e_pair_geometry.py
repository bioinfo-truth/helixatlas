"""Freeze and run V21e paired-fragment geometry selection."""

from __future__ import annotations

import argparse
import json
import resource
import time
from dataclasses import asdict
from itertools import product
from pathlib import Path

from helixatlas_path import PairObservation, SolverConfig, reconstruct_secondary_path
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _cells, _summarize


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/22"
PREREG = Path("docs/kmer-sphere-v21e-pair-geometry-preregistration.md")
V21B_CONTRACT = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21C_CONTRACT = Path("results/kmer_sphere_v21c_repeat_remediation_contract.json")
V21D_CONTRACT = Path("results/kmer_sphere_v21d_quality_likelihood_contract.json")
V21D_DEVELOPMENT = Path("results/kmer_sphere_v21d_quality_likelihood_development.json")
CONTRACT = Path("results/kmer_sphere_v21e_pair_geometry_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21e_pair_geometry_development.json")
CONTRACT_SHA256 = "1b5eb8f434713690043725f739058a0d746a122f7ff3fd5e03a2f8ef1cda13ab"


def _control_config() -> SolverConfig:
    return SolverConfig(
        beam_width=64,
        minimum_fragments=2,
        maximum_path_edges=220,
        maximum_node_visits=6,
        maximum_edge_visits=5,
        maximum_repeat_edges=40,
        repeat_copy_penalty_weight=3.0,
        use_base_qualities=True,
        quality_score_weight=0.05,
        minimum_quality_log_odds=2.0,
    )


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21d = json.loads(V21D_DEVELOPMENT.read_text())
    if sha256(V21B_CONTRACT) != "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477":
        raise RuntimeError("V21b contract drift")
    if sha256(V21D_CONTRACT) != "52daa4de185e31466b1eb4182f56d34d9484cd749adc90c10a1d27fe6ee34629":
        raise RuntimeError("V21d contract drift")
    if v21d["selected"]["config_id"] != "quality_f2_w0.05_q2.0" or not v21d["passed"]:
        raise RuntimeError("V21d selection drift")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21e_pair_geometry",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "screening_slice": json.loads(V21C_CONTRACT.read_text())["screening_slice"],
        "v21d_control": asdict(_control_config()),
        "broken_link": "rotate complete R2 sequence and quality by half the cell pair count",
        "pair_grid": {
            "pair_geometry_weight": [0.1, 0.2],
            "minimum_compatible_pairs": [0, 1],
            "maximum_pair_z": [2.0, 3.0],
            "minimum_pair_kmers": 3,
            "expected_insert_mean": 220,
            "insert_sd": 30,
            "read_length": 150,
        },
        "selection_order": [
            "maximize correct-minus-broken fully-observable exact recovery",
            "maximize correct-arm fully-observable exact recovery",
            "minimize correct-arm no-target false alternate rate",
            "prefer minimum compatible pair, lower z-score, and lower geometry weight",
        ],
        "gates": {
            "strict_positive_pairing_gain": True,
            "minimum_correct_exact_delta_from_v21d": 0.0,
            "maximum_no_target_false_alternate_rate": 0.02,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21C_CONTRACT): sha256(V21C_CONTRACT),
            str(V21D_CONTRACT): sha256(V21D_CONTRACT),
            str(V21D_DEVELOPMENT): sha256(V21D_DEVELOPMENT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _configs(contract: dict) -> list[tuple[str, SolverConfig]]:
    base = contract["v21d_control"]
    grid = contract["pair_grid"]
    output = []
    for weight, minimum, z_score in product(
        grid["pair_geometry_weight"], grid["minimum_compatible_pairs"], grid["maximum_pair_z"]
    ):
        values = dict(base)
        values.update(
            {
                "use_pair_geometry": True,
                "expected_insert_mean": grid["expected_insert_mean"],
                "insert_sd": grid["insert_sd"],
                "read_length": grid["read_length"],
                "minimum_pair_kmers": grid["minimum_pair_kmers"],
                "maximum_pair_z": z_score,
                "pair_geometry_weight": weight,
                "minimum_compatible_pairs": minimum,
            }
        )
        name = f"pair_w{weight:.1f}_m{minimum}_z{z_score:.1f}"
        output.append((name, SolverConfig(**values)))
    return output


def _broken_links(pairs: list[PairObservation]) -> list[PairObservation]:
    if len(pairs) < 2:
        return pairs[:]
    shift = max(1, len(pairs) // 2)
    seconds = [(row.r2, row.q2) for row in pairs]
    return [
        PairObservation(row.pair_id, row.r1, seconds[(index + shift) % len(pairs)][0], row.q1, seconds[(index + shift) % len(pairs)][1])
        for index, row in enumerate(pairs)
    ]


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def run_development() -> dict:
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21e contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21c = json.loads(V21C_CONTRACT.read_text())
    cells = list(_cells(v21c, v21b))
    rows = []
    configurations = [("v21d_control", SolverConfig(**contract["v21d_control"]), "correct")]
    for config_id, config in _configs(contract):
        configurations.extend(((config_id, config, "correct"), (config_id, config, "broken")))
    for config_id, config, arm in configurations:
        for cell in cells:
            pairs = cell["pairs"] if arm == "correct" else _broken_links(cell["pairs"])
            started = time.perf_counter()
            result = reconstruct_secondary_path(pairs, cell["entrance"], cell["exit"], config)
            sequence = result.get("sequence")
            rows.append(
                {
                    "accession": cell["accession"],
                    "locus_id": cell["locus_id"],
                    "context": cell["context"],
                    "sample_type": cell["sample_type"],
                    "technical_seed": cell["technical_seed"],
                    "config_id": f"{config_id}:{arm}",
                    "arm": arm,
                    "all_truth_edges_observed": cell["observability"]["all_truth_edges_observed"],
                    "truth_edge_observable_fraction": cell["observability"]["truth_edge_observable_fraction"],
                    "reported": sequence is not None,
                    "exact": sequence == cell["truth_path"] and cell["sample_type"] == "two_strain",
                    "result": result,
                    "elapsed_seconds": time.perf_counter() - started,
                }
            )
    control = _summarize(rows, "v21d_control:correct")
    comparisons = []
    for config_id, _ in _configs(contract):
        correct = _summarize(rows, f"{config_id}:correct")
        broken = _summarize(rows, f"{config_id}:broken")
        comparisons.append(
            {
                "config_id": config_id,
                "correct": correct,
                "broken": broken,
                "pairing_exact_gain": correct["complete_exact_rate"] - broken["complete_exact_rate"],
            }
        )
    selected = max(
        comparisons,
        key=lambda row: (
            row["pairing_exact_gain"],
            row["correct"]["complete_exact_rate"],
            -row["correct"]["no_target_false_alternate_rate"],
            int("_m1_" in row["config_id"]),
            -float(row["config_id"].split("_z")[1]),
            -float(row["config_id"].split("_w")[1].split("_")[0]),
        ),
    )
    peak = _peak_rss_gib()
    gates = {
        "strict_positive_pairing_gain": selected["pairing_exact_gain"] > 0,
        "correct_exact_not_worse": selected["correct"]["complete_exact_rate"] >= control["complete_exact_rate"],
        "no_target_false_alternate": selected["correct"]["no_target_false_alternate_rate"]
        <= contract["gates"]["maximum_no_target_false_alternate_rate"],
        "peak_rss": peak <= contract["gates"]["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"],
        "contract_sha256": sha256(CONTRACT),
        "development_only": True,
        "reserved_heldout_opened": False,
        "rows": rows,
        "control": control,
        "comparisons": comparisons,
        "selected": selected,
        "peak_rss_gib": peak,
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
