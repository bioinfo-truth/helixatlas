"""Freeze and run V21d quality-aware development selection."""

from __future__ import annotations

import argparse
import json
import resource
import time
from dataclasses import asdict
from itertools import product
from pathlib import Path

from helixatlas_path import SolverConfig, reconstruct_secondary_path
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _cells, _summarize


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/21"
PREREG = Path("docs/kmer-sphere-v21d-quality-likelihood-preregistration.md")
V21B_CONTRACT = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21C_CONTRACT = Path("results/kmer_sphere_v21c_repeat_remediation_contract.json")
V21C_DEVELOPMENT = Path("results/kmer_sphere_v21c_repeat_remediation_development.json")
CONTRACT = Path("results/kmer_sphere_v21d_quality_likelihood_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21d_quality_likelihood_development.json")
CONTRACT_SHA256 = "52daa4de185e31466b1eb4182f56d34d9484cd749adc90c10a1d27fe6ee34629"


def _control_config() -> SolverConfig:
    return SolverConfig(
        beam_width=64,
        maximum_path_edges=220,
        maximum_node_visits=6,
        maximum_edge_visits=5,
        maximum_repeat_edges=40,
        repeat_copy_penalty_weight=3.0,
    )


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21c = json.loads(V21C_DEVELOPMENT.read_text())
    if sha256(V21B_CONTRACT) != "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477":
        raise RuntimeError("V21b contract drift")
    if sha256(V21C_CONTRACT) != "923e1c2d8d593a916043994f44bf8755a3cfa564b9e0389c2daaa8b98b97c949":
        raise RuntimeError("V21c contract drift")
    if v21c["selected"]["config_id"] != "repeat_b64_r40_w3.0" or not v21c["passed"]:
        raise RuntimeError("V21c selection drift")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21d_quality_likelihood",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "screening_slice": json.loads(V21C_CONTRACT.read_text())["screening_slice"],
        "v21c_control": asdict(_control_config()),
        "quality_grid": {
            "minimum_fragments": [2, 3],
            "quality_score_weight": [0.02, 0.05],
            "minimum_quality_log_odds": [0.0, 2.0],
            "quality_multiple_testing_penalty": 1.0,
            "missing_quality_phred": 20,
        },
        "selection_order": [
            "minimize no-target false alternate rate",
            "maximize fully-observable exact recovery",
            "maximize fully-observable repeat exact recovery",
            "prefer more independent fragments, higher log-odds threshold, and lower score weight",
        ],
        "gates": {
            "maximum_no_target_false_alternate_rate": 0.02,
            "minimum_complete_exact_delta": 0.0,
            "minimum_repeat_exact_delta": 0.0,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21C_CONTRACT): sha256(V21C_CONTRACT),
            str(V21C_DEVELOPMENT): sha256(V21C_DEVELOPMENT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _configs(contract: dict) -> list[tuple[str, SolverConfig]]:
    control = SolverConfig(**contract["v21c_control"])
    output = [("v21c_control", control)]
    grid = contract["quality_grid"]
    for fragments, weight, threshold in product(
        grid["minimum_fragments"], grid["quality_score_weight"], grid["minimum_quality_log_odds"]
    ):
        values = asdict(control)
        values.update(
            {
                "minimum_fragments": fragments,
                "use_base_qualities": True,
                "quality_score_weight": weight,
                "minimum_quality_log_odds": threshold,
                "quality_multiple_testing_penalty": grid["quality_multiple_testing_penalty"],
                "missing_quality_phred": grid["missing_quality_phred"],
            }
        )
        name = f"quality_f{fragments}_w{weight:.2f}_q{threshold:.1f}"
        output.append((name, SolverConfig(**values)))
    return output


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def run_development() -> dict:
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21d contract changed")
    contract = json.loads(CONTRACT.read_text())
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21c_contract = json.loads(V21C_CONTRACT.read_text())
    cells = list(_cells(v21c_contract, v21b))
    rows = []
    for config_id, config in _configs(contract):
        for cell in cells:
            started = time.perf_counter()
            result = reconstruct_secondary_path(cell["pairs"], cell["entrance"], cell["exit"], config)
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
                    "elapsed_seconds": time.perf_counter() - started,
                }
            )
    summaries = [_summarize(rows, config_id) for config_id, _ in _configs(contract)]
    control = next(row for row in summaries if row["config_id"] == "v21c_control")
    selected = min(
        [row for row in summaries if row["config_id"] != "v21c_control"],
        key=lambda row: (
            row["no_target_false_alternate_rate"],
            -row["complete_exact_rate"],
            -row["repeat_exact_rate"],
            -int(row["config_id"].split("_f")[1].split("_")[0]),
            -float(row["config_id"].split("_q")[1]),
            float(row["config_id"].split("_w")[1].split("_")[0]),
        ),
    )
    peak = _peak_rss_gib()
    gates = {
        "no_target_false_alternate": selected["no_target_false_alternate_rate"]
        <= contract["gates"]["maximum_no_target_false_alternate_rate"],
        "complete_exact_not_worse": selected["complete_exact_rate"] >= control["complete_exact_rate"],
        "repeat_exact_not_worse": selected["repeat_exact_rate"] >= control["repeat_exact_rate"],
        "peak_rss": peak <= contract["gates"]["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"],
        "contract_sha256": sha256(CONTRACT),
        "development_only": True,
        "reserved_heldout_opened": False,
        "rows": rows,
        "summaries": summaries,
        "control": control,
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
