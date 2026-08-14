"""Freeze and run V21f2 ordered fragment traversal remediation."""

from __future__ import annotations

import argparse
import json
import resource
from dataclasses import asdict
from itertools import product
from pathlib import Path

from helixatlas_path import SolverConfig
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import _cells, _summarize
from kmer_sphere_v21e_pair_geometry import _broken_links
from kmer_sphere_v21f_joint_likelihood import _run_cell


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/32"
PREREG = Path("docs/kmer-sphere-v21f2-ordered-traversal-preregistration.md")
V21B_CONTRACT = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
V21C_CONTRACT = Path("results/kmer_sphere_v21c_repeat_remediation_contract.json")
V21F_CONTRACT = Path("results/kmer_sphere_v21f_joint_likelihood_contract.json")
V21F_DEVELOPMENT = Path("results/kmer_sphere_v21f_joint_likelihood_development.json")
CONTRACT = Path("results/kmer_sphere_v21f2_ordered_traversal_contract.json")
DEVELOPMENT = Path("results/kmer_sphere_v21f2_ordered_traversal_development.json")
CONTRACT_SHA256 = "68668731a097601a8276f2040c1762fac9d699022a328a4628342f0966505856"


def _base_config() -> SolverConfig:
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
        use_pair_geometry=True,
        expected_insert_mean=220,
        insert_sd=30,
        read_length=150,
        minimum_pair_kmers=3,
        maximum_pair_z=2.0,
        pair_geometry_weight=0.05,
        minimum_compatible_pairs=0,
        minimum_joint_log_odds=2.0,
    )


def prepare_contract() -> dict:
    v21b = json.loads(V21B_CONTRACT.read_text())
    v21f = json.loads(V21F_DEVELOPMENT.read_text())
    if sha256(V21B_CONTRACT) != "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477":
        raise RuntimeError("V21b contract drift")
    if sha256(V21F_CONTRACT) != "c9b71ecb3d991d5677b15703271b6d410efd7042f49096c4a75bd2f5783adf0d":
        raise RuntimeError("V21f contract drift")
    if v21f["passed"] or v21f["selected"]["correct"]["complete_exact_rate"] != 42 / 54:
        raise RuntimeError("V21f failure boundary drift")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21f2_ordered_traversal",
        "status": "frozen_before_development_outcomes",
        "issue": ISSUE,
        "authorized_development_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "development"
        ],
        "sealed_reserved_heldout_accessions": [
            row["accession"] for row in v21b["panel"] if row["split"] == "reserved_heldout"
        ],
        "screening_slice": json.loads(V21C_CONTRACT.read_text())["screening_slice"],
        "v21f_control": asdict(_base_config()),
        "grid": {
            "ordered_span_weight": [0.25, 0.5, 1.0, 2.0, 4.0],
            "repeat_copy_penalty_weight": [3.0, 6.0],
            "minimum_ordered_spanning_fragments": 0,
        },
        "gates": {
            "minimum_complete_exact_rate": 0.80,
            "minimum_nonrepeat_exact_rate": 1.0,
            "minimum_repeat_exact_rate": 0.25,
            "maximum_no_target_false_alternate_rate": 0.02,
            "strict_positive_pairing_gain": True,
            "maximum_peak_rss_gib": 2.0,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V21B_CONTRACT): sha256(V21B_CONTRACT),
            str(V21C_CONTRACT): sha256(V21C_CONTRACT),
            str(V21F_CONTRACT): sha256(V21F_CONTRACT),
            str(V21F_DEVELOPMENT): sha256(V21F_DEVELOPMENT),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _configs(contract: dict) -> list[tuple[str, SolverConfig]]:
    base = contract["v21f_control"]
    output = []
    for span, repeat in product(contract["grid"]["ordered_span_weight"], contract["grid"]["repeat_copy_penalty_weight"]):
        values = dict(base)
        values.update(
            ordered_span_weight=span,
            repeat_copy_penalty_weight=repeat,
            minimum_ordered_spanning_fragments=contract["grid"]["minimum_ordered_spanning_fragments"],
        )
        output.append((f"ordered_s{span:.2f}_r{repeat:.0f}", SolverConfig(**values)))
    return output


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def run_development() -> dict:
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21f2 contract changed")
    contract = json.loads(CONTRACT.read_text())
    cells = list(_cells(json.loads(V21C_CONTRACT.read_text()), json.loads(V21B_CONTRACT.read_text())))
    rows = []
    for config_id, config in _configs(contract):
        rows.extend(_run_cell(cell, config_id, config, "correct") for cell in cells)
    summaries = [_summarize(rows, f"{config_id}:correct") for config_id, _ in _configs(contract)]
    eligible = [
        row for row in summaries
        if row["no_target_false_alternate_rate"] <= contract["gates"]["maximum_no_target_false_alternate_rate"]
        and row["nonrepeat_exact_rate"] >= contract["gates"]["minimum_nonrepeat_exact_rate"]
    ]
    selected_summary = max(
        eligible or summaries,
        key=lambda row: (
            row["complete_exact_rate"], row["repeat_exact_rate"],
            -float(row["config_id"].split("_s")[1].split("_")[0]),
            -float(row["config_id"].split("_r")[1].split(":")[0]),
        ),
    )
    selected_id = selected_summary["config_id"].split(":")[0]
    config = dict(_configs(contract))[selected_id]
    rows.extend(_run_cell(cell, selected_id, config, "broken") for cell in cells)
    broken = _summarize(rows, f"{selected_id}:broken")
    gain = selected_summary["complete_exact_rate"] - broken["complete_exact_rate"]
    peak = _peak_rss_gib()
    gates = {
        "complete_exact": selected_summary["complete_exact_rate"] >= contract["gates"]["minimum_complete_exact_rate"],
        "nonrepeat_exact": selected_summary["nonrepeat_exact_rate"] >= contract["gates"]["minimum_nonrepeat_exact_rate"],
        "repeat_exact": selected_summary["repeat_exact_rate"] >= contract["gates"]["minimum_repeat_exact_rate"],
        "no_target_false_alternate": selected_summary["no_target_false_alternate_rate"] <= contract["gates"]["maximum_no_target_false_alternate_rate"],
        "strict_positive_pairing_gain": gain > 0,
        "peak_rss": peak <= contract["gates"]["maximum_peak_rss_gib"],
    }
    payload = {
        "experiment": contract["experiment"], "contract_sha256": sha256(CONTRACT),
        "development_only": True, "reserved_heldout_opened": False,
        "rows": rows, "summaries": summaries,
        "selected": {"config_id": selected_id, "config": asdict(config), "correct": selected_summary, "broken": broken, "pairing_exact_gain": gain},
        "peak_rss_gib": peak, "gates": gates, "passed": all(gates.values()),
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
    prepare_contract() if arguments.prepare_contract else run_development()


if __name__ == "__main__":
    main()
