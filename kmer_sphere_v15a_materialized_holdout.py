"""V15a materialized gzip FASTQ audit of V14 genome holdouts."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import time
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kmer_sphere_v6_identity_audit import _write_json, file_sha256
from kmer_sphere_v7_neighborhood_audit import TARGETS, _peak_rss_gb
from kmer_sphere_v8_read_validation import BACKGROUND_ACCESSION, READ_LENGTH, _marker_index
from kmer_sphere_v9_fastq_audit import _iter_fastq_pairs, _materialize_library, scan_pairs


SEED = 20260806
V7_PANEL_PATH = Path("results/kmer_sphere_v7_neighborhood_panel.json")
V14_CONTRACT_PATH = Path("results/kmer_sphere_v14_genome_holdout_contract.json")
V14_SIGNATURES_PATH = Path("results/kmer_sphere_v14_genome_holdout_signatures.json.gz")
V14_RESULT_PATH = Path("results/kmer_sphere_v14_genome_holdout_validation.json")
V8B_SELECTION_PATH = Path("results/kmer_sphere_v8b_selection.json")
CONTRACT_PATH = Path("results/kmer_sphere_v15a_materialized_holdout_contract.json")
RESULT_PATH = Path("results/kmer_sphere_v15a_materialized_holdout_validation.json")
FIGURE_PATH = Path("results/kmer_sphere_v15a_materialized_holdout_summary.png")
RESOURCE_AUDIT_PATH = Path("results/kmer_sphere_v15a_materialized_resource_audit.json")
DATA_DIR = Path("data/v15a")
PREREGISTRATION = "docs/kmer-sphere-v15a-materialized-holdout-preregistration.md"

HDE04_HOLDOUTS = (
    "GCF_002224675.1",  # Indica: typical cross-submitter member
    "GCF_026095235.1",  # F3-48: hardest V14 clean 0.25x member
    "GCF_054890165.1",  # Ncuspy 516: close genomic neighbor
    "GCF_902399905.1",  # BgG5_1: distinct submitter/distance stratum
)
HDE06_HOLDOUTS = (
    "GCF_016803185.1",
    "GCF_016803255.1",
    "GCF_019127575.1",
    "GCF_051861805.1",
)
STRICT_NEGATIVE_HOLDOUTS = (
    "GCF_003459305.1",
    "GCF_003463005.1",
    "GCF_003467935.1",
    "GCF_009494395.1",
)
DEPTHS = (0.0, 0.1, 0.25, 0.5)
CONTEXTS = ("outside_background", "opposite_neighborhood_10x")
TECHNICAL_SEEDS = 2
ERROR_RATE = 0.002
TOTAL_BACKGROUND_COVERAGE = 10.0
MIN_ROBUST_CONCORDANCE = 0.90
MIN_GENOME_SENSITIVITY = 0.75
MAX_RSS_GB = 16.0


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--refresh-contract", action="store_true")
    parser.add_argument("--contract", type=Path, default=CONTRACT_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR)
    parser.add_argument("--shard-count", type=int, default=1)
    parser.add_argument("--shard-index", type=int)
    parser.add_argument("--combine-shards", action="store_true")
    parser.add_argument("--audit-existing-fastq", action="store_true")
    return parser.parse_args()


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def _read_json_gz(path: Path) -> dict:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def _component(accession: str, coverage: float, genome_sizes: dict[str, int]) -> dict:
    return {
        "accession": accession,
        "coverage": coverage,
        "weight": coverage * genome_sizes[accession],
    }


def _v14_target_reference(
    result: dict,
    accession: str,
    label: str,
    context: str,
    depth: float,
) -> dict:
    rows = [
        row
        for row in result["libraries"]
        if row["category"] == "positive_holdout"
        and row["test_accession"] == accession
        and row["truth_label"] == label
        and row["context"] == context
        and float(row["target_depth"]) == depth
    ]
    if len(rows) != 3:
        raise RuntimeError(f"Expected three V14 rows for {accession}/{context}/{depth}")
    calls = sum(label in row["calls"] for row in rows)
    classification = "boundary"
    if calls == 3:
        classification = "robust_call"
    elif calls == 0:
        classification = "robust_abstain"
    return {
        "target_calls": calls,
        "technical_seeds": 3,
        "seed_sensitivity": calls / 3,
        "classification": classification,
    }


def _fold_index(v14_contract: dict) -> dict[str, dict]:
    return {row["test_accession"]: row for row in v14_contract["folds"]}


def _library_design(v7: dict, v14_contract: dict, v14_result: dict) -> list[dict]:
    rows_by_accession = {row["accession"]: row for row in v7["assemblies"]}
    genome_sizes = {
        accession: int(row.get("observed_genome_bp") or row["genome_size"])
        for accession, row in rows_by_accession.items()
    }
    folds = _fold_index(v14_contract)
    target_by_label = {label: accession for accession, label in TARGETS.items()}
    libraries = []

    positives = [(accession, "HDE04") for accession in HDE04_HOLDOUTS]
    positives += [(accession, "HDE06") for accession in HDE06_HOLDOUTS]
    for accession, label in positives:
        fold = folds[accession]
        if fold["truth_label"] != label or fold["category"] != "positive_holdout":
            raise RuntimeError(f"V14 fold mismatch for {accession}")
        opposite = "HDE06" if label == "HDE04" else "HDE04"
        for depth in DEPTHS:
            reference = {
                context: _v14_target_reference(
                    v14_result, accession, label, context, depth
                )
                for context in CONTEXTS
            }
            for context in CONTEXTS:
                for replicate in range(TECHNICAL_SEEDS):
                    components = []
                    if depth > 0:
                        components.append(_component(accession, depth, genome_sizes))
                    expected = [label] if depth > 0 else []
                    if context == "outside_background":
                        components.append(
                            _component(
                                BACKGROUND_ACCESSION,
                                TOTAL_BACKGROUND_COVERAGE - depth,
                                genome_sizes,
                            )
                        )
                    else:
                        components.append(
                            _component(
                                target_by_label[opposite],
                                TOTAL_BACKGROUND_COVERAGE,
                                genome_sizes,
                            )
                        )
                        expected.append(opposite)
                    pair_count = sum(
                        round(
                            component["coverage"]
                            * genome_sizes[component["accession"]]
                            / (2 * READ_LENGTH)
                        )
                        for component in components
                    )
                    library_id = (
                        f"{fold['fold_id']}__{context}__d{depth:g}__fq{replicate}"
                    )
                    libraries.append(
                        {
                            "library_id": library_id,
                            "fold_id": fold["fold_id"],
                            "category": "positive_holdout",
                            "test_accession": accession,
                            "truth_label": label,
                            "target_depth": depth,
                            "context": context,
                            "technical_replicate": replicate,
                            "seed": _stable_seed(f"library:{library_id}"),
                            "error_rate": ERROR_RATE,
                            "components": components,
                            "uniform_pairs": pair_count,
                            "expected_labels": sorted(expected),
                            "control": None,
                            "v14_target_reference": reference[context],
                        }
                    )

    for accession in STRICT_NEGATIVE_HOLDOUTS:
        fold = folds[accession]
        if fold["category"] != "strict_negative_holdout":
            raise RuntimeError(f"V14 negative fold mismatch for {accession}")
        for replicate in range(TECHNICAL_SEEDS):
            component = _component(accession, 10.0, genome_sizes)
            pair_count = round(10.0 * genome_sizes[accession] / (2 * READ_LENGTH))
            library_id = f"{fold['fold_id']}__strict_negative_10x__fq{replicate}"
            libraries.append(
                {
                    "library_id": library_id,
                    "fold_id": fold["fold_id"],
                    "category": "strict_negative_holdout",
                    "test_accession": accession,
                    "truth_label": None,
                    "target_depth": 0.0,
                    "context": "strict_negative_10x",
                    "technical_replicate": replicate,
                    "seed": _stable_seed(f"library:{library_id}"),
                    "error_rate": ERROR_RATE,
                    "components": [component],
                    "uniform_pairs": pair_count,
                    "expected_labels": [],
                    "control": None,
                    "v14_target_reference": None,
                }
            )
    libraries.sort(
        key=lambda row: (
            _stable_seed(f"run_order:{row['library_id']}"),
            row["library_id"],
        )
    )
    for run_order, row in enumerate(libraries):
        row["run_order"] = run_order
    return libraries


def prepare_contract(path: Path = CONTRACT_PATH, refresh: bool = False) -> dict:
    if path.exists() and not refresh:
        return json.loads(path.read_text())
    v7 = json.loads(V7_PANEL_PATH.read_text())
    v14_contract = json.loads(V14_CONTRACT_PATH.read_text())
    v14_result = json.loads(V14_RESULT_PATH.read_text())
    signatures = _read_json_gz(V14_SIGNATURES_PATH)
    selection = json.loads(V8B_SELECTION_PATH.read_text())
    caller = selection["selected_candidate"]
    if caller["candidate_id"] != "sparse_o8_t8_c050":
        raise RuntimeError("V15a requires the locked sparse_o8_t8_c050 caller")
    libraries = _library_design(v7, v14_contract, v14_result)
    selected_accessions = set(HDE04_HOLDOUTS + HDE06_HOLDOUTS + STRICT_NEGATIVE_HOLDOUTS)
    leakage_audit = []
    for fold in v14_contract["folds"]:
        if fold["test_accession"] not in selected_accessions:
            continue
        signature_fold = signatures["folds"][fold["fold_id"]]
        excluded = set(signature_fold["excluded_accessions"])
        leakage_audit.append(
            {
                "fold_id": fold["fold_id"],
                "test_accession": fold["test_accession"],
                "excluded_from_signature": fold["test_accession"] in excluded,
                "signature_excluded_accessions": sorted(excluded),
            }
        )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15a_materialized_genome_holdout",
        "status": "frozen_before_v15a_fastq_or_manifest_generation",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {
            "v7_panel_sha256": file_sha256(V7_PANEL_PATH),
            "v14_contract_sha256": file_sha256(V14_CONTRACT_PATH),
            "v14_signatures_sha256": file_sha256(V14_SIGNATURES_PATH),
            "v14_result_sha256": file_sha256(V14_RESULT_PATH),
            "v8b_selection_sha256": file_sha256(V8B_SELECTION_PATH),
        },
        "selection": {
            "HDE04_holdouts": list(HDE04_HOLDOUTS),
            "HDE06_holdouts": list(HDE06_HOLDOUTS),
            "strict_negative_holdouts": list(STRICT_NEGATIVE_HOLDOUTS),
            "selection_mode": "V14 outcome-stratified materialization sentinels; not fresh performance units",
        },
        "parameters": {
            "read_length": 150,
            "insert_length": 350,
            "error_rate": ERROR_RATE,
            "target_depths": list(DEPTHS),
            "contexts": list(CONTEXTS),
            "technical_seeds_per_cell": TECHNICAL_SEEDS,
            "strict_negative_coverage": 10.0,
            "minimum_robust_concordance": MIN_ROBUST_CONCORDANCE,
            "minimum_genome_sensitivity": MIN_GENOME_SENSITIVITY,
        },
        "caller": caller,
        "leakage_audit": leakage_audit,
        "libraries": libraries,
    }
    _write_json(path, payload)
    return payload


def _add_band_fractions(metrics: dict, signatures: dict) -> dict:
    output = json.loads(json.dumps(metrics))
    for label, values in output.items():
        callable_anchors = len(signatures[label])
        values["callable_anchors"] = callable_anchors
        values["occupied_anchor_fraction"] = (
            values["anchors_with_any_phased_fragment"] / callable_anchors
            if callable_anchors
            else 0.0
        )
        values["effective_band_fraction"] = (
            values["effective_anchor_count"] / callable_anchors
            if callable_anchors
            else 0.0
        )
    return output


def _materialize_one(
    design: dict,
    rows_by_accession: dict[str, dict],
    signatures: dict,
    caller: dict,
    data_dir: Path,
) -> dict:
    v8_like = {"signatures": signatures, "caller": caller}
    marker_index = _marker_index(v8_like)
    row = _materialize_library(
        design, rows_by_accession, v8_like, marker_index, data_dir
    )
    row["truth_target_metrics"] = _add_band_fractions(
        row["truth_target_metrics"], signatures
    )
    row["fastq_target_metrics"] = _add_band_fractions(
        row["fastq_target_metrics"], signatures
    )
    for key in ("r1", "r2", "manifest"):
        row["artifacts"][f"{key}_bytes"] = Path(row["artifacts"][key]).stat().st_size
    return row


def _genome_sensitivity(libraries: list[dict]) -> list[dict]:
    rows = []
    positives = [row for row in libraries if row["category"] == "positive_holdout"]
    for label in ("HDE04", "HDE06"):
        for context in CONTEXTS:
            for depth in DEPTHS:
                selected = [
                    row
                    for row in positives
                    if row["truth_label"] == label
                    and row["context"] == context
                    and float(row["target_depth"]) == depth
                ]
                by_genome: dict[str, list[dict]] = defaultdict(list)
                for row in selected:
                    by_genome[row["test_accession"]].append(row)
                genome_calls = sum(
                    len(values) == TECHNICAL_SEEDS
                    and all(label in row["fastq_calls"] for row in values)
                    for values in by_genome.values()
                )
                seed_calls = sum(label in row["fastq_calls"] for row in selected)
                v14_by_genome = {
                    row["test_accession"]: row["v14_target_reference"]
                    for row in selected
                }
                v14_calls = sum(
                    reference["target_calls"] for reference in v14_by_genome.values()
                )
                v14_seeds = 3 * len(v14_by_genome)
                rows.append(
                    {
                        "label": label,
                        "context": context,
                        "target_depth": depth,
                        "genome_calls_2_of_2": genome_calls,
                        "genomes": len(by_genome),
                        "genome_sensitivity": genome_calls / len(by_genome) if by_genome else 0.0,
                        "fastq_seed_calls": seed_calls,
                        "fastq_seeds": len(selected),
                        "fastq_seed_sensitivity": seed_calls / len(selected) if selected else 0.0,
                        "v14_seed_calls": v14_calls,
                        "v14_seeds": v14_seeds,
                        "v14_seed_sensitivity": v14_calls / v14_seeds if v14_seeds else 0.0,
                    }
                )
    return rows


def _band_comparison(libraries: list[dict], v14_result: dict) -> list[dict]:
    rows = []
    for label in ("HDE04", "HDE06"):
        accessions = set(HDE04_HOLDOUTS if label == "HDE04" else HDE06_HOLDOUTS)
        for context in CONTEXTS:
            for depth in DEPTHS:
                fastq = [
                    row["fastq_target_metrics"][label]["effective_band_fraction"]
                    for row in libraries
                    if row["category"] == "positive_holdout"
                    and row["truth_label"] == label
                    and row["context"] == context
                    and float(row["target_depth"]) == depth
                ]
                v14 = [
                    row["target_metrics"][label]["effective_band_fraction"]
                    for row in v14_result["libraries"]
                    if row["category"] == "positive_holdout"
                    and row["test_accession"] in accessions
                    and row["truth_label"] == label
                    and row["context"] == context
                    and float(row["target_depth"]) == depth
                ]
                rows.append(
                    {
                        "label": label,
                        "context": context,
                        "target_depth": depth,
                        "fastq_median_effective_band_fraction": float(np.median(fastq)),
                        "v14_median_effective_band_fraction": float(np.median(v14)),
                    }
                )
    return rows


def _summarize(contract: dict, libraries: list[dict], v14_result: dict) -> dict:
    robust = []
    for row in libraries:
        reference = row.get("v14_target_reference")
        if row["category"] != "positive_holdout" or not reference:
            continue
        classification = reference["classification"]
        if classification == "boundary":
            continue
        observed = row["truth_label"] in row["fastq_calls"]
        expected = classification == "robust_call"
        robust.append(observed == expected)
    sensitivity = _genome_sensitivity(libraries)
    strict_negative = [
        row for row in libraries if row["category"] == "strict_negative_holdout"
    ]
    strict_false_calls = sum(len(row["fastq_calls"]) for row in strict_negative)
    zero_target = [
        row
        for row in libraries
        if row["category"] == "positive_holdout" and row["target_depth"] == 0
    ]
    zero_target_calls = sum(
        row["truth_label"] in row["fastq_calls"] for row in zero_target
    )
    opposing = [
        row
        for row in libraries
        if row["category"] == "positive_holdout"
        and row["context"] == "opposite_neighborhood_10x"
    ]
    opposing_misses = 0
    for row in opposing:
        opposite = "HDE06" if row["truth_label"] == "HDE04" else "HDE04"
        opposing_misses += opposite not in row["fastq_calls"]
    gates = {
        "leakage_violations": {
            "value": sum(not row["excluded_from_signature"] for row in contract["leakage_audit"]),
            "threshold": 0,
        },
        "completed_libraries": {
            "value": len(libraries),
            "threshold": len(contract["libraries"]),
        },
        "pair_count_mismatches": {
            "value": sum(row["manifest_pairs"] != row["parsed_pairs"] for row in libraries),
            "threshold": 0,
        },
        "anchor_count_mismatches": {
            "value": sum(not row["anchor_counts_exact"] for row in libraries),
            "threshold": 0,
        },
        "metric_mismatches": {
            "value": sum(row["truth_target_metrics"] != row["fastq_target_metrics"] for row in libraries),
            "threshold": 0,
        },
        "call_mismatches": {
            "value": sum(row["truth_calls"] != row["fastq_calls"] for row in libraries),
            "threshold": 0,
        },
        "robust_v14_concordance": {
            "value": sum(robust) / len(robust) if robust else 0.0,
            "numerator": sum(robust),
            "denominator": len(robust),
            "threshold": MIN_ROBUST_CONCORDANCE,
        },
        "zero_target_calls": {"value": zero_target_calls, "threshold": 0},
        "opposite_reference_misses": {"value": opposing_misses, "threshold": 0},
        "strict_negative_false_calls": {"value": strict_false_calls, "threshold": 0},
        "missing_artifact_checksums": {
            "value": sum(
                any(not row["artifacts"].get(f"{key}_sha256") for key in ("r1", "r2", "manifest"))
                for row in libraries
            ),
            "threshold": 0,
        },
    }
    for label in ("HDE04", "HDE06"):
        for context in CONTEXTS:
            row = next(
                item
                for item in sensitivity
                if item["label"] == label
                and item["context"] == context
                and item["target_depth"] == 0.5
            )
            gates[f"{label}_{context}_0.5x_genome_sensitivity"] = {
                "value": row["genome_sensitivity"],
                "numerator": row["genome_calls_2_of_2"],
                "denominator": row["genomes"],
                "threshold": MIN_GENOME_SENSITIVITY,
            }
    for key, gate in gates.items():
        if key == "completed_libraries":
            gate["pass"] = gate["value"] == gate["threshold"]
        elif "sensitivity" in key or key == "robust_v14_concordance":
            gate["pass"] = gate["value"] >= gate["threshold"]
        else:
            gate["pass"] = gate["value"] == gate["threshold"]
    return {
        "gates": gates,
        "all_pass": all(gate["pass"] for gate in gates.values()),
        "sensitivity_cells": sensitivity,
        "band_comparison": _band_comparison(libraries, v14_result),
        "strict_negative_libraries": len(strict_negative),
        "strict_negative_false_calls": strict_false_calls,
        "zero_target_libraries": len(zero_target),
        "zero_target_calls": zero_target_calls,
    }


def _plot(payload: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    colors = {"HDE04": "#2878b5", "HDE06": "#c45230"}
    markers = {"outside_background": "o", "opposite_neighborhood_10x": "s"}
    sensitivity = payload["summary"]["sensitivity_cells"]
    for label in ("HDE04", "HDE06"):
        for context in CONTEXTS:
            rows = [
                row
                for row in sensitivity
                if row["label"] == label and row["context"] == context
            ]
            axes[0].scatter(
                [row["v14_seed_sensitivity"] for row in rows],
                [row["fastq_seed_sensitivity"] for row in rows],
                color=colors[label],
                marker=markers[context],
                s=55,
                label=f"{label} / {context.replace('_', ' ')}",
            )
    axes[0].plot([0, 1], [0, 1], "--", color="#555555", linewidth=1)
    axes[0].set(xlabel="V14 thinned seed sensitivity", ylabel="V15a FASTQ seed sensitivity",
                title="Selected-cell transport")
    axes[0].legend(frameon=False, fontsize=7)

    for label in ("HDE04", "HDE06"):
        rows = [
            row for row in sensitivity
            if row["label"] == label and row["context"] == "outside_background"
        ]
        axes[1].plot(
            [row["target_depth"] for row in rows],
            [row["fastq_seed_sensitivity"] for row in rows],
            marker="o", color=colors[label], label=label,
        )
    axes[1].axhline(MIN_GENOME_SENSITIVITY, linestyle=":", color="#777777")
    axes[1].set(xlabel="held-out target coverage (x)", ylabel="FASTQ seed sensitivity",
                ylim=(-0.03, 1.03), title="Materialized holdout calls")
    axes[1].legend(frameon=False)

    gates = payload["summary"]["gates"]
    labels = ["pair", "anchor", "metric", "call", "strict negative"]
    values = [
        gates["pair_count_mismatches"]["value"],
        gates["anchor_count_mismatches"]["value"],
        gates["metric_mismatches"]["value"],
        gates["call_mismatches"]["value"],
        gates["strict_negative_false_calls"]["value"],
    ]
    axes[2].bar(labels, values, color=["#6a9bd4", "#70ad47", "#8064a2", "#ed7d31", "#c45230"])
    axes[2].tick_params(axis="x", rotation=25)
    axes[2].set(ylabel="library/count disagreements", title="Frozen equivalence gates",
                ylim=(0, max(1, max(values) + 1)))
    for index, value in enumerate(values):
        axes[2].text(index, value + 0.02, str(value), ha="center")
    figure.suptitle("V15a materialized FASTQ genome-holdout audit")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def run(
    contract_path: Path = CONTRACT_PATH,
    outdir: Path = Path("results"),
    data_dir: Path = DATA_DIR,
) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    if contract["status"] != "frozen_before_v15a_fastq_or_manifest_generation":
        raise RuntimeError("V15a contract is not frozen")
    source_paths = {
        "v7_panel_sha256": V7_PANEL_PATH,
        "v14_contract_sha256": V14_CONTRACT_PATH,
        "v14_signatures_sha256": V14_SIGNATURES_PATH,
        "v14_result_sha256": V14_RESULT_PATH,
        "v8b_selection_sha256": V8B_SELECTION_PATH,
    }
    for key, source in source_paths.items():
        if contract["source_artifacts"][key] != file_sha256(source):
            raise RuntimeError(f"Frozen source changed: {source}")
    v7 = json.loads(V7_PANEL_PATH.read_text())
    rows_by_accession = {row["accession"]: row for row in v7["assemblies"]}
    signatures_payload = _read_json_gz(V14_SIGNATURES_PATH)
    libraries = []
    for index, design in enumerate(sorted(contract["libraries"], key=lambda row: row["run_order"]), start=1):
        signatures = signatures_payload["folds"][design["fold_id"]]["signatures"]
        libraries.append(
            _materialize_one(
                design, rows_by_accession, signatures, contract["caller"], data_dir
            )
        )
        print(f"[V15a library {index:03d}/{len(contract['libraries'])}] {design['library_id']}", flush=True)
    v14_result = json.loads(V14_RESULT_PATH.read_text())
    summary = _summarize(contract, libraries, v14_result)
    peak_rss = _peak_rss_gb()
    summary["gates"]["peak_rss_gb"] = {
        "value": peak_rss,
        "threshold": MAX_RSS_GB,
        "pass": peak_rss < MAX_RSS_GB,
    }
    summary["all_pass"] = all(gate["pass"] for gate in summary["gates"].values())
    total_pairs = sum(row["parsed_pairs"] for row in libraries)
    total_bytes = sum(
        row["artifacts"][f"{key}_bytes"]
        for row in libraries
        for key in ("r1", "r2", "manifest")
    )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15a_materialized_genome_holdout",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "contract_sha256": file_sha256(contract_path),
        "caller": contract["caller"],
        "summary": summary,
        "advance_to_flank_aware_v15b": summary["all_pass"],
        "libraries": libraries,
        "resource": {
            "elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": peak_rss,
            "materialized_pairs": total_pairs,
            "materialized_artifact_bytes": total_bytes,
        },
        "limitations": [
            "V15a sentinels were selected using V14 outcomes and are an implementation audit, not fresh biological validation.",
            "Labels identify V7 neighborhoods, not terminal HDE04/HDE06 strains.",
            "Uniform fixed-insert simulation omits empirical quality decay, indels, GC/library bias and insert-size dispersion.",
            "FASTQ and manifest files are checksum-recorded but ignored from Git because they are rebuildable.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    _write_json(outdir / RESULT_PATH.name, payload)
    _plot(payload, outdir / FIGURE_PATH.name)
    print(json.dumps({
        "libraries": len(libraries),
        "materialized_pairs": total_pairs,
        "all_pass": summary["all_pass"],
        "elapsed_seconds": payload["resource"]["elapsed_seconds"],
    }, indent=2))
    return payload


def run_shard(
    contract_path: Path,
    data_dir: Path,
    shard_count: int,
    shard_index: int,
) -> dict:
    if shard_count < 2 or not 0 <= shard_index < shard_count:
        raise ValueError("Shard index must be within a shard count of at least two")
    contract = json.loads(contract_path.read_text())
    if contract["status"] != "frozen_before_v15a_fastq_or_manifest_generation":
        raise RuntimeError("V15a contract is not frozen")
    if contract["source_artifacts"]["v14_signatures_sha256"] != file_sha256(V14_SIGNATURES_PATH):
        raise RuntimeError("V14 signatures changed after the V15a freeze")
    v7 = json.loads(V7_PANEL_PATH.read_text())
    rows_by_accession = {row["accession"]: row for row in v7["assemblies"]}
    signatures_payload = _read_json_gz(V14_SIGNATURES_PATH)
    designs = [
        row
        for row in contract["libraries"]
        if row["run_order"] % shard_count == shard_index
    ]
    designs.sort(key=lambda row: row["run_order"])
    libraries = []
    for index, design in enumerate(designs, start=1):
        signatures = signatures_payload["folds"][design["fold_id"]]["signatures"]
        libraries.append(
            _materialize_one(
                design, rows_by_accession, signatures, contract["caller"], data_dir
            )
        )
        print(
            f"[V15a shard {shard_index + 1}/{shard_count} "
            f"library {index:02d}/{len(designs)}] {design['library_id']}",
            flush=True,
        )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15a_materialization_shard",
        "status": "complete",
        "contract_sha256": file_sha256(contract_path),
        "shard_count": shard_count,
        "shard_index": shard_index,
        "libraries": libraries,
    }
    data_dir.mkdir(parents=True, exist_ok=True)
    path = data_dir / f"v15a_shard_{shard_index}_of_{shard_count}.json"
    _write_json(path, payload)
    print(json.dumps({"shard": shard_index, "libraries": len(libraries), "path": str(path)}))
    return payload


def combine_shards(
    contract_path: Path,
    outdir: Path,
    data_dir: Path,
    shard_count: int,
) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    libraries = []
    for shard_index in range(shard_count):
        path = data_dir / f"v15a_shard_{shard_index}_of_{shard_count}.json"
        shard = json.loads(path.read_text())
        if shard["contract_sha256"] != file_sha256(contract_path):
            raise RuntimeError(f"Shard does not match frozen contract: {path}")
        if shard["shard_count"] != shard_count or shard["shard_index"] != shard_index:
            raise RuntimeError(f"Shard identity mismatch: {path}")
        libraries.extend(shard["libraries"])
    libraries.sort(key=lambda row: row["run_order"])
    ids = [row["library_id"] for row in libraries]
    if len(ids) != len(contract["libraries"]) or len(set(ids)) != len(ids):
        raise RuntimeError("Shards do not contain every frozen library exactly once")
    if ids != [row["library_id"] for row in sorted(contract["libraries"], key=lambda row: row["run_order"])]:
        raise RuntimeError("Combined shard order differs from the frozen schedule")
    v14_result = json.loads(V14_RESULT_PATH.read_text())
    summary = _summarize(contract, libraries, v14_result)
    resource_audit = json.loads((outdir / RESOURCE_AUDIT_PATH.name).read_text())
    if resource_audit["contract_sha256"] != file_sha256(contract_path):
        raise RuntimeError("Resource audit does not match the frozen contract")
    if not resource_audit["all_counts_exact"]:
        raise RuntimeError("Existing-FASTQ resource audit changed frozen counts")
    peak_rss = float(resource_audit["resource"]["peak_rss_gb"])
    summary["gates"]["resource_audit_count_mismatches"] = {
        "value": resource_audit["count_mismatches"],
        "threshold": 0,
        "pass": resource_audit["count_mismatches"] == 0,
    }
    summary["gates"]["peak_rss_gb"] = {
        "value": peak_rss,
        "threshold": MAX_RSS_GB,
        "pass": peak_rss < MAX_RSS_GB,
    }
    summary["all_pass"] = all(gate["pass"] for gate in summary["gates"].values())
    total_pairs = sum(row["parsed_pairs"] for row in libraries)
    total_bytes = sum(
        row["artifacts"][f"{key}_bytes"]
        for row in libraries
        for key in ("r1", "r2", "manifest")
    )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15a_materialized_genome_holdout",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "contract_sha256": file_sha256(contract_path),
        "caller": contract["caller"],
        "execution": {"mode": "interleaved_parallel_shards", "shards": shard_count},
        "resource_audit": {
            "path": str(outdir / RESOURCE_AUDIT_PATH.name),
            "sha256": file_sha256(outdir / RESOURCE_AUDIT_PATH.name),
        },
        "summary": summary,
        "advance_to_flank_aware_v15b": summary["all_pass"],
        "libraries": libraries,
        "resource": {
            "combine_elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": peak_rss,
            "materialized_pairs": total_pairs,
            "materialized_artifact_bytes": total_bytes,
        },
        "limitations": [
            "V15a sentinels were selected using V14 outcomes and are an implementation audit, not fresh biological validation.",
            "Labels identify V7 neighborhoods, not terminal HDE04/HDE06 strains.",
            "Uniform fixed-insert simulation omits empirical quality decay, indels, GC/library bias and insert-size dispersion.",
            "FASTQ and manifest files are checksum-recorded but ignored from Git because they are rebuildable.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    _write_json(outdir / RESULT_PATH.name, payload)
    _plot(payload, outdir / FIGURE_PATH.name)
    print(json.dumps({
        "libraries": len(libraries),
        "materialized_pairs": total_pairs,
        "all_pass": summary["all_pass"],
        "shards": shard_count,
    }, indent=2))
    return payload


def audit_existing_fastq(
    contract_path: Path,
    outdir: Path,
    data_dir: Path,
) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    result = json.loads((outdir / RESULT_PATH.name).read_text())
    signatures_payload = _read_json_gz(V14_SIGNATURES_PATH)
    index_cache = {}
    comparisons = []
    for index, row in enumerate(sorted(result["libraries"], key=lambda item: item["run_order"]), start=1):
        fold_id = row["fold_id"]
        if fold_id not in index_cache:
            signatures = signatures_payload["folds"][fold_id]["signatures"]
            index_cache[fold_id] = _marker_index({"signatures": signatures})
        marker_codes, marker_anchor, marker_island, anchor_keys = index_cache[fold_id]
        observed = np.zeros(len(anchor_keys), dtype=np.int64)
        parsed_pairs = 0
        for pairs in _iter_fastq_pairs(
            Path(row["artifacts"]["r1"]), Path(row["artifacts"]["r2"])
        ):
            observed += scan_pairs(
                pairs, marker_codes, marker_anchor, marker_island, len(anchor_keys)
            )
            parsed_pairs += len(pairs)
        expected = np.asarray(row["fastq_anchor_counts"], dtype=np.int64)
        comparisons.append(
            {
                "library_id": row["library_id"],
                "parsed_pairs": parsed_pairs,
                "expected_pairs": row["parsed_pairs"],
                "pair_count_exact": parsed_pairs == row["parsed_pairs"],
                "anchor_counts_exact": bool(np.array_equal(observed, expected)),
                "differing_anchor_counts": int(np.count_nonzero(observed != expected)),
            }
        )
        if index % 16 == 0 or index == len(result["libraries"]):
            print(f"[V15a resource audit {index:03d}/{len(result['libraries'])}]", flush=True)
    mismatches = sum(
        not row["pair_count_exact"] or not row["anchor_counts_exact"]
        for row in comparisons
    )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15a_existing_fastq_resource_audit",
        "status": "complete",
        "contract_sha256": file_sha256(contract_path),
        "source_result_sha256": file_sha256(outdir / RESULT_PATH.name),
        "libraries": len(comparisons),
        "count_mismatches": mismatches,
        "all_counts_exact": mismatches == 0,
        "comparisons": comparisons,
        "resource": {
            "elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": _peak_rss_gb(),
        },
    }
    _write_json(outdir / RESOURCE_AUDIT_PATH.name, payload)
    print(json.dumps({
        "libraries": len(comparisons),
        "all_counts_exact": payload["all_counts_exact"],
        "peak_rss_gb": payload["resource"]["peak_rss_gb"],
    }, indent=2))
    return payload


def main() -> None:
    args = parse_args()
    if args.prepare_contract:
        contract = prepare_contract(args.contract, refresh=args.refresh_contract)
        print(json.dumps({
            "contract": str(args.contract),
            "libraries": len(contract["libraries"]),
            "positive_genomes": len(HDE04_HOLDOUTS) + len(HDE06_HOLDOUTS),
            "strict_negative_genomes": len(STRICT_NEGATIVE_HOLDOUTS),
        }, indent=2))
    elif args.audit_existing_fastq:
        audit_existing_fastq(args.contract, args.outdir, args.data_dir)
    elif args.combine_shards:
        combine_shards(args.contract, args.outdir, args.data_dir, args.shard_count)
    elif args.shard_index is not None:
        run_shard(args.contract, args.data_dir, args.shard_count, args.shard_index)
    else:
        run(args.contract, args.outdir, args.data_dir)


if __name__ == "__main__":
    main()
