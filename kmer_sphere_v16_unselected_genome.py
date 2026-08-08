"""V16 unselected complete-genome validation of flank continuity value."""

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
from kmer_sphere_v8b_aggregation import candidate_calls
from kmer_sphere_v9_fastq_audit import _iter_fastq_pairs
from kmer_sphere_v15a_materialized_holdout import _component, _materialize_one
from kmer_sphere_v15b_flank_continuity import (
    BASELINE_SENTINEL,
    V14_SIGNATURES_PATH,
    V15A_CONTRACT_PATH,
    V15A_RESULT_PATH,
    V7_PANEL_PATH,
    _calls,
    _flank_index,
    _metrics,
    branch_relaxed_call,
    build_markers as build_v15b_markers,
    rescue_call,
    scan_pairs_with_flanks,
)


SEED = 20260808
V14_CONTRACT_PATH = Path("results/kmer_sphere_v14_genome_holdout_contract.json")
V14_RESULT_PATH = Path("results/kmer_sphere_v14_genome_holdout_validation.json")
V15B_SELECTION_PATH = Path("results/kmer_sphere_v15b_selection.json")
CONTRACT_PATH = Path("results/kmer_sphere_v16_unselected_genome_contract.json")
MARKER_CONTRACT_PATH = Path("results/kmer_sphere_v16_flank_marker_contract.json")
MARKERS_PATH = Path("results/kmer_sphere_v16_flank_markers.json.gz")
RESULT_PATH = Path("results/kmer_sphere_v16_unselected_genome_validation.json")
FIGURE_PATH = Path("results/kmer_sphere_v16_unselected_genome_summary.png")
DATA_DIR = Path("data/v16")
PREREGISTRATION = "docs/kmer-sphere-v16-unselected-genome-preregistration.md"

HDE04_CONFIRMATORY = (
    "GCF_024329925.1",
    "GCF_027664145.1",
    "GCF_050314935.1",
    "GCF_052117545.1",
)
NEGATIVE_CONFIRMATORY = (
    "GCF_019127365.1",
    "GCF_019249755.2",
    "GCF_026015505.1",
    "GCF_036938395.1",
)
DEPTHS = (0.0, 0.1, 0.25, 0.5)
CONTEXTS = ("outside_background", "opposite_neighborhood_10x")
TECHNICAL_SEEDS = 2
ERROR_RATE = 0.002
TOTAL_BACKGROUND_COVERAGE = 10.0
MAX_RSS_GB = 16.0


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--refresh-contract", action="store_true")
    parser.add_argument("--build-markers", action="store_true")
    parser.add_argument("--contract", type=Path, default=CONTRACT_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR)
    parser.add_argument("--shard-count", type=int, default=1)
    parser.add_argument("--shard-index", type=int)
    parser.add_argument("--combine-shards", action="store_true")
    return parser.parse_args()


def _read_json_gz(path: Path) -> dict:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def _source_paths() -> dict[str, Path]:
    return {
        "v7_panel_sha256": V7_PANEL_PATH,
        "v14_contract_sha256": V14_CONTRACT_PATH,
        "v14_signatures_sha256": V14_SIGNATURES_PATH,
        "v14_result_sha256": V14_RESULT_PATH,
        "v15a_contract_sha256": V15A_CONTRACT_PATH,
        "v15a_result_sha256": V15A_RESULT_PATH,
        "v15b_selection_sha256": V15B_SELECTION_PATH,
    }


def _fold_index(v14: dict) -> dict[str, dict]:
    return {row["test_accession"]: row for row in v14["folds"]}


def _library_design(panel: dict, v14: dict) -> list[dict]:
    rows = {row["accession"]: row for row in panel["assemblies"]}
    sizes = {key: int(value.get("observed_genome_bp") or value["genome_size"]) for key, value in rows.items()}
    folds = _fold_index(v14)
    target_by_label = {label: accession for accession, label in TARGETS.items()}
    libraries = []
    for accession in HDE04_CONFIRMATORY:
        fold = folds[accession]
        if fold["category"] != "positive_holdout" or fold["truth_label"] != "HDE04":
            raise RuntimeError(f"Unexpected confirmatory positive fold: {accession}")
        for depth in DEPTHS:
            for context in CONTEXTS:
                for replicate in range(TECHNICAL_SEEDS):
                    components = []
                    expected = []
                    if depth > 0:
                        components.append(_component(accession, depth, sizes))
                        expected.append("HDE04")
                    if context == "outside_background":
                        components.append(_component(BACKGROUND_ACCESSION, TOTAL_BACKGROUND_COVERAGE - depth, sizes))
                    else:
                        components.append(_component(target_by_label["HDE06"], TOTAL_BACKGROUND_COVERAGE, sizes))
                        expected.append("HDE06")
                    library_id = f"{fold['fold_id']}__{context}__d{depth:g}__v16q{replicate}"
                    libraries.append(
                        {
                            "library_id": library_id,
                            "fold_id": fold["fold_id"],
                            "partition": "confirmatory_unseen_genome",
                            "category": "positive_holdout",
                            "test_accession": accession,
                            "truth_label": "HDE04",
                            "target_depth": depth,
                            "context": context,
                            "technical_replicate": replicate,
                            "seed": _stable_seed(f"library:{library_id}"),
                            "error_rate": ERROR_RATE,
                            "components": components,
                            "uniform_pairs": sum(round(item["coverage"] * sizes[item["accession"]] / (2 * READ_LENGTH)) for item in components),
                            "expected_labels": sorted(expected),
                            "control": None,
                            "v14_target_reference": None,
                        }
                    )
    for accession in NEGATIVE_CONFIRMATORY:
        fold = folds[accession]
        if fold["category"] != "strict_negative_holdout":
            raise RuntimeError(f"Unexpected confirmatory negative fold: {accession}")
        for replicate in range(TECHNICAL_SEEDS):
            component = _component(accession, 10.0, sizes)
            library_id = f"{fold['fold_id']}__strict_negative_10x__v16q{replicate}"
            libraries.append(
                {
                    "library_id": library_id,
                    "fold_id": fold["fold_id"],
                    "partition": "confirmatory_unseen_genome",
                    "category": "strict_negative_holdout",
                    "test_accession": accession,
                    "truth_label": None,
                    "target_depth": 0.0,
                    "context": "strict_negative_10x",
                    "technical_replicate": replicate,
                    "seed": _stable_seed(f"library:{library_id}"),
                    "error_rate": ERROR_RATE,
                    "components": [component],
                    "uniform_pairs": round(10.0 * sizes[accession] / (2 * READ_LENGTH)),
                    "expected_labels": [],
                    "control": None,
                    "v14_target_reference": None,
                }
            )
    libraries.sort(key=lambda row: (_stable_seed(f"run:{row['library_id']}"), row["library_id"]))
    for order, row in enumerate(libraries):
        row["run_order"] = order
    return libraries


def _write_marker_contract(libraries: list[dict]) -> dict:
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v16_training_only_flank_marker_build",
        "status": "frozen_before_v15b_flank_outcomes",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {
            "v7_panel_sha256": file_sha256(V7_PANEL_PATH),
            "v14_contract_sha256": file_sha256(V14_CONTRACT_PATH),
            "v14_signatures_sha256": file_sha256(V14_SIGNATURES_PATH),
            "v15a_contract_sha256": file_sha256(V15A_CONTRACT_PATH),
            "v15a_result_sha256": file_sha256(V15A_RESULT_PATH),
        },
        "libraries": [{"fold_id": row["fold_id"]} for row in libraries],
    }
    _write_json(MARKER_CONTRACT_PATH, payload)
    return payload


def prepare_contract(path: Path = CONTRACT_PATH, refresh: bool = False) -> dict:
    if path.exists() and not refresh:
        return json.loads(path.read_text())
    panel = json.loads(V7_PANEL_PATH.read_text())
    v14 = json.loads(V14_CONTRACT_PATH.read_text())
    signatures = _read_json_gz(V14_SIGNATURES_PATH)
    selection = json.loads(V15B_SELECTION_PATH.read_text())
    candidate = selection["selected_candidate"]
    if candidate["candidate_id"] != "flank_o6_t6_s2_u4":
        raise RuntimeError("V16 requires the frozen V15b flank candidate")
    libraries = _library_design(panel, v14)
    marker_contract = _write_marker_contract(libraries)
    panel_rows = {row["accession"]: row for row in panel["assemblies"]}
    accessions = list(HDE04_CONFIRMATORY + NEGATIVE_CONFIRMATORY)
    genome_panel = []
    leakage = []
    for accession in accessions:
        fold = _fold_index(v14)[accession]
        signature = signatures["folds"][fold["fold_id"]]
        row = panel_rows[accession]
        genome_panel.append(
            {
                "accession": accession,
                "category": fold["category"],
                "truth_label": fold["truth_label"],
                "fold_id": fold["fold_id"],
                "organism": row["organism"],
                "strain": row.get("strain"),
                "submitter": row["submitter"],
                "fasta_path": row["fasta_path"],
                "fasta_sha256": row["fasta_sha256"],
            }
        )
        leakage.append(
            {
                "accession": accession,
                "fold_id": fold["fold_id"],
                "excluded_from_signatures": accession in set(signature["excluded_accessions"]),
            }
        )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v16_unselected_natural_genome",
        "status": "frozen_before_v16_flank_markers_or_read_outcomes",
        "issue": "https://github.com/bioinfo-truth/helixatlas/issues/4",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {key: file_sha256(value) for key, value in _source_paths().items()},
        "marker_contract_sha256": file_sha256(MARKER_CONTRACT_PATH),
        "experimental_unit": "genome; context, depth and FASTQ seed are nested technical repeated measurements",
        "scope": {
            "confirmatory_labels": ["HDE04", "strict_negative"],
            "hde06_independent_genomes": 0,
            "production_promotion_authorized_by_v16_alone": False,
        },
        "parameters": {
            "read_length": 150,
            "insert_length": 350,
            "error_rate": ERROR_RATE,
            "depths": list(DEPTHS),
            "contexts": list(CONTEXTS),
            "technical_seeds": TECHNICAL_SEEDS,
            "strict_negative_coverage": 10.0,
        },
        "production_baseline": BASELINE_SENTINEL,
        "flank_candidate": candidate,
        "matched_branch_relaxation": {
            "minimum_occupied_anchors": 6,
            "minimum_total_phased_fragments": 6,
            "maximum_single_anchor_fraction": 0.5,
        },
        "promotion_gates": {
            "minimum_branch_false_calls_rejected_by_flank": 1,
            "maximum_flank_strict_negative_false_calls": 0,
            "maximum_flank_target_call_losses_at_0.25_0.5x": 0,
            "minimum_flank_half_x_genome_successes": 4,
        },
        "execution_gates": {
            "completed_libraries": 72,
            "branch_count_mismatches": 0,
            "fastq_pair_mismatches": 0,
            "leakage_violations": 0,
            "maximum_peak_rss_gb": MAX_RSS_GB,
        },
        "genome_panel": genome_panel,
        "leakage_audit": leakage,
        "libraries": libraries,
    }
    _write_json(path, payload)
    return payload


def _verify_contract(contract: dict) -> None:
    if contract["status"] != "frozen_before_v16_flank_markers_or_read_outcomes":
        raise RuntimeError("V16 contract is not frozen")
    for key, path in _source_paths().items():
        if contract["source_artifacts"][key] != file_sha256(path):
            raise RuntimeError(f"V16 frozen source changed: {path}")
    if contract["marker_contract_sha256"] != file_sha256(MARKER_CONTRACT_PATH):
        raise RuntimeError("V16 marker contract changed")
    for row in contract["genome_panel"]:
        if file_sha256(Path(row["fasta_path"])) != row["fasta_sha256"]:
            raise RuntimeError(f"V16 FASTA changed: {row['accession']}")


def build_markers() -> dict:
    contract = json.loads(CONTRACT_PATH.read_text())
    _verify_contract(contract)
    return build_v15b_markers(MARKER_CONTRACT_PATH, MARKERS_PATH)


def _scan_flanks(row: dict, branch_index: tuple, flank_index: tuple) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    counts = np.zeros(len(branch_index[3]), dtype=np.int64)
    left = np.zeros_like(counts)
    right = np.zeros_like(counts)
    parsed = 0
    for batch in _iter_fastq_pairs(Path(row["artifacts"]["r1"]), Path(row["artifacts"]["r2"])):
        bcounts, bleft, bright = scan_pairs_with_flanks(batch, branch_index, flank_index)
        counts += bcounts
        left += bleft
        right += bright
        parsed += len(batch)
    return counts, left, right, parsed


def _caller_calls(metrics: dict, contract: dict) -> dict[str, list[str]]:
    baseline = candidate_calls(metrics, contract["production_baseline"])
    branch = sorted(set(baseline) | {label for label, values in metrics.items() if branch_relaxed_call(values, contract["flank_candidate"])})
    _, flank = _calls(metrics, contract["production_baseline"], contract["flank_candidate"])
    return {"production": baseline, "branch_relaxed": branch, "flank_composite": flank}


def _summarize(contract: dict, libraries: list[dict], observed_peak_rss_gb: float | None = None) -> dict:
    callers = ("production", "branch_relaxed", "flank_composite")
    positives = [row for row in libraries if row["category"] == "positive_holdout"]
    negatives = [row for row in libraries if row["category"] == "strict_negative_holdout"]
    library_cells = []
    for depth in DEPTHS:
        chosen = [row for row in positives if float(row["target_depth"]) == depth]
        library_cells.append(
            {
                "target_depth": depth,
                "libraries": len(chosen),
                **{caller: sum(row["truth_label"] in row["calls"][caller] for row in chosen) for caller in callers},
            }
        )
    genome_cells = []
    for depth in DEPTHS:
        for accession in HDE04_CONFIRMATORY:
            chosen = [row for row in positives if row["test_accession"] == accession and float(row["target_depth"]) == depth]
            genome_cells.append(
                {
                    "accession": accession,
                    "target_depth": depth,
                    "technical_libraries": len(chosen),
                    **{caller: sum(row["truth_label"] in row["calls"][caller] for row in chosen) >= 3 for caller in callers},
                    **{f"{caller}_calls": sum(row["truth_label"] in row["calls"][caller] for row in chosen) for caller in callers},
                }
            )
    negative_calls = {
        caller: sum(len(row["calls"][caller]) for row in negatives)
        for caller in callers
    }
    branch_rejected = sum(
        label in row["calls"]["branch_relaxed"] and label not in row["calls"]["flank_composite"]
        for row in negatives for label in ("HDE04", "HDE06")
    )
    target_losses = sum(
        row["truth_label"] in row["calls"]["branch_relaxed"] and row["truth_label"] not in row["calls"]["flank_composite"]
        for row in positives if float(row["target_depth"]) in (0.25, 0.5)
    )
    half_successes = sum(
        row["flank_composite"] for row in genome_cells if float(row["target_depth"]) == 0.5
    )
    execution_values = {
        "completed_libraries": len(libraries),
        "branch_count_mismatches": sum(not row["branch_counts_exact"] for row in libraries),
        "fastq_pair_mismatches": sum(row["parsed_pairs"] != row["uniform_pairs"] for row in libraries),
        "leakage_violations": sum(not row["excluded_from_signatures"] for row in contract["leakage_audit"]),
    }
    execution_gates = {}
    for key, value in execution_values.items():
        threshold = contract["execution_gates"][key]
        execution_gates[key] = {"value": value, "threshold": threshold, "pass": value == threshold}
    peak = _peak_rss_gb() if observed_peak_rss_gb is None else observed_peak_rss_gb
    execution_gates["peak_rss_gb"] = {"value": peak, "threshold": MAX_RSS_GB, "pass": peak < MAX_RSS_GB}
    promotion_gates = {
        "branch_false_calls_rejected_by_flank": {"value": branch_rejected, "threshold": 1, "pass": branch_rejected >= 1},
        "flank_strict_negative_false_calls": {"value": negative_calls["flank_composite"], "threshold": 0, "pass": negative_calls["flank_composite"] == 0},
        "flank_target_call_losses_at_0.25_0.5x": {"value": target_losses, "threshold": 0, "pass": target_losses == 0},
        "flank_half_x_genome_successes": {"value": half_successes, "threshold": 4, "pass": half_successes == 4},
    }
    attribution = {
        "strict_negative_calls": negative_calls,
        "branch_false_calls_rejected_by_flank": branch_rejected,
        "target_call_losses_branch_to_flank_at_0.25_0.5x": target_losses,
        "target_rescues_over_production": {
            caller: sum(
                row["truth_label"] not in row["calls"]["production"] and row["truth_label"] in row["calls"][caller]
                for row in positives
            )
            for caller in ("branch_relaxed", "flank_composite")
        },
    }
    return {
        "execution_gates": execution_gates,
        "execution_complete": all(row["pass"] for row in execution_gates.values()),
        "promotion_gates": promotion_gates,
        "promotion_supported": all(row["pass"] for row in promotion_gates.values()),
        "library_cells": library_cells,
        "genome_cells": genome_cells,
        "attribution": attribution,
    }


def _plot(payload: dict, path: Path) -> None:
    cells = payload["summary"]["library_cells"]
    callers = ("production", "branch_relaxed", "flank_composite")
    colors = ("#4c78a8", "#ed7d31", "#4c956c")
    figure, axes = plt.subplots(1, 3, figsize=(15.2, 4.6))
    x = np.arange(len(cells))
    for index, (caller, color) in enumerate(zip(callers, colors)):
        axes[0].bar(x + (index - 1) * 0.24, [row[caller] for row in cells], 0.24, label=caller.replace("_", " "), color=color)
    axes[0].set_xticks(x, [f"{row['target_depth']:g}x" for row in cells])
    axes[0].set(ylabel="target calls / 16 libraries", title="Unselected HDE04 sensitivity")
    axes[0].legend(frameon=False, fontsize=8)
    negatives = payload["summary"]["attribution"]["strict_negative_calls"]
    axes[1].bar([value.replace("_", "\n") for value in callers], [negatives[value] for value in callers], color=colors)
    axes[1].set(ylabel="false label calls / 8 libraries", title="Strict-negative specificity")
    gates = payload["summary"]["promotion_gates"]
    labels = ["specificity\nwin", "zero flank\nfalse", "no target\nloss", "0.5x\n4/4 genomes"]
    passed = [row["pass"] for row in gates.values()]
    axes[2].bar(labels, [int(value) for value in passed], color=["#4c956c" if value else "#c45230" for value in passed])
    axes[2].set(ylim=(0, 1.15), yticks=[0, 1], yticklabels=["fail", "pass"], title="Frozen promotion gates")
    figure.suptitle("V16 unselected complete-genome flank audit")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def _finalize(
    contract_path: Path,
    contract: dict,
    libraries: list[dict],
    started: float,
    outdir: Path,
    shard_resources: list[dict] | None = None,
) -> dict:
    libraries.sort(key=lambda row: row["run_order"])
    if len(libraries) != len(contract["libraries"]) or len({row["library_id"] for row in libraries}) != len(libraries):
        raise RuntimeError("V16 finalization requires every frozen library exactly once")
    marker_resource = _read_json_gz(MARKERS_PATH)["resource"]
    shard_resources = shard_resources or []
    observed_peak = max(
        [_peak_rss_gb(), float(marker_resource["peak_rss_gb"])]
        + [float(row["peak_rss_gb"]) for row in shard_resources]
    )
    summary = _summarize(contract, libraries, observed_peak)
    elapsed = max((float(row["elapsed_seconds"]) for row in shard_resources), default=time.perf_counter() - started)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v16_unselected_natural_genome",
        "status": "complete",
        "issue": contract["issue"],
        "preregistration": PREREGISTRATION,
        "contract_sha256": file_sha256(contract_path),
        "marker_contract_sha256": file_sha256(MARKER_CONTRACT_PATH),
        "markers_sha256": file_sha256(MARKERS_PATH),
        "summary": summary,
        "libraries": libraries,
        "resource": {
            "parallel_elapsed_seconds": elapsed,
            "shard_elapsed_seconds": [float(row["elapsed_seconds"]) for row in shard_resources],
            "marker_elapsed_seconds": float(marker_resource["elapsed_seconds"]),
            "peak_rss_gb": observed_peak,
            "parsed_pairs": sum(row["parsed_pairs"] for row in libraries),
        },
        "decision": {
            "v16_execution_complete": summary["execution_complete"],
            "flank_incremental_value_confirmed": summary["promotion_supported"],
            "promote_production_caller": False,
            "retained_architecture": "sparse_o8_t8_c050",
            "reason": (
                "HDE04 promotion gates passed, but V16 cannot authorize production without independent HDE06 and wet-lab evidence."
                if summary["promotion_supported"]
                else "The flank and matched branch-only rules made identical target and negative calls, so no independent flank specificity benefit was demonstrated."
            ),
        },
        "limitations": [
            "The confirmatory catalog has four new HDE04 genomes but no new HDE06 neighborhood genome.",
            "Reads are uniform fixed-insert simulations from natural complete assemblies, not wet-lab libraries.",
            "Four positive and four negative genomes give limited precision for production error rates.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    _write_json(outdir / RESULT_PATH.name, payload)
    _plot(payload, outdir / FIGURE_PATH.name)
    print(json.dumps({"execution_complete": summary["execution_complete"], "promotion_supported": summary["promotion_supported"], "parsed_pairs": payload["resource"]["parsed_pairs"]}, indent=2))
    return payload


def run(
    contract_path: Path = CONTRACT_PATH,
    outdir: Path = Path("results"),
    data_dir: Path = DATA_DIR,
    shard_count: int = 1,
    shard_index: int | None = None,
    combine_shards: bool = False,
) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    _verify_contract(contract)
    markers = _read_json_gz(MARKERS_PATH)
    if markers["contract_sha256"] != file_sha256(MARKER_CONTRACT_PATH):
        raise RuntimeError("V16 markers do not match frozen marker contract")
    if combine_shards:
        libraries = []
        shard_resources = []
        for index in range(shard_count):
            part_path = outdir / f"{RESULT_PATH.stem}.part{index}.json"
            part = json.loads(part_path.read_text())
            if part["contract_sha256"] != file_sha256(contract_path) or part["markers_sha256"] != file_sha256(MARKERS_PATH):
                raise RuntimeError(f"V16 shard {index} does not match frozen inputs")
            libraries.extend(part["libraries"])
            shard_resources.append(part["resource"])
        return _finalize(contract_path, contract, libraries, started, outdir, shard_resources)

    if shard_index is not None and not 0 <= shard_index < shard_count:
        raise ValueError("shard-index must be within shard-count")
    panel = json.loads(V7_PANEL_PATH.read_text())
    rows_by_accession = {row["accession"]: row for row in panel["assemblies"]}
    signatures = _read_json_gz(V14_SIGNATURES_PATH)
    libraries = []
    designs = sorted(contract["libraries"], key=lambda row: row["run_order"])
    if shard_index is not None:
        designs = [row for row in designs if row["run_order"] % shard_count == shard_index]
    for number, design in enumerate(designs, start=1):
        fold_signatures = signatures["folds"][design["fold_id"]]["signatures"]
        materialized = _materialize_one(design, rows_by_accession, fold_signatures, contract["production_baseline"], data_dir)
        branch_index = _marker_index({"signatures": fold_signatures})
        flank_index = _flank_index(markers["folds"][design["fold_id"]]["signatures"], branch_index[3])
        counts, left, right, parsed = _scan_flanks(materialized, branch_index, flank_index)
        by_label = {label: [i for i, key in enumerate(branch_index[3]) if key[0] == label] for label in ("HDE04", "HDE06")}
        metrics = {label: _metrics(counts[indexes], left[indexes], right[indexes]) for label, indexes in by_label.items()}
        calls = _caller_calls(metrics, contract)
        libraries.append(
            {
                **{key: design[key] for key in ("library_id", "fold_id", "partition", "category", "test_accession", "truth_label", "target_depth", "context", "technical_replicate", "uniform_pairs", "run_order")},
                "parsed_pairs": parsed,
                "branch_counts_exact": counts.tolist() == materialized["fastq_anchor_counts"],
                "differing_branch_counts": int(np.sum(counts != np.asarray(materialized["fastq_anchor_counts"]))),
                "metrics": metrics,
                "calls": calls,
                "artifacts": materialized["artifacts"],
            }
        )
        print(f"[V16 shard {shard_index if shard_index is not None else 0} library {number:02d}/{len(designs)}] {design['library_id']}", flush=True)
    if shard_index is not None:
        payload = {
            "schema_version": 1,
            "experiment": "kmer_sphere_v16_unselected_natural_genome_shard",
            "status": "complete_shard",
            "shard_count": shard_count,
            "shard_index": shard_index,
            "contract_sha256": file_sha256(contract_path),
            "markers_sha256": file_sha256(MARKERS_PATH),
            "libraries": libraries,
            "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": _peak_rss_gb()},
        }
        outdir.mkdir(parents=True, exist_ok=True)
        _write_json(outdir / f"{RESULT_PATH.stem}.part{shard_index}.json", payload)
        return payload
    return _finalize(contract_path, contract, libraries, started, outdir)


def main() -> None:
    args = parse_args()
    if args.prepare_contract:
        prepare_contract(args.contract, args.refresh_contract)
    elif args.build_markers:
        build_markers()
    else:
        run(args.contract, args.outdir, args.data_dir, args.shard_count, args.shard_index, args.combine_shards)


if __name__ == "__main__":
    main()
