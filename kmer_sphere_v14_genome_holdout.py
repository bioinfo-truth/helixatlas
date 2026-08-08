"""V14 strict genome-holdout synthetic paired-read neighborhood validation."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kmer_sphere_v6_identity_audit import (
    MARKER_K,
    _write_json,
    canonical_codes_with_positions,
    file_sha256,
    load_fasta,
    merge_marker_islands,
)
from kmer_sphere_v7_neighborhood_audit import (
    MIN_CORE_PREVALENCE,
    MIN_SUBMITTER_SUPPORT,
    TARGETS,
    _peak_rss_gb,
    marker_copy_counts,
)
from kmer_sphere_v8_read_validation import (
    BACKGROUND_ACCESSION,
    INSERT_LENGTH,
    READ_LENGTH,
    _candidate_anchor_markers,
    _marker_index,
    _profile_assembly,
)
from kmer_sphere_v8b_aggregation import candidate_calls, evidence_metrics


SEED = 20260805
V7_PANEL_PATH = Path("results/kmer_sphere_v7_neighborhood_panel.json")
V7_TABLES_PATH = Path("results/kmer_sphere_v7_neighborhood_tables.json.gz")
V8B_SELECTION_PATH = Path("results/kmer_sphere_v8b_selection.json")
CONTRACT_PATH = Path("results/kmer_sphere_v14_genome_holdout_contract.json")
SIGNATURES_PATH = Path("results/kmer_sphere_v14_genome_holdout_signatures.json.gz")
RESULT_PATH = Path("results/kmer_sphere_v14_genome_holdout_validation.json")
FIGURE_PATH = Path("results/kmer_sphere_v14_genome_holdout_summary.png")
PREREGISTRATION = "docs/kmer-sphere-v14-genome-holdout-preregistration.md"
TARGET_DEPTHS = (0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0)
CONTEXTS = ("outside_background", "opposite_neighborhood_10x")
TECHNICAL_SEEDS = 3
ERROR_RATE = 0.002
TOTAL_BACKGROUND_COVERAGE = 10.0
POSITIVE_HDE04_HOLDOUTS = 8
STRICT_NEGATIVE_HOLDOUTS = 8
MIN_GENOME_SENSITIVITY = 0.75
MAX_RSS_GB = 16.0


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--refresh-contract", action="store_true")
    parser.add_argument("--contract", type=Path, default=CONTRACT_PATH)
    parser.add_argument("--signatures", type=Path, default=SIGNATURES_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    return parser.parse_args()


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def _read_json_gz(path: Path) -> dict:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def _write_json_gz(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", compresslevel=9) as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def _holdout_folds(panel: dict) -> list[dict]:
    row_by_accession = {row["accession"]: row for row in panel["assemblies"]}
    neighborhoods = {
        label: set(panel["neighborhoods"][label]["members"])
        for label in TARGETS.values()
    }
    target_by_label = {label: accession for accession, label in TARGETS.items()}

    folds = []
    for accession in sorted(neighborhoods["HDE06"] - {target_by_label["HDE06"]}):
        folds.append(
            {
                "fold_id": f"positive_HDE06_{accession}",
                "category": "positive_holdout",
                "test_accession": accession,
                "truth_label": "HDE06",
                "excluded_accessions": [accession],
            }
        )

    by_submitter: dict[str, list[str]] = defaultdict(list)
    for accession in neighborhoods["HDE04"] - {target_by_label["HDE04"]}:
        by_submitter[row_by_accession[accession]["submitter"]].append(accession)
    representatives = []
    for submitter, accessions in by_submitter.items():
        representative = min(
            accessions,
            key=lambda accession: (_stable_seed(f"hde04_member:{accession}"), accession),
        )
        representatives.append((submitter, representative))
    representatives.sort(
        key=lambda item: (_stable_seed(f"hde04_submitter:{item[0]}"), item[0])
    )
    for _, accession in representatives[:POSITIVE_HDE04_HOLDOUTS]:
        folds.append(
            {
                "fold_id": f"positive_HDE04_{accession}",
                "category": "positive_holdout",
                "test_accession": accession,
                "truth_label": "HDE04",
                "excluded_accessions": [accession],
            }
        )

    union = set().union(*neighborhoods.values())
    distance_by_label = {
        label: {
            row["accession"]: float(row["sketch_distance"])
            for row in panel["neighborhoods"][label]["ranking"]
        }
        for label in TARGETS.values()
    }
    strict_outside = [
        accession
        for accession in row_by_accession
        if accession not in union and accession != BACKGROUND_ACCESSION
    ]
    strict_outside.sort(
        key=lambda accession: (
            min(distance_by_label[label][accession] for label in TARGETS.values()),
            accession,
        )
    )
    for accession in strict_outside[:STRICT_NEGATIVE_HOLDOUTS]:
        folds.append(
            {
                "fold_id": f"negative_{accession}",
                "category": "strict_negative_holdout",
                "test_accession": accession,
                "truth_label": None,
                "excluded_accessions": [accession],
            }
        )

    for label in ("HDE04", "HDE06"):
        accession = target_by_label[label]
        folds.append(
            {
                "fold_id": f"process_{label}_{accession}",
                "category": "reference_process_control",
                "test_accession": accession,
                "truth_label": label,
                "excluded_accessions": [],
                "leakage_expected": True,
            }
        )
    return sorted(folds, key=lambda row: row["fold_id"])


def _library_design(folds: list[dict]) -> list[dict]:
    target_by_label = {label: accession for accession, label in TARGETS.items()}
    libraries = []

    def add(fold: dict, depth: float, context: str, replicate: int, components: list[dict]) -> None:
        library_id = (
            f"{fold['fold_id']}__{context}__d{depth:g}__r{replicate}"
        )
        expected = []
        if depth > 0 and fold["truth_label"]:
            expected.append(fold["truth_label"])
        if context == "opposite_neighborhood_10x":
            expected.append("HDE06" if fold["truth_label"] == "HDE04" else "HDE04")
        libraries.append(
            {
                "library_id": library_id,
                "fold_id": fold["fold_id"],
                "category": fold["category"],
                "test_accession": fold["test_accession"],
                "truth_label": fold["truth_label"],
                "target_depth": depth,
                "context": context,
                "technical_replicate": replicate,
                "seed": _stable_seed(f"library:{library_id}"),
                "error_rate": ERROR_RATE,
                "components": components,
                "expected_labels": sorted(set(expected)),
            }
        )

    for fold in folds:
        if fold["category"] == "positive_holdout":
            opposite = "HDE06" if fold["truth_label"] == "HDE04" else "HDE04"
            for depth in TARGET_DEPTHS:
                for context in CONTEXTS:
                    for replicate in range(TECHNICAL_SEEDS):
                        components = []
                        if depth > 0:
                            components.append(
                                {"accession": fold["test_accession"], "coverage": depth}
                            )
                        if context == "outside_background":
                            components.append(
                                {
                                    "accession": BACKGROUND_ACCESSION,
                                    "coverage": TOTAL_BACKGROUND_COVERAGE - depth,
                                }
                            )
                        else:
                            components.append(
                                {
                                    "accession": target_by_label[opposite],
                                    "coverage": TOTAL_BACKGROUND_COVERAGE,
                                }
                            )
                        add(fold, depth, context, replicate, components)
        elif fold["category"] == "strict_negative_holdout":
            for replicate in range(TECHNICAL_SEEDS):
                add(
                    fold,
                    0.0,
                    "strict_negative_10x",
                    replicate,
                    [{"accession": fold["test_accession"], "coverage": 10.0}],
                )
        else:
            for depth in (0.25, 0.5, 1.0):
                for replicate in range(2):
                    add(
                        fold,
                        depth,
                        "reference_process_background",
                        replicate,
                        [
                            {"accession": fold["test_accession"], "coverage": depth},
                            {
                                "accession": BACKGROUND_ACCESSION,
                                "coverage": TOTAL_BACKGROUND_COVERAGE - depth,
                            },
                        ],
                    )
    libraries.sort(
        key=lambda row: (_stable_seed(f"run_order:{row['library_id']}"), row["library_id"])
    )
    for run_order, row in enumerate(libraries):
        row["run_order"] = run_order
    return libraries


def _candidate_matrix(panel: dict, tables: dict) -> tuple[dict, np.ndarray, np.ndarray]:
    anchors, candidate_codes = _candidate_anchor_markers(panel, tables)
    combined = np.unique(np.concatenate(list(candidate_codes.values())))
    matrix = np.empty((len(panel["assemblies"]), len(combined)), dtype=np.uint8)
    for index, row in enumerate(panel["assemblies"]):
        _, sequences = load_fasta(Path(row["fasta_path"]))
        counts = marker_copy_counts(combined, sequences)
        matrix[index] = np.minimum(counts, 255).astype(np.uint8)
        if (index + 1) % 50 == 0:
            print(f"[V14 candidate scan {index + 1:03d}/{len(matrix)}]", flush=True)
    return anchors, combined, matrix


def _fold_signatures(
    panel: dict,
    anchors: dict,
    combined: np.ndarray,
    matrix: np.ndarray,
    excluded_accessions: set[str],
) -> dict[str, list[dict]]:
    rows = panel["assemblies"]
    row_index = {row["accession"]: index for index, row in enumerate(rows)}
    neighborhoods = {
        label: set(panel["neighborhoods"][label]["members"])
        for label in TARGETS.values()
    }
    target_by_label = {label: accession for accession, label in TARGETS.items()}
    signatures = {}
    for label, anchor_rows in anchors.items():
        members = neighborhoods[label] - excluded_accessions
        core_members = [
            row["accession"]
            for row in rows
            if row["accession"] in members
            and row["quality_class"] == "core_reference_quality"
        ]
        minimum = math.ceil(MIN_CORE_PREVALENCE * len(core_members))
        member_indexes = np.asarray([row_index[a] for a in core_members], dtype=int)
        support = (matrix[member_indexes] == 1).sum(axis=0)
        submitter_support = np.zeros(len(combined), dtype=np.uint8)
        for submitter in sorted(
            {rows[row_index[a]]["submitter"] for a in core_members}
        ):
            indexes = [
                row_index[a]
                for a in core_members
                if rows[row_index[a]]["submitter"] == submitter
            ]
            submitter_support += np.any(matrix[indexes] == 1, axis=0)
        outside_indexes = [
            index
            for index, row in enumerate(rows)
            if row["accession"] not in neighborhoods[label]
            and row["accession"] not in excluded_accessions
        ]
        outside_presence = np.any(matrix[outside_indexes] > 0, axis=0)
        target_single = matrix[row_index[target_by_label[label]]] == 1
        robust = combined[
            target_single
            & (support >= minimum)
            & (submitter_support >= MIN_SUBMITTER_SUPPORT)
            & ~outside_presence
        ]
        output = []
        for source in anchor_rows:
            codes = source["candidate_codes"]
            positions = source["candidate_positions"]
            indexes = np.searchsorted(robust, codes)
            valid = indexes < len(robust)
            retained = valid.copy()
            retained[valid] = robust[indexes[valid]] == codes[valid]
            kept_codes = codes[retained]
            kept_positions = positions[retained]
            islands = [
                island
                for island in merge_marker_islands(kept_positions)
                if island["marker_count"] >= 3
            ]
            if len(islands) < 2 or islands[-1]["end"] - islands[0]["start"] < 60:
                continue
            markers = []
            for code, position in zip(kept_codes, kept_positions):
                island_index = next(
                    (
                        index
                        for index, island in enumerate(islands)
                        if island["start"] <= int(position) < island["end"]
                    ),
                    None,
                )
                if island_index is not None:
                    markers.append(
                        {
                            "code": int(code),
                            "position": int(position),
                            "island_index": island_index,
                        }
                    )
            if len({row["island_index"] for row in markers}) < 2:
                continue
            output.append(
                {
                    "anchor_id": source["anchor_id"],
                    "contig_id": source["contig_id"],
                    "contig_index": source["contig_index"],
                    "start": source["start"],
                    "end": source["end"],
                    "sequence_sha256": source["sequence_sha256"],
                    "islands": islands,
                    "markers": markers,
                    "marker_count": len(markers),
                }
            )
        signatures[label] = output
    return signatures


def prepare_contract(
    contract_path: Path = CONTRACT_PATH,
    signatures_path: Path = SIGNATURES_PATH,
    refresh: bool = False,
) -> dict:
    if contract_path.exists() and signatures_path.exists() and not refresh:
        return json.loads(contract_path.read_text())
    panel = json.loads(V7_PANEL_PATH.read_text())
    tables = _read_json_gz(V7_TABLES_PATH)
    selection = json.loads(V8B_SELECTION_PATH.read_text())
    selected = selection["selected_candidate"]
    if selected["candidate_id"] != "sparse_o8_t8_c050":
        raise RuntimeError("Unexpected V8b locked candidate")
    folds = _holdout_folds(panel)
    libraries = _library_design(folds)
    anchors, combined, matrix = _candidate_matrix(panel, tables)
    signature_payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v14_fold_signatures",
        "folds": {},
    }
    leakage_audit = []
    for index, fold in enumerate(folds, start=1):
        excluded = set(fold["excluded_accessions"])
        signatures = _fold_signatures(panel, anchors, combined, matrix, excluded)
        signature_payload["folds"][fold["fold_id"]] = {
            "excluded_accessions": sorted(excluded),
            "signatures": signatures,
        }
        leakage_audit.append(
            {
                "fold_id": fold["fold_id"],
                "test_accession": fold["test_accession"],
                "category": fold["category"],
                "test_excluded": (
                    fold["test_accession"] in excluded
                    if fold["category"] != "reference_process_control"
                    else False
                ),
                "expected_reference_leakage": fold["category"] == "reference_process_control",
            }
        )
        print(f"[V14 signature fold {index:02d}/{len(folds)}] {fold['fold_id']}", flush=True)
    _write_json_gz(signatures_path, signature_payload)
    contract = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v14_multi_genome_holdout",
        "status": "frozen_before_v14_library_outcomes",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {
            "v7_panel_sha256": file_sha256(V7_PANEL_PATH),
            "v7_tables_sha256": file_sha256(V7_TABLES_PATH),
            "v8b_selection_sha256": file_sha256(V8B_SELECTION_PATH),
        },
        "signature_artifact": {
            "path": str(signatures_path),
            "sha256": file_sha256(signatures_path),
        },
        "parameters": {
            "marker_k": MARKER_K,
            "read_length": READ_LENGTH,
            "insert_length": INSERT_LENGTH,
            "error_rate": ERROR_RATE,
            "target_depths": list(TARGET_DEPTHS),
            "contexts": list(CONTEXTS),
            "technical_seeds_per_cell": TECHNICAL_SEEDS,
            "simulation": "exact Poisson thinning of uniform whole-genome PE150 fragments",
            "minimum_core_prevalence": MIN_CORE_PREVALENCE,
            "minimum_submitter_support": MIN_SUBMITTER_SUPPORT,
            "minimum_genome_sensitivity": MIN_GENOME_SENSITIVITY,
        },
        "caller": selected,
        "folds": folds,
        "libraries": libraries,
        "leakage_audit": leakage_audit,
    }
    _write_json(contract_path, contract)
    return contract


def _wilson(successes: int, total: int, z: float = 1.96) -> list[float] | None:
    if total == 0:
        return None
    p = successes / total
    denominator = 1 + z * z / total
    center = (p + z * z / (2 * total)) / denominator
    half = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total)) / denominator
    return [max(0.0, center - half), min(1.0, center + half)]


def _simulate_fold(
    fold: dict,
    designs: list[dict],
    signatures: dict,
    row_by_accession: dict[str, dict],
    caller: dict,
) -> list[dict]:
    marker_codes, marker_anchor, marker_island, anchor_keys = _marker_index(
        {"signatures": signatures}
    )
    used = sorted(
        {component["accession"] for row in designs for component in row["components"]}
    )
    profiles = {
        accession: _profile_assembly(
            row_by_accession[accession],
            marker_codes,
            marker_anchor,
            marker_island,
            (ERROR_RATE,),
        )
        for accession in used
    }
    target_indexes = {
        label: [index for index, key in enumerate(anchor_keys) if key[0] == label]
        for label in TARGETS.values()
    }
    rows = []
    for design in sorted(designs, key=lambda row: row["run_order"]):
        rng = np.random.default_rng(design["seed"])
        counts = np.zeros(len(anchor_keys), dtype=np.int32)
        total_fragments = 0
        for component in design["components"]:
            profile = profiles[component["accession"]]
            fragments = round(
                float(component["coverage"]) * profile["genome_bp"] / (2 * READ_LENGTH)
            )
            total_fragments += fragments
            masses = np.asarray(profile["phased_start_mass"][str(ERROR_RATE)])
            counts += rng.poisson(
                fragments * masses / max(1, profile["valid_fragment_starts"])
            )
        metrics_by_label = {}
        for label, indexes in target_indexes.items():
            metrics = evidence_metrics(counts[indexes])
            anchor_count = len(indexes)
            metrics["callable_anchors"] = anchor_count
            metrics["occupied_anchor_fraction"] = (
                metrics["anchors_with_any_phased_fragment"] / anchor_count
                if anchor_count
                else 0.0
            )
            metrics["effective_band_fraction"] = (
                metrics["effective_anchor_count"] / anchor_count if anchor_count else 0.0
            )
            metrics_by_label[label] = metrics
        rows.append(
            {
                **design,
                "calls": candidate_calls(metrics_by_label, caller),
                "total_fragments": total_fragments,
                "target_metrics": metrics_by_label,
            }
        )
    return rows


def _aggregate(libraries: list[dict]) -> dict:
    positives = [row for row in libraries if row["category"] == "positive_holdout"]
    cells = []
    for label in ("HDE04", "HDE06"):
        for context in CONTEXTS:
            for depth in TARGET_DEPTHS:
                rows = [
                    row
                    for row in positives
                    if row["truth_label"] == label
                    and row["context"] == context
                    and row["target_depth"] == depth
                ]
                by_genome: dict[str, list[dict]] = defaultdict(list)
                for row in rows:
                    by_genome[row["test_accession"]].append(row)
                genome_successes = sum(
                    sum(label in row["calls"] for row in values) >= 2
                    for values in by_genome.values()
                )
                seed_successes = sum(label in row["calls"] for row in rows)
                cells.append(
                    {
                        "label": label,
                        "context": context,
                        "target_depth": depth,
                        "genome_successes": genome_successes,
                        "genomes": len(by_genome),
                        "genome_sensitivity": genome_successes / len(by_genome) if by_genome else 0.0,
                        "genome_wilson95": _wilson(genome_successes, len(by_genome)),
                        "seed_successes": seed_successes,
                        "seeds": len(rows),
                        "seed_sensitivity": seed_successes / len(rows) if rows else 0.0,
                        "seed_wilson95": _wilson(seed_successes, len(rows)),
                    }
                )
    minimum_depth = []
    for label in ("HDE04", "HDE06"):
        for context in CONTEXTS:
            candidates = [
                row
                for row in cells
                if row["label"] == label
                and row["context"] == context
                and row["target_depth"] > 0
                and row["genome_sensitivity"] >= MIN_GENOME_SENSITIVITY
            ]
            minimum_depth.append(
                {
                    "label": label,
                    "context": context,
                    "minimum_reliable_depth": (
                        min(row["target_depth"] for row in candidates) if candidates else None
                    ),
                }
            )
    negatives = [
        row for row in libraries if row["category"] == "strict_negative_holdout"
    ]
    negative_genomes = sorted({row["test_accession"] for row in negatives})
    false_positive = {}
    for label in ("HDE04", "HDE06"):
        library_calls = sum(label in row["calls"] for row in negatives)
        genome_calls = sum(
            any(
                label in row["calls"]
                for row in negatives
                if row["test_accession"] == accession
            )
            for accession in negative_genomes
        )
        false_positive[label] = {
            "library_calls": library_calls,
            "libraries": len(negatives),
            "library_fpr": library_calls / len(negatives) if negatives else 0.0,
            "genome_calls": genome_calls,
            "genomes": len(negative_genomes),
            "genome_fpr": genome_calls / len(negative_genomes) if negative_genomes else 0.0,
        }
    return {
        "sensitivity_cells": cells,
        "minimum_reliable_depth": minimum_depth,
        "strict_negative_false_positive": false_positive,
    }


def _gate_summary(contract: dict, signatures_payload: dict, aggregate: dict, completed: int) -> dict:
    gates = {}
    leakage_violations = sum(
        row["category"] != "reference_process_control" and not row["test_excluded"]
        for row in contract["leakage_audit"]
    )
    gates["leakage_violations"] = {
        "value": leakage_violations,
        "threshold": 0,
        "pass": leakage_violations == 0,
    }
    minimum_anchors = min(
        len(anchors)
        for fold in signatures_payload["folds"].values()
        for anchors in fold["signatures"].values()
    )
    gates["minimum_fold_callable_anchors"] = {
        "value": minimum_anchors,
        "threshold": 8,
        "pass": minimum_anchors >= 8,
    }
    cell_index = {
        (row["label"], row["context"], row["target_depth"]): row
        for row in aggregate["sensitivity_cells"]
    }
    for label in ("HDE04", "HDE06"):
        for context, depth, suffix in (
            ("outside_background", 1.0, "clean_1x"),
            ("opposite_neighborhood_10x", 2.0, "challenge_2x"),
        ):
            cell = cell_index[(label, context, depth)]
            gates[f"{label}_{suffix}_genome_sensitivity"] = {
                "value": cell["genome_sensitivity"],
                "numerator": cell["genome_successes"],
                "denominator": cell["genomes"],
                "threshold": MIN_GENOME_SENSITIVITY,
                "pass": cell["genome_sensitivity"] >= MIN_GENOME_SENSITIVITY,
            }
    false_calls = sum(
        row["library_calls"]
        for row in aggregate["strict_negative_false_positive"].values()
    )
    gates["strict_negative_false_calls"] = {
        "value": false_calls,
        "threshold": 0,
        "pass": false_calls == 0,
    }
    gates["completed_libraries"] = {
        "value": completed,
        "threshold": len(contract["libraries"]),
        "pass": completed == len(contract["libraries"]),
    }
    rss = _peak_rss_gb()
    gates["peak_rss_gb"] = {
        "value": rss,
        "threshold": MAX_RSS_GB,
        "pass": rss < MAX_RSS_GB,
    }
    return {"gates": gates, "all_pass": all(row["pass"] for row in gates.values())}


def _plot(payload: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    colors = {"HDE04": "#2878b5", "HDE06": "#c45230"}
    styles = {"outside_background": "-", "opposite_neighborhood_10x": "--"}
    for label in ("HDE04", "HDE06"):
        for context in CONTEXTS:
            rows = sorted(
                [
                    row
                    for row in payload["aggregate"]["sensitivity_cells"]
                    if row["label"] == label and row["context"] == context
                ],
                key=lambda row: row["target_depth"],
            )
            axes[0].plot(
                [row["target_depth"] for row in rows],
                [row["genome_sensitivity"] for row in rows],
                marker="o",
                linestyle=styles[context],
                color=colors[label],
                label=f"{label} / {context.replace('_', ' ')}",
            )
    axes[0].axhline(MIN_GENOME_SENSITIVITY, color="#777777", linewidth=1, linestyle=":")
    axes[0].set_xlabel("held-out target coverage (x)")
    axes[0].set_ylabel("genome-level sensitivity")
    axes[0].set_ylim(-0.03, 1.03)
    axes[0].set_title("Strict genome holdout")
    axes[0].legend(frameon=False, fontsize=7)

    negatives = payload["aggregate"]["strict_negative_false_positive"]
    values = [negatives[label]["library_calls"] for label in ("HDE04", "HDE06")]
    axes[1].bar(("HDE04", "HDE06"), values, color=[colors["HDE04"], colors["HDE06"]])
    axes[1].set_ylabel("false-positive libraries")
    axes[1].set_title("Unseen strict negatives")
    axes[1].set_ylim(0, max(1, max(values) + 1))
    for index, value in enumerate(values):
        axes[1].text(index, value + 0.02, str(value), ha="center")

    positive = [
        row
        for row in payload["libraries"]
        if row["category"] == "positive_holdout"
        and row["context"] == "outside_background"
        and row["target_depth"] > 0
    ]
    for label in ("HDE04", "HDE06"):
        medians = []
        depths = sorted(set(row["target_depth"] for row in positive))
        for depth in depths:
            values = [
                row["target_metrics"][label]["effective_band_fraction"]
                for row in positive
                if row["truth_label"] == label and row["target_depth"] == depth
            ]
            medians.append(float(np.median(values)))
        axes[2].plot(depths, medians, marker="o", color=colors[label], label=label)
    axes[2].set_xlabel("held-out target coverage (x)")
    axes[2].set_ylabel("median effective-band fraction")
    axes[2].set_title("Distributed local-branch width")
    axes[2].legend(frameon=False)
    figure.suptitle("V14 leakage-free synthetic genome holdout")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def run_validation(
    contract_path: Path = CONTRACT_PATH,
    signatures_path: Path = SIGNATURES_PATH,
    outdir: Path = Path("results"),
) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    if contract["status"] != "frozen_before_v14_library_outcomes":
        raise RuntimeError("V14 contract is not frozen")
    if contract["signature_artifact"]["sha256"] != file_sha256(signatures_path):
        raise RuntimeError("V14 fold signatures do not match the frozen contract")
    signatures_payload = _read_json_gz(signatures_path)
    panel = json.loads(V7_PANEL_PATH.read_text())
    row_by_accession = {row["accession"]: row for row in panel["assemblies"]}
    libraries_by_fold: dict[str, list[dict]] = defaultdict(list)
    for row in contract["libraries"]:
        libraries_by_fold[row["fold_id"]].append(row)
    outcomes = []
    for index, fold in enumerate(contract["folds"], start=1):
        fold_signatures = signatures_payload["folds"][fold["fold_id"]]["signatures"]
        outcomes.extend(
            _simulate_fold(
                fold,
                libraries_by_fold[fold["fold_id"]],
                fold_signatures,
                row_by_accession,
                contract["caller"],
            )
        )
        print(f"[V14 outcome fold {index:02d}/{len(contract['folds'])}] {fold['fold_id']}", flush=True)
    outcomes.sort(key=lambda row: row["run_order"])
    aggregate = _aggregate(outcomes)
    gates = _gate_summary(contract, signatures_payload, aggregate, len(outcomes))
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v14_multi_genome_holdout",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "contract_sha256": file_sha256(contract_path),
        "signature_artifact_sha256": file_sha256(signatures_path),
        "caller": contract["caller"],
        "aggregate": aggregate,
        "gate_summary": gates,
        "advance_to_flank_aware_validation": gates["all_pass"],
        "fold_signature_counts": {
            fold_id: {
                label: {
                    "anchors": len(anchors),
                    "markers": sum(anchor["marker_count"] for anchor in anchors),
                }
                for label, anchors in row["signatures"].items()
            }
            for fold_id, row in signatures_payload["folds"].items()
        },
        "libraries": outcomes,
        "resource": {
            "elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": _peak_rss_gb(),
        },
        "limitations": [
            "Labels identify V7 neighborhoods, not terminal HDE04/HDE06 strains.",
            "Poisson thinning is exact for the frozen phased-marker caller but does not materialize FASTQ files.",
            "Technical seeds are nested within genomes and are not biological replicates.",
            "The benchmark is closed-world synthetic validation using the frozen 292-genome catalog.",
            "Effective band width is a distributed-anchor diagnostic, not a calibrated abundance or physical width.",
            "Conserved-flank density before and after each branch was not measured.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    result_path = outdir / RESULT_PATH.name
    _write_json(result_path, payload)
    _plot(payload, outdir / FIGURE_PATH.name)
    print(
        json.dumps(
            {
                "result": str(result_path),
                "libraries": len(outcomes),
                "all_pass": gates["all_pass"],
            },
            indent=2,
        )
    )
    return payload


def main() -> None:
    args = parse_args()
    if args.prepare_contract:
        contract = prepare_contract(
            args.contract, args.signatures, refresh=args.refresh_contract
        )
        print(
            json.dumps(
                {
                    "contract": str(args.contract),
                    "signatures": str(args.signatures),
                    "folds": len(contract["folds"]),
                    "libraries": len(contract["libraries"]),
                },
                indent=2,
            )
        )
    else:
        run_validation(args.contract, args.signatures, args.outdir)


if __name__ == "__main__":
    main()
