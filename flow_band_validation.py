#!/usr/bin/env python3
"""Validate local branch evidence from density, bandwidth, and read flow.

The experiment is deliberately local.  Exact shared 31-mers and source
coordinates select and evaluate disjoint natural-genome windows, but the
detector sees only read vectors plus an ordered local-bin scaffold.  This
isolates the proposed Flow--Band statistic from the still-unsolved task of
discovering and ordering candidate loci in a whole-genome read cloud.
"""

from __future__ import annotations

import argparse
import json
import math
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from sklearn.metrics import average_precision_score
from sklearn.neighbors import NearestNeighbors

from pilot import (
    ReadRecord,
    introduce_substitution_errors,
    project_sketch,
    reverse_complement,
)
from vectorizers import build_specs, vectorize_reads
from whole_genome_benchmark import (
    ANCHOR_KMER,
    Assembly,
    AnchorMatch,
    iter_oriented_codes,
    load_assembly,
    read_manifest,
    shared_unique_anchors,
)


SEED = 20260730
READ_LENGTH = 150
FRAGMENT_MEAN = 350
FRAGMENT_SD = 30
WINDOW_LENGTH = 10_000
LOCAL_LENGTH = 2_000
TRUTH_KMER = 21
BIN_WIDTH = 300
BIN_STEP = 150
TOTAL_COVERAGES = (20, 100)
MINOR_COVERAGES = (0, 1, 5, 10)
ERROR_RATES = (0.002, 0.01)
REPLICATES = 3
WINDOWS_PER_STRATUM_PER_SPLIT = 4
NEIGHBORS = 10
MIN_COMPONENT_READS = 4
VECTORIZERS = ("single_k15", "k15_plus_order16_lite")
VARIANTS = (
    "density_only",
    "density_bandwidth",
    "density_bandwidth_flow",
    "density_bandwidth_flow_mate",
)


@dataclass(frozen=True)
class Window:
    window_id: str
    split: str
    stratum: str
    anchor_position: int
    target_position: int
    divergence: float
    anchor_sequence: str
    target_sequence: str
    truth_profile: tuple[float, ...]
    truth_peak_bp: int


@dataclass(frozen=True)
class DetectorParameters:
    thresholds: dict[str, float]
    min_component_reads: int = MIN_COMPONENT_READS
    neighbors: int = NEIGHBORS
    bin_width_bp: int = BIN_WIDTH
    bin_step_bp: int = BIN_STEP


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/whole_genome_panel.tsv"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Run one replicate, one error rate, and the primary vectorizer.",
    )
    return parser.parse_args()


def canonical_kmer_set(sequence: str, kmer: int = TRUTH_KMER) -> set[int]:
    return {
        min(forward, reverse)
        for _, forward, reverse in iter_oriented_codes(sequence, kmer)
    }


def kmer_divergence(left: str, right: str) -> float:
    left_set = canonical_kmer_set(left)
    right_set = canonical_kmer_set(right)
    union = left_set | right_set
    return 1.0 - len(left_set & right_set) / max(1, len(union))


def oriented_interval(
    sequence: str,
    kmer_position: int,
    forward: bool,
    length: int,
    kmer: int = ANCHOR_KMER,
) -> str:
    center = kmer_position + kmer // 2
    # For an even-length interval, the reverse-oriented slice needs the
    # complementary one-base convention to preserve exact RC invariance.
    start = center - length // 2 + (0 if forward else 1)
    interval = sequence[start : start + length]
    if start < 0 or len(interval) != length:
        raise ValueError("Interval extends beyond contig")
    return interval if forward else reverse_complement(interval)


def truth_profile(left: str, right: str) -> tuple[tuple[float, ...], int]:
    centers = range(BIN_WIDTH // 2, LOCAL_LENGTH - BIN_WIDTH // 2 + 1, BIN_STEP)
    values = tuple(
        kmer_divergence(
            left[center - BIN_WIDTH // 2 : center + BIN_WIDTH // 2],
            right[center - BIN_WIDTH // 2 : center + BIN_WIDTH // 2],
        )
        for center in centers
    )
    peak_index = int(np.argmax(values))
    return values, BIN_WIDTH // 2 + peak_index * BIN_STEP


def divergence_stratum(divergence: float) -> str | None:
    if divergence <= 0.05:
        return "conserved"
    if 0.20 <= divergence < 0.55:
        return "low"
    if 0.55 <= divergence < 0.75:
        return "medium"
    if divergence >= 0.75:
        return "high"
    return None


def windows_overlap(left: AnchorMatch, right: AnchorMatch) -> bool:
    radius = WINDOW_LENGTH // 2
    return (
        abs(left.anchor_position - right.anchor_position) < 2 * radius
        or abs(left.target_position - right.target_position) < 2 * radius
    )


def select_windows(
    anchor: Assembly,
    target: Assembly,
    seed: int,
) -> list[Window]:
    matches = shared_unique_anchors(
        anchor.longest_contig,
        target.longest_contig,
        max_loci=400,
        seed=seed,
    )
    candidates: dict[str, list[tuple[AnchorMatch, str, str, float]]] = {
        name: [] for name in ("conserved", "low", "medium", "high")
    }
    for match in matches:
        try:
            anchor_local = oriented_interval(
                anchor.longest_contig,
                match.anchor_position,
                match.anchor_forward,
                LOCAL_LENGTH,
            )
            target_local = oriented_interval(
                target.longest_contig,
                match.target_position,
                match.target_forward,
                LOCAL_LENGTH,
            )
            oriented_interval(
                anchor.longest_contig,
                match.anchor_position,
                match.anchor_forward,
                WINDOW_LENGTH,
            )
            oriented_interval(
                target.longest_contig,
                match.target_position,
                match.target_forward,
                WINDOW_LENGTH,
            )
        except ValueError:
            continue
        divergence = kmer_divergence(anchor_local, target_local)
        stratum = divergence_stratum(divergence)
        if stratum is not None:
            candidates[stratum].append(
                (match, anchor_local, target_local, divergence)
            )

    rng = np.random.default_rng(seed + 17)
    chosen: list[tuple[str, AnchorMatch, str, str, float]] = []
    required = 2 * WINDOWS_PER_STRATUM_PER_SPLIT
    for stratum in ("conserved", "low", "medium", "high"):
        order = rng.permutation(len(candidates[stratum]))
        for index in order:
            item = candidates[stratum][int(index)]
            if any(windows_overlap(item[0], selected[1]) for selected in chosen):
                continue
            chosen.append((stratum, *item))
            if sum(selected[0] == stratum for selected in chosen) == required:
                break
        observed = sum(selected[0] == stratum for selected in chosen)
        if observed < required:
            raise ValueError(
                f"Only {observed} disjoint {stratum} windows; need {required}"
            )

    windows: list[Window] = []
    split_counts = {
        ("development", stratum): 0
        for stratum in ("conserved", "low", "medium", "high")
    }
    split_counts.update(
        {
            ("heldout", stratum): 0
            for stratum in ("conserved", "low", "medium", "high")
        }
    )
    for stratum in ("conserved", "low", "medium", "high"):
        group = [item for item in chosen if item[0] == stratum]
        group.sort(key=lambda item: item[1].anchor_position)
        for index, (_, match, left, right, divergence) in enumerate(group):
            split = "development" if index % 2 == 0 else "heldout"
            profile, peak = truth_profile(left, right)
            number = split_counts[(split, stratum)]
            split_counts[(split, stratum)] += 1
            windows.append(
                Window(
                    window_id=f"{split[:3]}_{stratum}_{number}",
                    split=split,
                    stratum=stratum,
                    anchor_position=match.anchor_position,
                    target_position=match.target_position,
                    divergence=divergence,
                    anchor_sequence=left,
                    target_sequence=right,
                    truth_profile=profile,
                    truth_peak_bp=peak,
                )
            )
    windows.sort(key=lambda item: (item.split, item.stratum, item.window_id))
    return windows


def simulate_pairs(
    sequence: str,
    label: int,
    coverage: int,
    error_rate: float,
    rng: np.random.Generator,
    prefix: str,
) -> list[ReadRecord]:
    n_pairs = round(coverage * len(sequence) / (2 * READ_LENGTH))
    reads: list[ReadRecord] = []
    for pair_index in range(n_pairs):
        fragment_length = min(
            len(sequence),
            max(
                2 * READ_LENGTH,
                int(round(rng.normal(FRAGMENT_MEAN, FRAGMENT_SD))),
            ),
        )
        fragment_start = int(
            rng.integers(0, len(sequence) - fragment_length + 1)
        )
        right_start = fragment_start + fragment_length - READ_LENGTH
        pair_id = f"{prefix}_P{pair_index:05d}"
        pair = (
            (1, fragment_start, sequence[fragment_start : fragment_start + READ_LENGTH]),
            (
                2,
                right_start,
                reverse_complement(
                    sequence[right_start : right_start + READ_LENGTH]
                ),
            ),
        )
        for mate, start, read in pair:
            if error_rate:
                read = introduce_substitution_errors(read, error_rate, rng)
            reads.append(
                ReadRecord(
                    name=f"{pair_id}/{mate}",
                    sequence=read,
                    strain=label,
                    start=start,
                    midpoint=start + READ_LENGTH / 2,
                    mate=mate,
                    overlaps_variant=False,
                )
            )
    return reads


def simulate_library_window(
    window: Window,
    total_coverage: int,
    minor_coverage: int,
    error_rate: float,
    rng: np.random.Generator,
    prefix: str,
) -> list[ReadRecord]:
    if minor_coverage > total_coverage:
        raise ValueError("minor coverage cannot exceed total coverage")
    reads = simulate_pairs(
        window.anchor_sequence,
        0,
        total_coverage - minor_coverage,
        error_rate,
        rng,
        f"{prefix}_{window.window_id}_major",
    )
    if minor_coverage:
        reads.extend(
            simulate_pairs(
                window.target_sequence,
                1,
                minor_coverage,
                error_rate,
                rng,
                f"{prefix}_{window.window_id}_minor",
            )
        )
    rng.shuffle(reads)
    return reads


def _component_features(
    projected: np.ndarray,
    reads: list[ReadRecord],
    min_component_reads: int,
    add_mates: bool,
) -> dict[str, float]:
    n_reads = len(reads)
    if n_reads < NEIGHBORS + 2:
        return {
            "detached_mass": 0.0,
            "separation": 0.0,
            "bandwidth": 0.0,
            "mate_consistency": 0.0,
        }
    normalized = projected / np.maximum(
        np.linalg.norm(projected, axis=1, keepdims=True),
        1e-9,
    )
    model = NearestNeighbors(
        n_neighbors=min(NEIGHBORS + 1, n_reads),
        metric="cosine",
        algorithm="brute",
        n_jobs=1,
    )
    distances, indices = model.fit(normalized).kneighbors(normalized)
    distances = distances[:, 1:]
    indices = indices[:, 1:]
    edge_threshold = float(np.quantile(distances[:, -1], 0.75))
    row: list[int] = []
    column: list[int] = []
    for source in range(n_reads):
        keep = distances[source] <= edge_threshold
        for target in indices[source, keep]:
            row.extend((source, int(target)))
            column.extend((int(target), source))
    pair_members: dict[str, list[int]] = {}
    for index, read in enumerate(reads):
        pair_members.setdefault(read.name.rsplit("/", 1)[0], []).append(index)
    if add_mates:
        for members in pair_members.values():
            if len(members) == 2:
                row.extend(members)
                column.extend(reversed(members))
    graph = sparse.coo_matrix(
        (np.ones(len(row), dtype=np.int8), (row, column)),
        shape=(n_reads, n_reads),
    ).tocsr()
    _, labels = connected_components(graph, directed=False)
    sizes = np.bincount(labels)
    main_label = int(np.argmax(sizes))
    candidate_labels = np.flatnonzero(
        (sizes >= min_component_reads)
        & (np.arange(len(sizes)) != main_label)
    )
    candidate_mask = np.isin(labels, candidate_labels)
    detached_mass = float(np.mean(candidate_mask))
    if not np.any(candidate_mask):
        return {
            "detached_mass": 0.0,
            "separation": 0.0,
            "bandwidth": 0.0,
            "mate_consistency": 0.0,
        }

    main_centroid = normalized[labels == main_label].mean(axis=0)
    candidate_centroid = normalized[candidate_mask].mean(axis=0)
    centroid_norm = np.linalg.norm(main_centroid) * np.linalg.norm(
        candidate_centroid
    )
    separation = float(
        1.0
        - np.dot(main_centroid, candidate_centroid)
        / max(centroid_norm, 1e-9)
    )
    centered = normalized - normalized.mean(axis=0)
    singular = np.linalg.svd(centered, compute_uv=False)
    bandwidth = float(
        singular[1] / max(singular[0], 1e-9)
        if len(singular) > 1
        else 0.0
    )
    consistent = 0
    comparable = 0
    for members in pair_members.values():
        if len(members) != 2:
            continue
        if candidate_mask[members[0]] or candidate_mask[members[1]]:
            comparable += 1
            consistent += int(
                candidate_mask[members[0]] and candidate_mask[members[1]]
            )
    mate_consistency = consistent / comparable if comparable else 0.0
    return {
        "detached_mass": detached_mass,
        "separation": separation,
        "bandwidth": bandwidth,
        "mate_consistency": mate_consistency,
    }


def summarize_bins(
    projected: np.ndarray,
    reads: list[ReadRecord],
    min_component_reads: int,
) -> dict:
    centers = np.arange(
        BIN_WIDTH // 2,
        LOCAL_LENGTH - BIN_WIDTH // 2 + 1,
        BIN_STEP,
    )
    midpoints = np.asarray([read.midpoint for read in reads])
    profiles = {"sequence": [], "mate": []}
    for center in centers:
        selected = np.flatnonzero(
            np.abs(midpoints - center) <= BIN_WIDTH / 2
        )
        selected_reads = [reads[int(index)] for index in selected]
        for key, add_mates in (("sequence", False), ("mate", True)):
            profiles[key].append(
                _component_features(
                    projected[selected],
                    selected_reads,
                    min_component_reads,
                    add_mates,
                )
            )
    return {"centers": centers.tolist(), **profiles}


def _profile_scores(profile: list[dict[str, float]]) -> tuple[dict, int]:
    detached = np.asarray([item["detached_mass"] for item in profile])
    separation = np.asarray([item["separation"] for item in profile])
    bandwidth = np.asarray([item["bandwidth"] for item in profile])
    mates = np.asarray([item["mate_consistency"] for item in profile])
    density = detached
    width = detached * separation * bandwidth
    if len(width) < 2:
        persistence = width
    else:
        persistence = np.minimum(width[:-1], width[1:])
    if len(persistence) and np.max(persistence) > 0:
        peak = int(np.argmax(persistence))
        abundance_pair = detached[peak : peak + 2]
        abundance = float(np.mean(abundance_pair))
        flow_cv = float(
            np.std(abundance_pair) / max(np.mean(abundance_pair), 1e-9)
        )
        mate_factor = float(np.mean(mates[peak : peak + 2]))
        flow_score = float(np.max(persistence) / (1.0 + flow_cv))
    else:
        peak = int(np.argmax(width)) if len(width) else 0
        abundance = float(detached[peak]) if len(detached) else 0.0
        flow_cv = math.inf
        mate_factor = 0.0
        flow_score = 0.0
    return (
        {
            "density_only": float(np.max(density)) if len(density) else 0.0,
            "density_bandwidth": float(np.max(width)) if len(width) else 0.0,
            "density_bandwidth_flow": flow_score,
            "density_bandwidth_flow_mate": flow_score
            * (0.5 + 0.5 * mate_factor),
            "estimated_minor_fraction": abundance,
            "flow_cv": flow_cv if math.isfinite(flow_cv) else None,
            "mate_consistency": mate_factor,
            "detached_profile": detached.tolist(),
            "band_profile": width.tolist(),
        },
        peak,
    )


def detect_window(
    reads: list[ReadRecord],
    projected: np.ndarray,
    min_component_reads: int = MIN_COMPONENT_READS,
) -> dict:
    bins = summarize_bins(projected, reads, min_component_reads)
    sequence_scores, sequence_peak = _profile_scores(bins["sequence"])
    mate_scores, mate_peak = _profile_scores(bins["mate"])
    sequence_scores["density_bandwidth_flow_mate"] = mate_scores[
        "density_bandwidth_flow_mate"
    ]
    sequence_scores["mate_estimated_minor_fraction"] = mate_scores[
        "estimated_minor_fraction"
    ]
    sequence_scores["mate_consistency"] = mate_scores["mate_consistency"]
    centers = bins["centers"]
    sequence_scores["peak_bp"] = int(
        centers[min(sequence_peak, len(centers) - 1)]
    )
    sequence_scores["mate_peak_bp"] = int(
        centers[min(mate_peak, len(centers) - 1)]
    )
    sequence_scores["centers_bp"] = centers
    return sequence_scores


def is_positive_truth(stratum: str, minor_coverage: int) -> bool:
    return minor_coverage > 0 and stratum != "conserved"


def choose_threshold(labels: np.ndarray, scores: np.ndarray) -> float:
    candidates = np.unique(
        np.concatenate(
            [
                [np.nextafter(scores.max(), math.inf)],
                scores,
                [np.nextafter(scores.min(), -math.inf)],
            ]
        )
    )
    best: tuple[float, float, float] | None = None
    best_threshold = float(candidates[0])
    for threshold in candidates:
        calls = scores >= threshold
        true_positive = int(np.sum(calls & labels))
        false_positive = int(np.sum(calls & ~labels))
        false_negative = int(np.sum(~calls & labels))
        true_negative = int(np.sum(~calls & ~labels))
        precision = true_positive / max(1, true_positive + false_positive)
        recall = true_positive / max(1, true_positive + false_negative)
        specificity = true_negative / max(1, true_negative + false_positive)
        f1 = 2 * precision * recall / max(precision + recall, 1e-12)
        objective = (
            1.0 if specificity >= 0.95 else 0.0,
            f1,
            specificity,
        )
        if best is None or objective > best:
            best = objective
            best_threshold = float(threshold)
    return best_threshold


def calibrate(observations: list[dict]) -> DetectorParameters:
    eligible = [
        item
        for item in observations
        if item["split"] == "development"
        and (
            item["minor_coverage"] == 0
            or item["stratum"] == "conserved"
            or item["minor_coverage"] >= 5
        )
    ]
    labels = np.asarray([item["truth_positive"] for item in eligible], dtype=bool)
    thresholds = {
        variant: choose_threshold(
            labels,
            np.asarray([item["scores"][variant] for item in eligible]),
        )
        for variant in VARIANTS
    }
    return DetectorParameters(thresholds=thresholds)


def metric_summary(
    observations: list[dict],
    parameters: DetectorParameters,
    split: str,
    vectorizer: str,
) -> dict:
    rows = [
        item
        for item in observations
        if item["split"] == split and item["vectorizer"] == vectorizer
    ]
    for row in rows:
        row["calls"] = {
            variant: row["scores"][variant]
            >= parameters.thresholds[variant]
            for variant in VARIANTS
        }
    confirmatory = [
        row
        for row in rows
        if row["minor_coverage"] == 0
        or row["stratum"] == "conserved"
        or row["minor_coverage"] >= 5
    ]
    labels = np.asarray(
        [row["truth_positive"] for row in confirmatory],
        dtype=bool,
    )
    summary: dict[str, dict] = {}
    for variant in VARIANTS:
        scores = np.asarray(
            [row["scores"][variant] for row in confirmatory],
            dtype=float,
        )
        calls = np.asarray(
            [row["calls"][variant] for row in confirmatory],
            dtype=bool,
        )
        tp = int(np.sum(calls & labels))
        fp = int(np.sum(calls & ~labels))
        fn = int(np.sum(~calls & labels))
        tn = int(np.sum(~calls & ~labels))
        summary[variant] = {
            "branch_auprc": float(average_precision_score(labels, scores)),
            "precision": tp / max(1, tp + fp),
            "recall": tp / max(1, tp + fn),
            "specificity": tn / max(1, tn + fp),
            "false_positive_rate": fp / max(1, fp + tn),
            "confusion": {"tp": tp, "fp": fp, "fn": fn, "tn": tn},
        }

    full = "density_bandwidth_flow_mate"
    library_groups: dict[str, list[dict]] = {}
    for row in rows:
        library_groups.setdefault(row["library_id"], []).append(row)
    sample_calls = []
    for library_id, group in library_groups.items():
        minor_coverage = group[0]["minor_coverage"]
        # Sample aggregation consumes detector calls only.  Truth strata are
        # evaluation metadata and must not suppress a possible false branch.
        positive_windows = [row for row in group if row["calls"][full]]
        abundances = np.asarray(
            [
                row["scores"]["mate_estimated_minor_fraction"]
                for row in positive_windows
            ]
        )
        abundance_cv = (
            float(np.std(abundances) / max(np.mean(abundances), 1e-9))
            if len(abundances)
            else math.inf
        )
        sample_call = len(positive_windows) >= 3 and abundance_cv <= 0.5
        sample_calls.append(
            {
                "library_id": library_id,
                "minor_coverage": minor_coverage,
                "sample_call": sample_call,
                "n_branch_loci": len(positive_windows),
                "abundance_cv": abundance_cv if math.isfinite(abundance_cv) else None,
                "estimated_minor_fraction": (
                    float(np.median(abundances)) if len(abundances) else 0.0
                ),
                "total_coverage": group[0]["total_coverage"],
            }
        )
    sample_summary = {}
    for minor_coverage in MINOR_COVERAGES:
        group = [
            row for row in sample_calls if row["minor_coverage"] == minor_coverage
        ]
        sample_summary[str(minor_coverage)] = {
            "n_libraries": len(group),
            "call_rate": float(np.mean([row["sample_call"] for row in group])),
        }

    medium_high = [
        row
        for row in rows
        if row["minor_coverage"] >= 5 and row["stratum"] in ("medium", "high")
    ]
    localization = [
        abs(row["scores"]["mate_peak_bp"] - row["truth_peak_bp"])
        for row in medium_high
        if row["calls"][full]
    ]
    abundance_errors = []
    flow_errors = []
    for row in rows:
        if (
            row["minor_coverage"] < 5
            or not row["truth_positive"]
            or not row["calls"][full]
        ):
            continue
        expected = row["minor_coverage"] / row["total_coverage"]
        estimate = row["scores"]["mate_estimated_minor_fraction"]
        abundance_errors.append(abs(estimate - expected) / expected)
        flow_errors.append(
            abs(estimate * row["total_coverage"] - row["minor_coverage"])
            / row["minor_coverage"]
        )
    summary["sample_calls"] = sample_summary
    summary["medium_high_branch_recall"] = float(
        np.mean([row["calls"][full] for row in medium_high])
    )
    summary["median_localization_error_bp"] = (
        float(np.median(localization)) if localization else None
    )
    summary["median_relative_abundance_error"] = (
        float(np.median(abundance_errors)) if abundance_errors else None
    )
    summary["median_flow_error"] = (
        float(np.median(flow_errors)) if flow_errors else None
    )
    conserved_rows = [
        row
        for row in rows
        if row["stratum"] == "conserved" and row["minor_coverage"] >= 5
    ]
    summary["conserved_false_split_rate"] = float(
        np.mean([row["calls"][full] for row in conserved_rows])
    )
    summary["n_libraries"] = len(library_groups)
    summary["sample_call_records"] = sample_calls
    return summary


def pass_fail(summary: dict) -> dict[str, dict]:
    full = summary["density_bandwidth_flow_mate"]
    density = summary["density_only"]
    calls = summary["sample_calls"]
    detection_values = [
        item["call_rate"]
        for minor, item in calls.items()
        if int(minor) >= 5
    ]
    specificity = calls["0"]["call_rate"]
    auprc_gain = full["branch_auprc"] - density["branch_auprc"]
    fpr_reduction = (
        (density["false_positive_rate"] - full["false_positive_rate"])
        / density["false_positive_rate"]
        if density["false_positive_rate"] > 0
        else 0.0
    )
    criteria = {
        "minor_coverage_ge_5_sample_detection": (
            min(detection_values) if detection_values else 0.0,
            0.90,
            ">=",
        ),
        "single_strain_specificity": (1.0 - specificity, 0.95, ">="),
        "medium_high_branch_recall": (
            summary["medium_high_branch_recall"],
            0.80,
            ">=",
        ),
        "branch_precision": (full["precision"], 0.90, ">="),
        "conserved_false_split": (
            summary["conserved_false_split_rate"],
            0.05,
            "<=",
        ),
        "median_flow_error": (
            summary["median_flow_error"],
            0.15,
            "<=",
        ),
        "relative_abundance_error": (
            summary["median_relative_abundance_error"],
            0.25,
            "<=",
        ),
        "median_localization_error_bp": (
            summary["median_localization_error_bp"],
            150.0,
            "<=",
        ),
        "ablation_improvement": (
            max(auprc_gain / 0.10, fpr_reduction / 0.20),
            1.0,
            ">=",
        ),
    }
    result = {}
    for name, (observed, threshold, direction) in criteria.items():
        passed = (
            observed is not None
            and (
                observed >= threshold
                if direction == ">="
                else observed <= threshold
            )
        )
        result[name] = {
            "observed": observed,
            "criterion": f"{direction} {threshold:g}",
            "passed": passed,
        }
    result["all_confirmatory_criteria"] = {
        "passed": all(item["passed"] for item in result.values())
    }
    return result


def plot_metrics(path: Path, heldout: dict, pass_results: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    variants = list(VARIANTS)
    labels = ["density", "+ width", "+ flow", "+ mates"]
    axes[0].bar(
        labels,
        [heldout[name]["branch_auprc"] for name in variants],
        color=["#9ca3af", "#60a5fa", "#2563eb", "#0f766e"],
    )
    axes[0].set_ylim(0, 1)
    axes[0].set_ylabel("Branch AUPRC")
    axes[0].set_title("Held-out local-branch ablation")
    axes[0].tick_params(axis="x", rotation=20)

    criteria = [
        key for key in pass_results if key != "all_confirmatory_criteria"
    ]
    passed = [pass_results[key]["passed"] for key in criteria]
    axes[1].barh(
        [key.replace("_", " ") for key in criteria],
        [1] * len(criteria),
        color=["#15803d" if value else "#b91c1c" for value in passed],
    )
    axes[1].set_xlim(0, 1)
    axes[1].set_xticks([])
    axes[1].set_title("Pre-registered criteria (green = pass)")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_example(path: Path, observation: dict, window: Window) -> None:
    centers = np.asarray(observation["scores"]["centers_bp"])
    observed = np.asarray(observation["scores"]["band_profile"])
    truth = np.asarray(window.truth_profile)
    if observed.max() > 0:
        observed = observed / observed.max()
    if truth.max() > 0:
        truth = truth / truth.max()
    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.plot(centers, truth, marker="o", label="truth divergence")
    ax.plot(centers, observed, marker="o", label="observed band score")
    ax.axvline(window.truth_peak_bp, color="#111827", ls="--", lw=1)
    ax.set_xlabel("Position in 2 kb local interval (bp)")
    ax.set_ylabel("Normalized score")
    ax.set_title(
        f"Held-out example: {window.stratum}, "
        f"{observation['minor_coverage']}x minor coverage"
    )
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    started = time.perf_counter()
    root = Path.cwd()
    args.outdir.mkdir(parents=True, exist_ok=True)
    entries = read_manifest(args.manifest, root)
    assemblies = [load_assembly(entry) for entry in entries]
    by_isolate = {assembly.entry.isolate: assembly for assembly in assemblies}
    anchor = by_isolate["HDE06"]
    target = by_isolate["HDE04"]
    windows = select_windows(anchor, target, args.seed)
    split_windows = {
        split: [window for window in windows if window.split == split]
        for split in ("development", "heldout")
    }
    specs = {
        spec.name: spec
        for spec in build_specs()
        if spec.name in VECTORIZERS
    }
    vectorizers = (
        ("k15_plus_order16_lite",) if args.quick else VECTORIZERS
    )
    error_rates = (ERROR_RATES[0],) if args.quick else ERROR_RATES
    replicates = 1 if args.quick else REPLICATES
    observations: list[dict] = []
    library_number = 0
    total_libraries = (
        2
        * len(TOTAL_COVERAGES)
        * len(MINOR_COVERAGES)
        * len(error_rates)
        * replicates
    )
    for split_index, split in enumerate(("development", "heldout")):
        for total_coverage in TOTAL_COVERAGES:
            for minor_coverage in MINOR_COVERAGES:
                for error_rate in error_rates:
                    for replicate in range(replicates):
                        library_number += 1
                        run_seed = (
                            args.seed
                            + split_index * 100_000
                            + total_coverage * 1_000
                            + minor_coverage * 100
                            + round(error_rate * 10_000)
                            + replicate
                        )
                        library_id = (
                            f"{split}_T{total_coverage}_m{minor_coverage}_"
                            f"e{error_rate:g}_r{replicate}"
                        )
                        print(
                            f"[{library_number:02d}/{total_libraries}] "
                            f"{library_id}",
                            flush=True,
                        )
                        rng = np.random.default_rng(run_seed)
                        for window in split_windows[split]:
                            reads = simulate_library_window(
                                window,
                                total_coverage,
                                minor_coverage,
                                error_rate,
                                rng,
                                library_id,
                            )
                            for vectorizer in vectorizers:
                                sketch = vectorize_reads(
                                    reads,
                                    specs[vectorizer],
                                )
                                projected = project_sketch(
                                    sketch,
                                    128,
                                    args.seed
                                    + VECTORIZERS.index(vectorizer),
                                )
                                scores = detect_window(reads, projected)
                                observations.append(
                                    {
                                        "library_id": library_id,
                                        "split": split,
                                        "window_id": window.window_id,
                                        "stratum": window.stratum,
                                        "vectorizer": vectorizer,
                                        "total_coverage": total_coverage,
                                        "minor_coverage": minor_coverage,
                                        "minor_fraction": (
                                            minor_coverage / total_coverage
                                        ),
                                        "error_rate": error_rate,
                                        "replicate": replicate,
                                        "seed": run_seed,
                                        "truth_positive": is_positive_truth(
                                            window.stratum,
                                            minor_coverage,
                                        ),
                                        "truth_peak_bp": window.truth_peak_bp,
                                        "scores": scores,
                                    }
                                )
    primary = "k15_plus_order16_lite"
    parameters_by_vectorizer = {
        vectorizer: calibrate(
            [
                item
                for item in observations
                if item["vectorizer"] == vectorizer
            ]
        )
        for vectorizer in vectorizers
    }
    summaries = {
        vectorizer: {
            split: metric_summary(
                observations,
                parameters_by_vectorizer[vectorizer],
                split,
                vectorizer,
            )
            for split in ("development", "heldout")
        }
        for vectorizer in vectorizers
    }
    heldout = summaries[primary]["heldout"]
    criteria = pass_fail(heldout)
    window_lookup = {window.window_id: window for window in windows}
    example = next(
        item
        for item in observations
        if item["split"] == "heldout"
        and item["vectorizer"] == primary
        and item["stratum"] == "high"
        and item["minor_coverage"] == 5
        and item["total_coverage"] == 100
        and item["error_rate"] == error_rates[0]
    )
    payload = {
        "design": {
            "seed": args.seed,
            "pair": [anchor.entry.isolate, target.entry.isolate],
            "holdout_scope": (
                "disjoint genomic windows from the same isolate pair; "
                "not a held-out isolate"
            ),
            "window_length_bp": WINDOW_LENGTH,
            "analyzed_local_interval_bp": LOCAL_LENGTH,
            "read_length_bp": READ_LENGTH,
            "fragment_mean_bp": FRAGMENT_MEAN,
            "fragment_sd_bp": FRAGMENT_SD,
            "bin_width_bp": BIN_WIDTH,
            "bin_step_bp": BIN_STEP,
            "total_coverages": list(TOTAL_COVERAGES),
            "minor_coverages": list(MINOR_COVERAGES),
            "error_rates": list(error_rates),
            "replicates": replicates,
            "vectorizers": list(vectorizers),
            "variants": list(VARIANTS),
            "n_libraries": total_libraries,
            "n_windows_per_split": len(split_windows["development"]),
            "detector_inputs": (
                "128-D read vectors, paired-read identities, and an ordered "
                "local-bin scaffold; strain labels and truth divergence are "
                "evaluation-only"
            ),
            "important_limit": (
                "The ordered local-bin scaffold uses source coordinates in "
                "this mechanism validation. Whole-genome locus discovery "
                "and de novo ordering remain untested."
            ),
        },
        "windows": [
            {
                key: value
                for key, value in asdict(window).items()
                if key not in ("anchor_sequence", "target_sequence")
            }
            for window in windows
        ],
        "calibrated_on_development_only": {
            vectorizer: asdict(value)
            for vectorizer, value in parameters_by_vectorizer.items()
        },
        "summaries": summaries,
        "heldout_pass_fail": criteria,
        "observations": observations,
        "elapsed_seconds": time.perf_counter() - started,
    }
    plot_metrics(
        args.outdir / "flow_band_metrics.png",
        heldout,
        criteria,
    )
    plot_example(
        args.outdir / "flow_band_example.png",
        example,
        window_lookup[example["window_id"]],
    )
    with (args.outdir / "flow_band_validation.json").open("w") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    print(json.dumps({"heldout": heldout, "pass_fail": criteria}, indent=2))


if __name__ == "__main__":
    main()
