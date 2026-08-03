#!/usr/bin/env python3
"""Create condition-stratified statistics and figures from Flow--Band output."""

from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import wilcoxon
from sklearn.metrics import average_precision_score


PRIMARY = "k15_plus_order16_lite"
FULL = "density_bandwidth_flow_mate"
DENSITY = "density_only"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("results/flow_band_validation.json"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/flow_band_statistics.json"),
    )
    parser.add_argument(
        "--figure",
        type=Path,
        default=Path("results/flow_band_conditions.png"),
    )
    parser.add_argument("--seed", type=int, default=20260730)
    parser.add_argument("--bootstrap", type=int, default=2_000)
    return parser.parse_args()


def wilson_interval(successes: int, total: int, z: float = 1.96) -> list[float]:
    if total == 0:
        return [math.nan, math.nan]
    proportion = successes / total
    denominator = 1 + z * z / total
    center = (proportion + z * z / (2 * total)) / denominator
    half_width = (
        z
        * math.sqrt(
            proportion * (1 - proportion) / total
            + z * z / (4 * total * total)
        )
        / denominator
    )
    return [center - half_width, center + half_width]


def confusion(labels: np.ndarray, calls: np.ndarray) -> tuple[float, float, float]:
    tp = np.sum(labels & calls)
    fp = np.sum(~labels & calls)
    fn = np.sum(labels & ~calls)
    tn = np.sum(~labels & ~calls)
    return (
        float(tp / max(1, tp + fp)),
        float(tp / max(1, tp + fn)),
        float(tn / max(1, tn + fp)),
    )


def block_bootstrap(
    observations: list[dict],
    thresholds: dict[str, float],
    iterations: int,
    seed: int,
) -> dict[str, list[float]]:
    grouped: dict[tuple[int, int, float], dict[str, list[dict]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for row in observations:
        condition = (
            row["total_coverage"],
            row["minor_coverage"],
            row["error_rate"],
        )
        grouped[condition][row["library_id"]].append(row)
    rng = np.random.default_rng(seed)
    draws = np.empty((iterations, 4), dtype=float)
    for iteration in range(iterations):
        sampled: list[dict] = []
        for libraries in grouped.values():
            identifiers = sorted(libraries)
            for identifier in rng.choice(
                identifiers,
                size=len(identifiers),
                replace=True,
            ):
                sampled.extend(libraries[str(identifier)])
        eligible = [
            row
            for row in sampled
            if row["minor_coverage"] == 0
            or row["stratum"] == "conserved"
            or row["minor_coverage"] >= 5
        ]
        labels = np.asarray(
            [row["truth_positive"] for row in eligible],
            dtype=bool,
        )
        full_scores = np.asarray(
            [row["scores"][FULL] for row in eligible]
        )
        density_scores = np.asarray(
            [row["scores"][DENSITY] for row in eligible]
        )
        calls = full_scores >= thresholds[FULL]
        precision, recall, specificity = confusion(labels, calls)
        draws[iteration] = (
            average_precision_score(labels, full_scores)
            - average_precision_score(labels, density_scores),
            precision,
            recall,
            specificity,
        )
    names = ("auprc_gain", "precision", "recall", "specificity")
    return {
        name: [
            float(value)
            for value in np.quantile(draws[:, index], [0.025, 0.5, 0.975])
        ]
        for index, name in enumerate(names)
    }


def main() -> None:
    args = parse_args()
    with args.input.open() as handle:
        payload = json.load(handle)
    observations = [
        row
        for row in payload["observations"]
        if row["split"] == "heldout" and row["vectorizer"] == PRIMARY
    ]
    thresholds = payload["calibrated_on_development_only"][PRIMARY][
        "thresholds"
    ]
    for row in observations:
        row["full_call"] = row["scores"][FULL] >= thresholds[FULL]

    condition_window = {}
    for total in (20, 100):
        for minor in (1, 5, 10):
            for error in (0.002, 0.01):
                rows = [
                    row
                    for row in observations
                    if row["total_coverage"] == total
                    and row["minor_coverage"] == minor
                    and row["error_rate"] == error
                    and row["stratum"] != "conserved"
                ]
                successes = sum(row["full_call"] for row in rows)
                condition_window[f"T{total}_m{minor}_e{error:g}"] = {
                    "called_windows": successes,
                    "true_windows": len(rows),
                    "recall": successes / len(rows),
                }

    sample_records = payload["summaries"][PRIMARY]["heldout"][
        "sample_call_records"
    ]
    condition_samples = {}
    for total in (20, 100):
        for minor in (0, 1, 5, 10):
            for error in (0.002, 0.01):
                marker = f"e{error:g}_"
                rows = [
                    row
                    for row in sample_records
                    if row["total_coverage"] == total
                    and row["minor_coverage"] == minor
                    and marker in row["library_id"]
                ]
                successes = sum(row["sample_call"] for row in rows)
                condition_samples[f"T{total}_m{minor}_e{error:g}"] = {
                    "called_libraries": successes,
                    "libraries": len(rows),
                    "call_rate": successes / len(rows),
                    "wilson_95_ci": wilson_interval(successes, len(rows)),
                }

    stratum_recall = {}
    for stratum in ("conserved", "low", "medium", "high"):
        rows = [
            row
            for row in observations
            if row["minor_coverage"] >= 5 and row["stratum"] == stratum
        ]
        successes = sum(row["full_call"] for row in rows)
        stratum_recall[stratum] = {
            "called_windows": successes,
            "windows": len(rows),
            "call_rate": successes / len(rows),
        }

    paired = []
    for library_id in sorted({row["library_id"] for row in observations}):
        rows = [
            row for row in observations if row["library_id"] == library_id
        ]
        if rows[0]["minor_coverage"] < 5:
            continue
        labels = np.asarray(
            [row["truth_positive"] for row in rows],
            dtype=bool,
        )
        paired.append(
            {
                "library_id": library_id,
                "density_auprc": float(
                    average_precision_score(
                        labels,
                        [row["scores"][DENSITY] for row in rows],
                    )
                ),
                "full_auprc": float(
                    average_precision_score(
                        labels,
                        [row["scores"][FULL] for row in rows],
                    )
                ),
            }
        )
    density_ap = np.asarray([row["density_auprc"] for row in paired])
    full_ap = np.asarray([row["full_auprc"] for row in paired])
    test = wilcoxon(full_ap, density_ap, alternative="greater", method="auto")
    paired_summary = {
        "n_libraries": len(paired),
        "median_density_auprc": float(np.median(density_ap)),
        "median_full_auprc": float(np.median(full_ap)),
        "median_paired_difference": float(np.median(full_ap - density_ap)),
        "mean_paired_difference": float(np.mean(full_ap - density_ap)),
        "one_sided_wilcoxon_statistic": float(test.statistic),
        "one_sided_wilcoxon_p": float(test.pvalue),
        "interpretation": (
            "The pooled AUPRC gain is not corroborated within libraries; "
            "cross-condition score calibration contributes to the pooled gain."
        ),
    }
    bootstrap = block_bootstrap(
        observations,
        thresholds,
        args.bootstrap,
        args.seed,
    )
    result = {
        "analysis_unit": (
            "Independent simulated library; windows remain nested within "
            "library. Bootstrap resampling is stratified by coverage/error "
            "condition and samples complete libraries."
        ),
        "condition_sample_calls": condition_samples,
        "condition_window_recall": condition_window,
        "stratum_call_rate": stratum_recall,
        "stratified_library_bootstrap_95_ci": bootstrap,
        "paired_library_auprc": paired_summary,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")

    fig, axes = plt.subplots(
        2,
        2,
        figsize=(12, 9),
        constrained_layout=True,
    )
    matrix = np.empty((4, 4))
    annotations: list[list[str]] = []
    row_conditions = ((20, 0.002), (20, 0.01), (100, 0.002), (100, 0.01))
    for row_index, (total, error) in enumerate(row_conditions):
        annotation_row = []
        for column_index, minor in enumerate((0, 1, 5, 10)):
            item = condition_samples[f"T{total}_m{minor}_e{error:g}"]
            matrix[row_index, column_index] = item["call_rate"]
            annotation_row.append(
                f"{item['called_libraries']}/{item['libraries']}"
            )
        annotations.append(annotation_row)
    image = axes[0, 0].imshow(
        matrix,
        vmin=0,
        vmax=1,
        cmap="cividis",
        aspect="auto",
    )
    for row_index in range(4):
        for column_index in range(4):
            color = "white" if matrix[row_index, column_index] < 0.45 else "black"
            axes[0, 0].text(
                column_index,
                row_index,
                annotations[row_index][column_index],
                ha="center",
                va="center",
                color=color,
                fontweight="bold",
            )
    axes[0, 0].set_xticks(range(4), ["0×", "1×", "5×", "10×"])
    axes[0, 0].set_yticks(
        range(4),
        ["20× / 0.2%", "20× / 1%", "100× / 0.2%", "100× / 1%"],
    )
    axes[0, 0].set_xlabel("Minor-isolate absolute coverage")
    axes[0, 0].set_title("A  Sample-level strain calls")
    fig.colorbar(image, ax=axes[0, 0], label="Call rate")

    strata = list(stratum_recall)
    values = [stratum_recall[name]["call_rate"] for name in strata]
    axes[0, 1].bar(
        strata,
        values,
        color=["#9ca3af", "#93c5fd", "#3b82f6", "#1d4ed8"],
    )
    axes[0, 1].set_ylim(0, 1)
    axes[0, 1].set_ylabel("Branch call rate")
    axes[0, 1].set_title("B  Divergence dependence (minor ≥5×)")
    for index, value in enumerate(values):
        axes[0, 1].text(index, value + 0.03, f"{value:.1%}", ha="center")

    heldout = payload["summaries"][PRIMARY]["heldout"]
    variants = (
        "density_only",
        "density_bandwidth",
        "density_bandwidth_flow",
        "density_bandwidth_flow_mate",
    )
    axes[1, 0].bar(
        ["density", "+ width", "+ flow", "+ mates"],
        [heldout[name]["branch_auprc"] for name in variants],
        color=["#9ca3af", "#60a5fa", "#2563eb", "#0f766e"],
    )
    axes[1, 0].set_ylim(0, 1)
    axes[1, 0].set_ylabel("Pooled branch AUPRC")
    axes[1, 0].set_title("C  Ablation on held-out windows")

    pass_fail = payload["heldout_pass_fail"]
    criteria = [
        key for key in pass_fail if key != "all_confirmatory_criteria"
    ]
    axes[1, 1].barh(
        [key.replace("_", " ") for key in criteria],
        np.ones(len(criteria)),
        color=[
            "#15803d" if pass_fail[key]["passed"] else "#b91c1c"
            for key in criteria
        ],
    )
    axes[1, 1].set_xlim(0, 1)
    axes[1, 1].set_xticks([])
    axes[1, 1].set_title("D  Pre-registered criteria")
    fig.savefig(args.figure, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
