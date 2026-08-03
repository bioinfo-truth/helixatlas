#!/usr/bin/env python3
"""Summarize and plot the gate-passing unitig-bubble v2 validation."""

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


TOTAL_COVERAGES = (20, 100)
MINOR_COVERAGES = (0, 1, 5, 10)
ERROR_RATES = (0.002, 0.01)
STRATA = ("low", "medium", "high")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("results/unitig_bubble_v2_validation.json"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/unitig_bubble_v2_matrix_summary.json"),
    )
    parser.add_argument(
        "--figure",
        type=Path,
        default=Path("results/unitig_bubble_v2_matrix.png"),
    )
    return parser.parse_args()


def wilson_interval(successes: int, total: int, z: float = 1.96) -> list[float]:
    """Return a two-sided Wilson score interval for a binomial proportion."""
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


def library_call(rows: list[dict]) -> dict:
    """Apply the frozen sample rule to one simulated library."""
    called = [
        row
        for row in rows
        if row["call"] and row["stratum"] != "conserved"
    ]
    fractions = np.asarray(
        [row["evidence"]["alternate_fraction"] for row in called],
        dtype=float,
    )
    coefficient_of_variation = (
        float(np.std(fractions) / max(np.mean(fractions), 1e-9))
        if len(fractions)
        else math.inf
    )
    return {
        "sample_call": (
            len(called) >= 3 and coefficient_of_variation <= 0.50
        ),
        "called_nonconserved_windows": len(called),
        "alternate_fraction_cv": (
            coefficient_of_variation
            if math.isfinite(coefficient_of_variation)
            else None
        ),
    }


def condition_key(total: int, minor: int, error: float) -> str:
    return f"T{total}_m{minor}_e{error:g}"


def summarize_matrix(observations: list[dict]) -> dict:
    """Summarize window-, sample-, stratum-, and abundance-level outcomes."""
    conditions: dict[str, dict] = {}
    strata: dict[str, dict] = {}
    abundance_points: list[dict] = []

    for total in TOTAL_COVERAGES:
        for minor in MINOR_COVERAGES:
            for error in ERROR_RATES:
                rows = [
                    row
                    for row in observations
                    if row["total_coverage"] == total
                    and row["minor_coverage"] == minor
                    and row["error_rate"] == error
                ]
                positives = [row for row in rows if row["truth_positive"]]
                negatives = [row for row in rows if not row["truth_positive"]]
                true_calls = [row for row in positives if row["call"]]
                false_calls = [row for row in negatives if row["call"]]
                grouped_libraries: dict[int, list[dict]] = defaultdict(list)
                for row in rows:
                    grouped_libraries[row["replicate"]].append(row)
                library_records = [
                    {
                        "replicate": replicate,
                        **library_call(group),
                    }
                    for replicate, group in sorted(grouped_libraries.items())
                ]
                sample_successes = sum(
                    record["sample_call"] for record in library_records
                )
                expected_fraction = minor / total
                fractions = [
                    row["evidence"]["alternate_fraction"]
                    for row in true_calls
                ]
                median_fraction = (
                    float(np.median(fractions)) if fractions else None
                )
                key = condition_key(total, minor, error)
                conditions[key] = {
                    "total_coverage": total,
                    "minor_coverage": minor,
                    "error_rate": error,
                    "positive_windows": len(positives),
                    "true_calls": len(true_calls),
                    "branch_recall": (
                        len(true_calls) / len(positives)
                        if positives
                        else None
                    ),
                    "branch_recall_observation_level_wilson_95_ci": (
                        wilson_interval(len(true_calls), len(positives))
                        if positives
                        else None
                    ),
                    "negative_windows": len(negatives),
                    "false_calls": len(false_calls),
                    "false_bubble_rate": (
                        len(false_calls) / len(negatives)
                        if negatives
                        else None
                    ),
                    "false_bubble_observation_level_wilson_95_ci": (
                        wilson_interval(len(false_calls), len(negatives))
                        if negatives
                        else None
                    ),
                    "positive_abstention_rate": (
                        1 - len(true_calls) / len(positives)
                        if positives
                        else None
                    ),
                    "called_libraries": int(sample_successes),
                    "libraries": len(library_records),
                    "sample_call_rate": (
                        sample_successes / len(library_records)
                    ),
                    "sample_call_library_level_wilson_95_ci": wilson_interval(
                        sample_successes,
                        len(library_records),
                    ),
                    "expected_alternate_fraction": expected_fraction,
                    "median_called_alternate_fraction": median_fraction,
                    "median_fraction_bias": (
                        median_fraction - expected_fraction
                        if median_fraction is not None
                        else None
                    ),
                    "library_records": library_records,
                }
                if minor > 0:
                    abundance_points.append(
                        {
                            "condition": key,
                            "total_coverage": total,
                            "minor_coverage": minor,
                            "error_rate": error,
                            "expected": expected_fraction,
                            "estimated_median": median_fraction,
                            "called_windows": len(true_calls),
                        }
                    )

    for stratum in STRATA:
        for total in TOTAL_COVERAGES:
            for minor in (1, 5, 10):
                for error in ERROR_RATES:
                    rows = [
                        row
                        for row in observations
                        if row["total_coverage"] == total
                        and row["minor_coverage"] == minor
                        and row["error_rate"] == error
                        and row["stratum"] == stratum
                    ]
                    calls = sum(row["call"] for row in rows)
                    key = (
                        f"{stratum}_"
                        f"{condition_key(total, minor, error)}"
                    )
                    strata[key] = {
                        "stratum": stratum,
                        "total_coverage": total,
                        "minor_coverage": minor,
                        "error_rate": error,
                        "called_windows": int(calls),
                        "windows": len(rows),
                        "recall": calls / len(rows),
                    }

    all_negatives = [
        row for row in observations if not row["truth_positive"]
    ]
    all_positives = [
        row for row in observations if row["truth_positive"]
    ]
    return {
        "conditions": conditions,
        "strata": strata,
        "abundance_points": abundance_points,
        "aggregate": {
            "observations": len(observations),
            "positive_windows": len(all_positives),
            "negative_windows": len(all_negatives),
            "false_calls": int(sum(row["call"] for row in all_negatives)),
            "false_bubble_rate": (
                sum(row["call"] for row in all_negatives)
                / len(all_negatives)
            ),
        },
    }


def formal_intervals(payload: dict) -> dict:
    """Add binomial uncertainty that was not in the raw validation output."""
    summary = payload["heldout_summaries"]["self_unitig"]
    confusion = summary["confusion"]
    selected = payload["selected_configs"]["self_unitig"]
    formal_rows = [
        row
        for row in payload["observations"]
        if row["split"] == "heldout"
        and row["method"] == "self_unitig"
        and row["config"] == selected
    ]
    medium_high = [
        row
        for row in formal_rows
        if row["minor_coverage"] == 5
        and row["stratum"] in {"medium", "high"}
    ]
    conserved = [
        row
        for row in formal_rows
        if row["minor_coverage"] == 5
        and row["stratum"] == "conserved"
    ]
    return {
        "branch_recall": {
            "successes": confusion["tp"],
            "total": confusion["tp"] + confusion["fn"],
            "observation_level_wilson_95_ci": wilson_interval(
                confusion["tp"],
                confusion["tp"] + confusion["fn"],
            ),
            "warning": (
                "Windows are nested within libraries; this interval is "
                "descriptive and is not a library-level generalization "
                "interval."
            ),
        },
        "specificity": {
            "successes": confusion["tn"],
            "total": confusion["tn"] + confusion["fp"],
            "observation_level_wilson_95_ci": wilson_interval(
                confusion["tn"],
                confusion["tn"] + confusion["fp"],
            ),
            "warning": (
                "Windows are nested within libraries; this interval is "
                "descriptive and is not a library-level generalization "
                "interval."
            ),
        },
        "sample_detection_20x_5x": {
            "successes": summary["sample_calls"]["5"]["calls"],
            "total": summary["sample_calls"]["5"]["libraries"],
            "library_level_wilson_95_ci": wilson_interval(
                summary["sample_calls"]["5"]["calls"],
                summary["sample_calls"]["5"]["libraries"],
            ),
        },
        "medium_high_recall": {
            "successes": int(sum(row["call"] for row in medium_high)),
            "total": len(medium_high),
            "observation_level_wilson_95_ci": wilson_interval(
                int(sum(row["call"] for row in medium_high)),
                len(medium_high),
            ),
            "warning": (
                "Windows are nested within libraries; this interval is "
                "descriptive and is not a library-level generalization "
                "interval."
            ),
        },
        "conserved_false_bubble_rate": {
            "false_calls": int(sum(row["call"] for row in conserved)),
            "total": len(conserved),
            "library_level_wilson_95_ci": wilson_interval(
                int(sum(row["call"] for row in conserved)),
                len(conserved),
            ),
        },
    }


def plot_matrix(summary: dict, output: Path) -> None:
    """Create a compact four-panel stress-matrix figure."""
    row_conditions = [
        (20, 1),
        (20, 5),
        (20, 10),
        (100, 1),
        (100, 5),
        (100, 10),
    ]
    labels = [f"{total}× / {minor}×" for total, minor in row_conditions]
    recall = np.asarray(
        [
            [
                summary["conditions"][
                    condition_key(total, minor, error)
                ]["branch_recall"]
                for error in ERROR_RATES
            ]
            for total, minor in row_conditions
        ],
        dtype=float,
    )
    sample = np.asarray(
        [
            [
                summary["conditions"][
                    condition_key(total, minor, error)
                ]["sample_call_rate"]
                for error in ERROR_RATES
            ]
            for total, minor in row_conditions
        ],
        dtype=float,
    )

    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.titlesize": 11,
            "axes.labelsize": 9,
        }
    )
    figure, axes = plt.subplots(2, 2, figsize=(11, 8.2))
    for axis, matrix, title in (
        (axes[0, 0], recall, "A  Local-branch recall"),
        (axes[0, 1], sample, "B  Sample detection"),
    ):
        image = axis.imshow(matrix, vmin=0, vmax=1, cmap="viridis")
        axis.set_xticks(range(len(ERROR_RATES)))
        axis.set_xticklabels(["0.2%", "1.0%"])
        axis.set_yticks(range(len(labels)))
        axis.set_yticklabels(labels)
        axis.set_xlabel("Per-base sequencing error")
        axis.set_ylabel("Total / minor coverage")
        axis.set_title(title, loc="left", fontweight="bold")
        for row in range(matrix.shape[0]):
            for column in range(matrix.shape[1]):
                value = matrix[row, column]
                color = "white" if value < 0.55 else "black"
                axis.text(
                    column,
                    row,
                    f"{value:.2f}",
                    ha="center",
                    va="center",
                    color=color,
                    fontweight="bold",
                )
        figure.colorbar(image, ax=axis, fraction=0.046, pad=0.04)

    abundance_axis = axes[1, 0]
    markers = {20: "o", 100: "s"}
    colors = {0.002: "#0072B2", 0.01: "#D55E00"}
    for point in summary["abundance_points"]:
        if point["estimated_median"] is None:
            continue
        abundance_axis.scatter(
            point["expected"],
            point["estimated_median"],
            marker=markers[point["total_coverage"]],
            color=colors[point["error_rate"]],
            s=55,
            alpha=0.85,
            edgecolor="white",
            linewidth=0.5,
        )
    abundance_axis.plot(
        [0, 0.52],
        [0, 0.52],
        linestyle="--",
        color="0.35",
        linewidth=1,
        label="Identity",
    )
    abundance_axis.set_xlim(0, 0.52)
    abundance_axis.set_ylim(0, 0.52)
    abundance_axis.set_xlabel("Expected alternate fraction")
    abundance_axis.set_ylabel("Median among called true bubbles")
    abundance_axis.set_title(
        "C  Abundance calibration (calls only)",
        loc="left",
        fontweight="bold",
    )
    for total, marker in markers.items():
        abundance_axis.scatter(
            [],
            [],
            marker=marker,
            color="0.4",
            label=f"{total}× total",
        )
    for error, color in colors.items():
        abundance_axis.scatter(
            [],
            [],
            marker="o",
            color=color,
            label=f"{error * 100:.1f}% error",
        )
    abundance_axis.legend(frameon=False, fontsize=8, ncol=2)

    stratum_axis = axes[1, 1]
    x = np.arange(len(row_conditions))
    for error, linestyle in zip(ERROR_RATES, ("-", "--"), strict=True):
        for stratum, color in zip(
            STRATA,
            ("#009E73", "#E69F00", "#CC79A7"),
            strict=True,
        ):
            values = [
                summary["strata"][
                    f"{stratum}_{condition_key(total, minor, error)}"
                ]["recall"]
                for total, minor in row_conditions
            ]
            stratum_axis.plot(
                x,
                values,
                marker="o",
                markersize=4,
                color=color,
                linestyle=linestyle,
                label=f"{stratum}, {error * 100:.1f}% err",
            )
    stratum_axis.set_xticks(x)
    stratum_axis.set_xticklabels(labels, rotation=35, ha="right")
    stratum_axis.set_ylim(-0.03, 1.03)
    stratum_axis.set_ylabel("Recall")
    stratum_axis.set_title(
        "D  Recall by divergence stratum",
        loc="left",
        fontweight="bold",
    )
    stratum_axis.grid(axis="y", alpha=0.25)
    stratum_axis.legend(frameon=False, fontsize=7, ncol=2)

    figure.suptitle(
        "Unitig-bubble v2 post-gate stress matrix",
        fontsize=14,
        fontweight="bold",
    )
    figure.text(
        0.5,
        0.01,
        (
            "Each cell pools 24 non-conserved windows across 3 simulated "
            "libraries; sample detection requires ≥3 calls and CV ≤0.50. "
            "The matrix is descriptive because it was run only after the "
            "held-out gate passed."
        ),
        ha="center",
        va="bottom",
        fontsize=8,
    )
    figure.tight_layout(rect=(0, 0.045, 1, 0.96))
    output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output, dpi=220, bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    args = parse_args()
    with args.input.open() as handle:
        payload = json.load(handle)
    summary = summarize_matrix(payload["full_matrix_observations"])
    output = {
        "source": str(args.input),
        "heldout_count_intervals": formal_intervals(payload),
        "heldout_v2_gate": payload["heldout_v2_gate"],
        "diagnostic_gaps": payload["diagnostic_gaps"],
        "full_matrix_stage": payload["full_matrix_stage"],
        "full_matrix": summary,
        "interpretation_boundary": (
            "The post-gate matrix is descriptive, not a second "
            "confirmatory data set. Windows are nested within three "
            "simulated libraries per condition."
        ),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w") as handle:
        json.dump(output, handle, indent=2)
        handle.write("\n")
    plot_matrix(summary, args.figure)
    print(f"Wrote {args.output}")
    print(f"Wrote {args.figure}")


if __name__ == "__main__":
    main()
