#!/usr/bin/env python3
"""Summarize and plot the preregistered k-mer sphere v3 validation."""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from summarize_unitig_bubble import wilson_interval


METHODS = ("external_pangenome", "reference_free_unitig")
METHOD_LABELS = {
    "external_pangenome": "External pangenome",
    "reference_free_unitig": "Reference-free unitig",
}
METHOD_COLORS = {
    "external_pangenome": "#0072B2",
    "reference_free_unitig": "#E69F00",
}
CONDITIONS = (
    ("major20_minor0_e002", "20× / 0×\n0.2% error"),
    ("major15_minor5_e002", "20× / 5×\n0.2% error"),
    ("major95_minor5_e010", "100× / 5×\n1% error"),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("results/kmer_sphere_v3_heldout.json"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/kmer_sphere_v3_summary.json"),
    )
    parser.add_argument(
        "--figure",
        type=Path,
        default=Path("results/kmer_sphere_v3_summary"),
    )
    parser.add_argument("--seed", type=int, default=20260804)
    return parser.parse_args()


def bootstrap_mean_ci(
    values: list[float],
    rng: np.random.Generator,
    draws: int = 10_000,
) -> list[float] | None:
    if not values:
        return None
    array = np.asarray(values, dtype=float)
    indices = rng.integers(0, len(array), size=(draws, len(array)))
    means = array[indices].mean(axis=1)
    return [
        float(np.quantile(means, 0.025)),
        float(np.quantile(means, 0.975)),
    ]


def paired_bootstrap(
    left: list[float],
    right: list[float],
    rng: np.random.Generator,
    draws: int = 10_000,
) -> dict:
    if len(left) != len(right) or not left:
        raise ValueError("Paired bootstrap requires equal non-empty vectors")
    differences = np.asarray(left, dtype=float) - np.asarray(right, dtype=float)
    indices = rng.integers(0, len(differences), size=(draws, len(differences)))
    means = differences[indices].mean(axis=1)
    return {
        "n_paired_libraries": len(differences),
        "mean_difference": float(np.mean(differences)),
        "paired_library_bootstrap_95_ci": [
            float(np.quantile(means, 0.025)),
            float(np.quantile(means, 0.975)),
        ],
        "individual_differences": differences.tolist(),
    }


def condition_key(row: dict) -> str:
    return row["library_id"].rsplit("_r", 1)[0].removeprefix("heldout_")


def truth_assignment(row: dict) -> float:
    return float(np.mean([locus["assignment_coverage"] for locus in row["loci"]]))


def summarize_group(rows: list[dict], rng: np.random.Generator) -> dict:
    assignment = [truth_assignment(row) for row in rows]
    pair_assignment = [row["assigned_pair_fraction"] for row in rows]
    retention_rows = [
        row for row in rows if row["bubble_retention"] is not None
    ]
    retained = sum(row["retained_loci"] for row in retention_rows)
    ceiling = sum(row["ceiling_positive_loci"] for row in retention_rows)
    calls = sum(row["sample_call"] for row in rows)
    abundance = [
        row["alternate_fraction_cv"]
        for row in rows
        if row["minor_coverage"] > 0
        and row["alternate_fraction_cv"] is not None
    ]
    bandwidth = [
        row["band_width_cv"]
        for row in rows
        if row["minor_coverage"] > 0 and row["band_width_cv"] is not None
    ]
    false_rates = [
        row["false_bubbles_per_mb"]
        for row in rows
        if row["false_bubbles_per_mb"] is not None
    ]
    return {
        "n_libraries": len(rows),
        "assigned_pair_fraction": {
            "mean": float(np.mean(pair_assignment)),
            "range": [float(min(pair_assignment)), float(max(pair_assignment))],
            "bootstrap_95_ci": bootstrap_mean_ci(pair_assignment, rng),
        },
        "truth_read_assignment_coverage": {
            "mean": float(np.mean(assignment)),
            "range": [float(min(assignment)), float(max(assignment))],
            "bootstrap_95_ci": bootstrap_mean_ci(assignment, rng),
        },
        "ceiling_positive_loci": ceiling,
        "retained_loci": retained,
        "pooled_bubble_retention": retained / ceiling if ceiling else None,
        "sample_calls": {
            "calls": calls,
            "libraries": len(rows),
            "rate": calls / len(rows),
            "wilson_95_ci": wilson_interval(calls, len(rows)),
        },
        "median_abundance_cv": (
            float(np.median(abundance)) if abundance else None
        ),
        "median_band_width_cv": (
            float(np.median(bandwidth)) if bandwidth else None
        ),
        "locus_abstention_rate": float(
            np.mean([row["locus_abstention_rate"] for row in rows])
        ),
        "false_bubbles_per_callable_mb": (
            {
                "median": float(np.median(false_rates)),
                "range": [float(min(false_rates)), float(max(false_rates))],
            }
            if false_rates
            else None
        ),
        "raw_called_chunks": int(sum(row["raw_called_chunks"] for row in rows)),
        "deduplicated_called_loci": int(
            sum(row["deduplicated_called_loci"] for row in rows)
        ),
        "runtime_seconds": {
            "median": float(np.median([row["runtime_seconds"] for row in rows])),
            "range": [
                float(min(row["runtime_seconds"] for row in rows)),
                float(max(row["runtime_seconds"] for row in rows)),
            ],
        },
        "peak_rss_gb": float(max(row["peak_rss_gb"] for row in rows)),
        "bounded_gap_bridges": int(sum(row["bounded_gap_bridges"] for row in rows)),
        "mate_propagations": int(sum(row["mate_propagations"] for row in rows)),
    }


def build_summary(payload: dict, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in payload["libraries"]:
        grouped[(condition_key(row), row["frontend"])].append(row)
    summary = {}
    for condition, _ in CONDITIONS:
        summary[condition] = {
            method: summarize_group(grouped[(condition, method)], rng)
            for method in METHODS
        }

    paired = {}
    metrics = {
        "truth_read_assignment_coverage": truth_assignment,
        "bubble_retention": lambda row: (
            row["bubble_retention"]
            if row["bubble_retention"] is not None
            else 0.0
        ),
        "runtime_seconds": lambda row: row["runtime_seconds"],
        "peak_rss_gb": lambda row: row["peak_rss_gb"],
    }
    for condition, _ in CONDITIONS:
        per_method = {
            method: {
                row["library_id"]: row
                for row in grouped[(condition, method)]
            }
            for method in METHODS
        }
        shared = sorted(
            set(per_method[METHODS[0]]) & set(per_method[METHODS[1]])
        )
        paired[condition] = {}
        selected_metrics = (
            {
                name: function
                for name, function in metrics.items()
                if name != "bubble_retention"
            }
            if condition == "major20_minor0_e002"
            else metrics
        )
        for name, function in selected_metrics.items():
            left = [function(per_method[METHODS[0]][library]) for library in shared]
            right = [function(per_method[METHODS[1]][library]) for library in shared]
            paired[condition][
                f"external_minus_reference_free_{name}"
            ] = paired_bootstrap(left, right, rng)
        if condition == "major20_minor0_e002":
            left = [
                per_method[METHODS[0]][library]["false_bubbles_per_mb"]
                for library in shared
            ]
            right = [
                per_method[METHODS[1]][library]["false_bubbles_per_mb"]
                for library in shared
            ]
            paired[condition][
                "external_minus_reference_free_false_bubbles_per_mb"
            ] = paired_bootstrap(left, right, rng)

    return {
        "schema_version": 1,
        "source": "results/kmer_sphere_v3_heldout.json",
        "independent_unit": "simulated whole-genome library",
        "nested_observation": "truth locus within library",
        "uncertainty": (
            "Wilson intervals for sample calls; descriptive paired-library "
            "bootstrap intervals for continuous metrics (n=3 per condition)"
        ),
        "groups": summary,
        "paired_comparisons": paired,
        "gates": payload["gates"],
        "expand_panel": payload["gates"]["expand_panel"],
    }


def _mean_ci(
    rows: list[dict],
    function,
    rng: np.random.Generator,
) -> tuple[float, list[float]]:
    values = [float(function(row)) for row in rows]
    return float(np.mean(values)), bootstrap_mean_ci(values, rng)


def plot_summary(payload: dict, base: Path, seed: int) -> None:
    skill_scripts = (
        Path.home()
        / ".agents/skills/scientific-visualization/scripts"
    )
    if skill_scripts.is_dir():
        sys.path.insert(0, str(skill_scripts))
    try:
        from figure_export import save_publication_figure
        from style_presets import apply_publication_style

        apply_publication_style("default")
    except ImportError:
        save_publication_figure = None
        plt.rcParams.update(
            {
                "font.family": "sans-serif",
                "font.size": 8,
                "axes.spines.top": False,
                "axes.spines.right": False,
            }
        )

    rng = np.random.default_rng(seed)
    grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in payload["libraries"]:
        grouped[(condition_key(row), row["frontend"])].append(row)
    figure, axes = plt.subplots(2, 2, figsize=(7.2, 5.8))
    width = 0.32
    offsets = (-width / 2, width / 2)
    x = np.arange(len(CONDITIONS))

    def points_with_mean(ax, values_by_method, ylabel, threshold=None, log=False):
        for offset, method in zip(offsets, METHODS, strict=True):
            for condition_index, values in enumerate(values_by_method[method]):
                if not values:
                    continue
                jitter = np.linspace(-0.035, 0.035, len(values))
                ax.scatter(
                    condition_index + offset + jitter,
                    values,
                    color=METHOD_COLORS[method],
                    marker="o" if method == METHODS[0] else "s",
                    s=18,
                    alpha=0.75,
                    zorder=3,
                )
                mean = float(np.mean(values))
                ci = bootstrap_mean_ci(values, rng)
                ax.errorbar(
                    condition_index + offset,
                    mean,
                    yerr=np.asarray([[mean - ci[0]], [ci[1] - mean]]),
                    color=METHOD_COLORS[method],
                    marker="o" if method == METHODS[0] else "s",
                    markersize=4,
                    capsize=2,
                    linewidth=1,
                    zorder=4,
                )
        if threshold is not None:
            ax.axhline(
                threshold,
                color="#D55E00",
                linestyle="--",
                linewidth=1,
                label=f"Frozen threshold ({threshold:g})",
            )
        if log:
            ax.set_yscale("log")
        ax.set_xticks(x, [label for _, label in CONDITIONS])
        ax.set_ylabel(ylabel)

    assignment = {
        method: [
            [truth_assignment(row) for row in grouped[(condition, method)]]
            for condition, _ in CONDITIONS
        ]
        for method in METHODS
    }
    points_with_mean(
        axes[0, 0],
        assignment,
        "Truth-read assignment coverage",
    )
    axes[0, 0].set_ylim(0, 1.05)

    retention = {
        method: [
            (
                []
                if condition == "major20_minor0_e002"
                else [
                    row["bubble_retention"] or 0.0
                    for row in grouped[(condition, method)]
                ]
            )
            for condition, _ in CONDITIONS
        ]
        for method in METHODS
    }
    points_with_mean(
        axes[0, 1],
        retention,
        "Ceiling bubble retention",
    )
    axes[0, 1].set_ylim(0, 1.05)

    false_rates = {
        method: [
            [
                row["false_bubbles_per_mb"]
                for row in grouped[("major20_minor0_e002", method)]
            ],
            [],
            [],
        ]
        for method in METHODS
    }
    # Plot the negative condition separately so empty positive groups do not
    # enter the uncertainty calculation.
    for offset, method in zip(offsets, METHODS, strict=True):
        values = false_rates[method][0]
        jitter = np.linspace(-0.035, 0.035, len(values))
        axes[1, 0].scatter(
            np.zeros(len(values)) + offset + jitter,
            values,
            color=METHOD_COLORS[method],
            marker="o" if method == METHODS[0] else "s",
            s=18,
            alpha=0.75,
        )
        mean = float(np.mean(values))
        ci = bootstrap_mean_ci(values, rng)
        axes[1, 0].errorbar(
            offset,
            mean,
            yerr=np.asarray([[mean - ci[0]], [ci[1] - mean]]),
            color=METHOD_COLORS[method],
            marker="o" if method == METHODS[0] else "s",
            capsize=2,
        )
    axes[1, 0].axhline(0.5, color="#D55E00", linestyle="--", linewidth=1)
    axes[1, 0].set_yscale("log")
    axes[1, 0].set_xticks([0], [CONDITIONS[0][1]])
    axes[1, 0].set_ylabel("False bubbles per callable Mb (log)")

    abundance = {
        method: [
            (
                []
                if condition == "major20_minor0_e002"
                else [
                    row["alternate_fraction_cv"]
                    for row in grouped[(condition, method)]
                ]
            )
            for condition, _ in CONDITIONS
        ]
        for method in METHODS
    }
    points_with_mean(
        axes[1, 1],
        abundance,
        "Across-locus abundance CV",
        threshold=0.5,
    )
    axes[1, 1].set_ylim(0, 0.9)

    for label, ax in zip("ABCD", axes.ravel(), strict=True):
        ax.text(
            -0.14,
            1.04,
            label,
            transform=ax.transAxes,
            fontsize=10,
            fontweight="bold",
            va="top",
        )
    handles = [
        plt.Line2D(
            [0],
            [0],
            color=METHOD_COLORS[method],
            marker="o" if method == METHODS[0] else "s",
            linestyle="none",
            label=METHOD_LABELS[method],
        )
        for method in METHODS
    ]
    figure.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=2,
        frameon=False,
    )
    figure.suptitle(
        "Whole-genome k-mer sphere v3 held-out validation (n=3 libraries/condition)",
        y=1.045,
        fontsize=9,
    )
    base.parent.mkdir(parents=True, exist_ok=True)
    if save_publication_figure is not None:
        save_publication_figure(
            figure,
            base,
            formats=["pdf", "png"],
            dpi=300,
        )
    else:
        figure.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
        figure.savefig(base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    args = parse_args()
    payload = json.loads(args.input.read_text())
    summary = build_summary(payload, args.seed)
    args.output.write_text(json.dumps(summary, indent=2) + "\n")
    plot_summary(payload, args.figure, args.seed)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
