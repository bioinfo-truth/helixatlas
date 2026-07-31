#!/usr/bin/env python3
"""Summarize and plot the preregistered k-mer sphere v4 validation."""

from __future__ import annotations

import argparse
import json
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
    ("major15_minor5_e002", "15× / 5×\n0.2% error"),
    ("major100_minor0_e010", "100× / 0×\n1% error"),
    ("major95_minor5_e010", "95× / 5×\n1% error"),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--development",
        type=Path,
        default=Path("results/kmer_sphere_v4_development.json"),
    )
    parser.add_argument(
        "--heldout",
        type=Path,
        default=Path("results/kmer_sphere_v4_heldout.json"),
    )
    parser.add_argument(
        "--paralog",
        type=Path,
        default=Path("results/kmer_sphere_v4_paralog_diagnostic.json"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/kmer_sphere_v4_summary.json"),
    )
    parser.add_argument(
        "--figure",
        type=Path,
        default=Path("results/kmer_sphere_v4_summary"),
    )
    return parser.parse_args()


def condition_key(row: dict) -> str:
    return row["library_id"].rsplit("_r", 1)[0].removeprefix("heldout_")


def summarize_group(rows: list[dict], selected: str) -> dict:
    if not rows:
        raise ValueError("Every preregistered condition/frontend group is required")
    ablations = [row["ablations"][selected] for row in rows]
    calls = sum(bool(row["sample_call"]) for row in ablations)
    rates = [
        float(row["branch_signatures_per_callable_mb"]) for row in ablations
    ]
    retained = sum(int(row["retained_loci"]) for row in ablations)
    ceiling = sum(int(row["ceiling_positive_loci"]) for row in ablations)
    fraction_errors = [
        float(row["absolute_fraction_error"])
        for row in ablations
        if row["absolute_fraction_error"] is not None
    ]
    abundance_cvs = [
        float(row["abundance_cv"])
        for row in ablations
        if row["abundance_cv"] is not None
    ]
    shared_fractions = [
        float(row["shared_fraction"])
        for row in ablations
        if row["shared_fraction"] is not None
    ]
    return {
        "n_libraries": len(rows),
        "sample_calls": {
            "calls": calls,
            "libraries": len(rows),
            "rate": calls / len(rows),
            "wilson_95_ci": wilson_interval(calls, len(rows)),
        },
        "branch_signatures_per_callable_mb": {
            "median": float(np.median(rates)),
            "range": [float(min(rates)), float(max(rates))],
            "per_library": rates,
        },
        "ceiling_positive_loci": ceiling,
        "retained_loci": retained,
        "pooled_retention": retained / ceiling if ceiling else None,
        "shared_fraction": {
            "median": float(np.median(shared_fractions)),
            "range": [
                float(min(shared_fractions)),
                float(max(shared_fractions)),
            ],
        }
        if shared_fractions
        else None,
        "median_absolute_fraction_error": (
            float(np.median(fraction_errors)) if fraction_errors else None
        ),
        "median_abundance_cv": (
            float(np.median(abundance_cvs)) if abundance_cvs else None
        ),
        "assigned_pair_fraction": {
            "mean": float(np.mean([row["assigned_pair_fraction"] for row in rows])),
            "range": [
                float(min(row["assigned_pair_fraction"] for row in rows)),
                float(max(row["assigned_pair_fraction"] for row in rows)),
            ],
        },
        "runtime_seconds": {
            "median": float(np.median([row["runtime_seconds"] for row in rows])),
            "range": [
                float(min(row["runtime_seconds"] for row in rows)),
                float(max(row["runtime_seconds"] for row in rows)),
            ],
        },
        "peak_rss_gb": float(max(row["peak_rss_gb"] for row in rows)),
    }


def build_summary(
    development: dict,
    heldout: dict,
    paralog: dict | None = None,
) -> dict:
    selection = development["selection"]
    selected = selection["selected_configuration"]
    heldout_selection = heldout["selection"]
    if selected != heldout_selection["selected_configuration"]:
        raise ValueError("Development and held-out selections do not match")
    if development["panel_sha256"] != heldout["panel_sha256"]:
        raise ValueError("Development and held-out panels do not match")

    grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in heldout["libraries"]:
        grouped[(condition_key(row), row["frontend"])].append(row)
    groups = {
        condition: {
            method: summarize_group(grouped[(condition, method)], selected)
            for method in METHODS
        }
        for condition, _ in CONDITIONS
    }
    factorial = {
        row["configuration"]: row for row in selection["factorial"]
    }
    summary = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v4",
        "development_source": "results/kmer_sphere_v4_development.json",
        "heldout_source": "results/kmer_sphere_v4_heldout.json",
        "independent_unit": "complete simulated whole-genome library",
        "nested_observation": "candidate branch or truth locus within library",
        "selected_configuration": selected,
        "selection_advanced_to_heldout": selection["advance_to_heldout"],
        "development_factorial": factorial,
        "heldout_groups": groups,
        "gates": heldout["gates"],
        "all_mandatory_gates_pass": heldout["gates"]["all_pass"],
        "expand_panel": heldout["gates"]["expand_panel"],
        "peak_rss_gb": max(
            float(development["peak_rss_gb"]), float(heldout["peak_rss_gb"])
        ),
    }
    if paralog is not None:
        summary["paralog_diagnostic"] = {
            "source": "results/kmer_sphere_v4_paralog_diagnostic.json",
            "candidate_table_sha256": paralog["candidate_table_sha256"],
            "locked_selection_sha256": paralog["locked_selection_sha256"],
            "libraries": paralog["libraries"],
        }
    return summary


def plot_summary(development: dict, heldout: dict, base: Path) -> None:
    selected = development["selection"]["selected_configuration"]
    factorial = development["selection"]["factorial"]
    grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in heldout["libraries"]:
        grouped[(condition_key(row), row["frontend"])].append(row)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    figure, axes = plt.subplots(2, 2, figsize=(7.4, 5.9))

    # A: C changes the sample rule but not locus rate or retention, so
    # colocated C/no-C configurations are labelled together.
    tradeoff_groups: dict[tuple[float, float, bool], list[dict]] = defaultdict(
        list
    )
    for row in factorial:
        tradeoff_groups[
            (
                row["maximum_negative_branches_per_mb"],
                row["pooled_bubble_retention"],
                row["feasibility"]["pass"],
            )
        ].append(row)
    for (negative_rate, retention, feasible), rows in tradeoff_groups.items():
        axes[0, 0].scatter(
            negative_rate,
            retention,
            color="#009E73" if feasible else "#999999",
            marker="o" if feasible else "x",
            s=28,
            alpha=0.85,
        )
        label = "/".join(row["configuration"] for row in rows)
        axes[0, 0].annotate(
            label,
            (negative_rate, retention),
            xytext=(-4, 3) if negative_rate > 50 else (3, 3),
            textcoords="offset points",
            fontsize=6.5,
            ha="right" if negative_rate > 50 else "left",
            fontweight=(
                "bold"
                if any(row["configuration"] == selected for row in rows)
                else "normal"
            ),
        )
    axes[0, 0].set_xscale("symlog", linthresh=0.05)
    axes[0, 0].set_xlabel("Development max negative branches/Mb")
    axes[0, 0].set_ylabel("Development pooled truth retention")
    axes[0, 0].axhline(0.8, color="#D55E00", linestyle="--", linewidth=0.8)

    x = np.arange(len(CONDITIONS))
    width = 0.32
    offsets = (-width / 2, width / 2)

    # B: selected-configuration rates, showing the frozen negative threshold.
    for offset, method in zip(offsets, METHODS, strict=True):
        for index, (condition, _) in enumerate(CONDITIONS):
            values = [
                row["ablations"][selected]["branch_signatures_per_callable_mb"]
                for row in grouped[(condition, method)]
            ]
            jitter = np.linspace(-0.035, 0.035, len(values))
            axes[0, 1].scatter(
                index + offset + jitter,
                values,
                color=METHOD_COLORS[method],
                marker="o" if method == METHODS[0] else "s",
                s=16,
                alpha=0.75,
            )
            axes[0, 1].plot(
                [index + offset - 0.07, index + offset + 0.07],
                [np.median(values)] * 2,
                color=METHOD_COLORS[method],
                linewidth=1.2,
            )
    axes[0, 1].axhline(0.5, color="#D55E00", linestyle="--", linewidth=0.8)
    axes[0, 1].set_yscale("log")
    axes[0, 1].set_xticks(x, [label for _, label in CONDITIONS])
    axes[0, 1].set_ylabel(f"{selected}: branch signatures/Mb (log)")

    # C: sample calls out of five.
    for offset, method in zip(offsets, METHODS, strict=True):
        calls = [
            sum(
                row["ablations"][selected]["sample_call"]
                for row in grouped[(condition, method)]
            )
            for condition, _ in CONDITIONS
        ]
        axes[1, 0].bar(
            x + offset,
            calls,
            width,
            color=METHOD_COLORS[method],
            alpha=0.85,
            label=METHOD_LABELS[method],
        )
    axes[1, 0].set_xticks(x, [label for _, label in CONDITIONS])
    axes[1, 0].set_ylim(0, 5.3)
    axes[1, 0].set_ylabel("Sample calls (of 5)")

    # D: truth retention in the two positive conditions.
    positive = CONDITIONS[1::2]
    px = np.arange(len(positive))
    for offset, method in zip(offsets, METHODS, strict=True):
        retention = []
        for condition, _ in positive:
            rows = grouped[(condition, method)]
            kept = sum(
                row["ablations"][selected]["retained_loci"] for row in rows
            )
            ceiling = sum(
                row["ablations"][selected]["ceiling_positive_loci"]
                for row in rows
            )
            retention.append(kept / ceiling if ceiling else 0.0)
        axes[1, 1].bar(
            px + offset,
            retention,
            width,
            color=METHOD_COLORS[method],
            alpha=0.85,
        )
    axes[1, 1].axhline(0.9, color="#D55E00", linestyle="--", linewidth=0.8)
    axes[1, 1].axhline(0.8, color="#666666", linestyle=":", linewidth=0.8)
    axes[1, 1].set_xticks(px, [label for _, label in positive])
    axes[1, 1].set_ylim(0, 1.05)
    axes[1, 1].set_ylabel("Pooled ceiling-branch retention")

    for label, axis in zip("ABCD", axes.ravel(), strict=True):
        axis.text(
            -0.13,
            1.04,
            label,
            transform=axis.transAxes,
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
        "K-mer sphere v4 branch-identifiability validation "
        "(held-out n=5/condition)",
        y=1.045,
        fontsize=9,
    )
    base.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    args = parse_args()
    development = json.loads(args.development.read_text())
    heldout = json.loads(args.heldout.read_text())
    paralog = (
        json.loads(args.paralog.read_text()) if args.paralog.is_file() else None
    )
    summary = build_summary(development, heldout, paralog)
    args.output.write_text(json.dumps(summary, indent=2) + "\n")
    plot_summary(development, heldout, args.figure)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
