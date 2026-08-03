#!/usr/bin/env python3
"""Summarize and plot preregistered k-mer sphere v5 validation."""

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


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--development",
        type=Path,
        default=Path("results/kmer_sphere_v5_development.json"),
    )
    parser.add_argument(
        "--heldout",
        type=Path,
        default=Path("results/kmer_sphere_v5_heldout.json"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/kmer_sphere_v5_summary.json"),
    )
    parser.add_argument(
        "--figure",
        type=Path,
        default=Path("results/kmer_sphere_v5_summary"),
    )
    return parser.parse_args()


def condition_key(row: dict) -> str:
    return row["library_id"].rsplit("_r", 1)[0].removeprefix("heldout_")


def summarize_group(rows: list[dict], selected: str) -> dict:
    if not rows:
        raise ValueError("Missing preregistered condition/frontend group")
    ablations = [row["ablations"][selected] for row in rows]
    calls = sum(bool(row["sample_call"]) for row in ablations)
    rates = [float(row["branch_signatures_per_callable_mb"]) for row in ablations]
    retained = sum(int(row["retained_loci"]) for row in ablations)
    ceiling = sum(int(row["ceiling_positive_loci"]) for row in ablations)
    errors = [
        float(row["absolute_fraction_error"])
        for row in ablations
        if row["absolute_fraction_error"] is not None
    ]
    cvs = [
        float(row["abundance_cv"])
        for row in ablations
        if row["abundance_cv"] is not None
    ]
    fractions = [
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
        "retained_loci": retained,
        "ceiling_positive_loci": ceiling,
        "pooled_retention": retained / ceiling if ceiling else None,
        "shared_fraction": {
            "median": float(np.median(fractions)),
            "range": [float(min(fractions)), float(max(fractions))],
        }
        if fractions
        else None,
        "median_absolute_fraction_error": float(np.median(errors)) if errors else None,
        "median_abundance_cv": float(np.median(cvs)) if cvs else None,
        "assigned_pair_fraction": {
            "mean": float(np.mean([row["assigned_pair_fraction"] for row in rows])),
            "range": [
                float(min(row["assigned_pair_fraction"] for row in rows)),
                float(max(row["assigned_pair_fraction"] for row in rows)),
            ],
        },
        "peak_rss_gb": float(max(row["peak_rss_gb"] for row in rows)),
    }


def summarize_control(rows: list[dict], selected: str) -> dict:
    ablations = [row["ablations"][selected] for row in rows]
    return {
        "n_libraries": len(rows),
        "calls": sum(bool(row["sample_call"]) for row in ablations),
        "abstentions": sum(bool(row["sample_abstain"]) for row in ablations),
        "branch_signatures_per_callable_mb": [
            float(row["branch_signatures_per_callable_mb"]) for row in ablations
        ],
    }


def build_summary(development: dict, heldout: dict) -> dict:
    selection = development["selection"]
    selected = selection["selected_configuration"]
    if selected != heldout["selection"]["selected_configuration"]:
        raise ValueError("Development and held-out selections differ")
    if development["panel_sha256"] != heldout["panel_sha256"]:
        raise ValueError("Development and held-out panels differ")
    grouped = defaultdict(list)
    for row in heldout["libraries"]:
        grouped[(condition_key(row), row["frontend"])].append(row)
    groups = {
        condition: {
            method: summarize_group(grouped[(condition, method)], selected)
            for method in METHODS
        }
        for condition, _ in CONDITIONS
    }
    controls = defaultdict(list)
    for row in heldout["mechanism_controls"]:
        controls[(row["mechanism_control"], row["frontend"])].append(row)
    control_summary = {
        name: {
            method: summarize_control(rows, selected)
            for (control, method), rows in controls.items()
            if control == name
        }
        for name in sorted({control for control, _ in controls})
    }
    return {
        "schema_version": 1,
        "experiment": "kmer_sphere_v5",
        "development_source": "results/kmer_sphere_v5_development.json",
        "heldout_source": "results/kmer_sphere_v5_heldout.json",
        "independent_unit": "complete simulated whole-genome library",
        "paired_block": "same library seed across frontends",
        "nested_observation": "candidate path or truth locus within library",
        "selected_configuration": selected,
        "development_factorial": {
            row["configuration"]: row for row in selection["factorial"]
        },
        "heldout_groups": groups,
        "mechanism_controls": control_summary,
        "gates": heldout["gates"],
        "all_mandatory_gates_pass": heldout["gates"]["all_pass"],
        "expand_panel": heldout["gates"]["expand_panel"],
        "peak_rss_gb": max(development["peak_rss_gb"], heldout["peak_rss_gb"]),
    }


def plot_summary(development: dict, heldout: dict, base: Path) -> None:
    selected = development["selection"]["selected_configuration"]
    factorial = development["selection"]["factorial"]
    grouped = defaultdict(list)
    for row in heldout["libraries"]:
        grouped[(condition_key(row), row["frontend"])].append(row)
    controls = defaultdict(list)
    for row in heldout["mechanism_controls"]:
        controls[(row["mechanism_control"], row["frontend"])].append(row)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    figure, axes = plt.subplots(2, 2, figsize=(7.5, 6.0))
    for row in factorial:
        feasible = row["feasibility"]["pass"]
        axes[0, 0].scatter(
            row["maximum_negative_branches_per_mb"],
            row["pooled_bubble_retention"],
            color="#009E73" if feasible else "#999999",
            marker="o" if feasible else "x",
            s=28,
        )
        if row["configuration"] in {selected, "baseline", "P", "PG", "PGLB"}:
            axes[0, 0].annotate(
                row["configuration"],
                (row["maximum_negative_branches_per_mb"], row["pooled_bubble_retention"]),
                xytext=(3, 3),
                textcoords="offset points",
                fontsize=7,
            )
    axes[0, 0].set_xscale("symlog", linthresh=0.05)
    axes[0, 0].axhline(0.8, color="#D55E00", linestyle="--", linewidth=0.8)
    axes[0, 0].set_xlabel("Development max negative paths/Mb")
    axes[0, 0].set_ylabel("Development pooled truth retention")

    x = np.arange(len(CONDITIONS))
    width = 0.32
    offsets = (-width / 2, width / 2)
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
    axes[0, 1].axhline(0.5, color="#D55E00", linestyle="--", linewidth=0.8)
    axes[0, 1].set_yscale("symlog", linthresh=0.05)
    axes[0, 1].set_ylim(bottom=0)
    axes[0, 1].set_xticks(x, [label for _, label in CONDITIONS])
    axes[0, 1].set_ylabel(f"{selected}: path signatures/Mb")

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
        )
    axes[1, 0].set_xticks(x, [label for _, label in CONDITIONS])
    axes[1, 0].set_ylim(0, 5.3)
    axes[1, 0].set_ylabel("Sample calls (of 5)")

    control_names = sorted({name for name, _ in controls})
    cx = np.arange(len(control_names))
    for offset, method in zip(offsets, METHODS, strict=True):
        values = [
            sum(row["ablations"][selected]["sample_call"] for row in controls[(name, method)])
            for name in control_names
        ]
        axes[1, 1].bar(
            cx + offset,
            values,
            width,
            color=METHOD_COLORS[method],
            alpha=0.85,
        )
    axes[1, 1].set_xticks(cx, [name.replace("_", "\n") for name in control_names])
    axes[1, 1].tick_params(axis="x", labelsize=7)
    axes[1, 1].set_ylabel("Mechanism-control calls")
    axes[1, 1].set_ylim(0, max(1.2, axes[1, 1].get_ylim()[1]))

    for label, axis in zip("ABCD", axes.ravel(), strict=True):
        axis.text(-0.13, 1.04, label, transform=axis.transAxes, fontsize=10, fontweight="bold", va="top")
    handles = [
        plt.Line2D(
            [0], [0], color=METHOD_COLORS[method],
            marker="o" if method == METHODS[0] else "s",
            linestyle="none", label=METHOD_LABELS[method]
        )
        for method in METHODS
    ]
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False)
    figure.suptitle("K-mer sphere v5 candidate-path validation (held-out n=5/condition)", y=1.045, fontsize=9)
    base.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    args = parse_args()
    development = json.loads(args.development.read_text())
    heldout = json.loads(args.heldout.read_text())
    summary = build_summary(development, heldout)
    args.output.write_text(json.dumps(summary, indent=2) + "\n")
    plot_summary(development, heldout, args.figure)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
