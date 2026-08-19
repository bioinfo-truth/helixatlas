"""Render the publication-style V21g heldout summary figure."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


RESULT = Path("results/kmer_sphere_v21g_heldout_qualification.json")
PNG = Path("figures/kmer_sphere_v21g_heldout_summary.png")
PDF = Path("figures/kmer_sphere_v21g_heldout_summary.pdf")


def _style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8,
        "axes.labelsize": 9,
        "axes.titlesize": 9,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    })


def render() -> None:
    payload = json.loads(RESULT.read_text())
    short = payload["short_summary"]
    long = payload["long_summary"]
    assembler = payload["assembler_summary"]
    blue, orange, green, red, gray = (
        "#0072B2", "#E69F00", "#009E73", "#D55E00", "#777777"
    )
    _style()
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4))

    ax = axes[0, 0]
    labels = ["Overall", "Substitution", "Tandem\nrepeat", "Donor\nsegment"]
    values = [
        short["complete_genome_macro_exact_rate"],
        short["contexts"]["substitution"]["genome_macro_exact_rate"],
        short["contexts"]["tandem_repeat"]["genome_macro_exact_rate"],
        short["contexts"]["donor_segment"]["genome_macro_exact_rate"],
    ]
    bars = ax.bar(labels, values, color=[blue, green, orange, green], edgecolor="black", linewidth=0.5)
    ax.axhline(0.8, color=red, linestyle="--", linewidth=1)
    ax.set(ylim=(0, 1.08), ylabel="Complete-observability exact rate", title="Exact local-path recovery")
    ax.text(2.55, 0.815, "overall gate 0.80", color=red, fontsize=6, ha="right", va="bottom")
    ax.bar_label(bars, labels=[f"{value:.1%}" for value in values], padding=2, fontsize=7)

    ax = axes[0, 1]
    x = np.arange(2)
    width = 0.34
    correct = [long["narrow_correct_genome_macro_recovery"], long["wide_correct_genome_macro_recovery"]]
    broken = [long["narrow_broken_genome_macro_recovery"], long["wide_broken_genome_macro_recovery"]]
    ax.bar(x - width / 2, correct, width, label="Correct links", color=blue, edgecolor="black", linewidth=0.5)
    ax.bar(x + width / 2, broken, width, label="Broken links", color=orange, hatch="//", edgecolor="black", linewidth=0.5)
    ax.set(xticks=x, xticklabels=["Narrow insert", "Wide insert"], ylim=(0, 0.65), ylabel="Truth-containing H1 recovery", title="Paired-witness effect")
    ax.legend(frameon=False)
    ax.text(0, 0.57, "Δ +33.3 pp\np = 0.031", ha="center", va="top", fontsize=7)
    ax.text(1, 0.57, "Δ −11.1 pp", ha="center", va="top", fontsize=7, color=red)

    ax = axes[1, 0]
    accessions = list(short["per_genome"])
    complete = [short["per_genome"][name]["complete_exact_rate"] for name in accessions]
    natural = [short["per_genome"][name]["natural_exact_rate"] for name in accessions]
    x = np.arange(len(accessions))
    ax.bar(x, complete, color=blue, alpha=0.85, label="Complete subset")
    ax.scatter(x, natural, color=orange, marker="D", s=22, zorder=3, label="Natural sampling")
    ax.axhline(0.8, color=red, linestyle="--", linewidth=1)
    ax.set(xticks=x, xticklabels=[name.replace("GCF_", "") for name in accessions], ylim=(0, 1.08), ylabel="Exact rate", title="Genome-level generalization")
    ax.tick_params(axis="x", rotation=35)
    ax.legend(frameon=False, ncol=2, loc="upper right")

    ax = axes[1, 1]
    labels = ["HelixAtlas\ncomplete exact", "HelixAtlas\nnatural exact", "MEGAHIT\ntruth contained"]
    values = [short["complete_genome_macro_exact_rate"], short["natural_genome_macro_exact_rate"], assembler["positive_truth_contained_rate"]]
    bars = ax.bar(labels, values, color=[blue, blue, gray], hatch=["", "..", "//"], edgecolor="black", linewidth=0.5)
    ax.set(ylim=(0, 1.08), ylabel="Recovery rate", title="Descriptive assembler comparison")
    ax.bar_label(bars, labels=[f"{value:.1%}" for value in values], padding=2, fontsize=7)
    ax.text(0.98, 0.95, "Different output definitions; comparison is descriptive", transform=ax.transAxes, fontsize=6, color=gray, ha="right", va="top")

    for label, ax in zip("ABCD", axes.flat, strict=True):
        ax.text(0.01, 0.99, label, transform=ax.transAxes, fontweight="bold", fontsize=10, va="top")
    fig.suptitle("V21g genome-disjoint heldout qualification: core endpoints pass, wide-insert boundary fails", fontsize=10, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.97), h_pad=2.0, w_pad=1.8)
    PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG, dpi=300, bbox_inches="tight")
    fig.savefig(PDF, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    render()
