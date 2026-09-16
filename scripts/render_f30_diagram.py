"""Render the F30 assembly-optimization explainer diagram to PNG."""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, FancyArrowPatch

fig, ax = plt.subplots(figsize=(14, 9.5))
ax.set_xlim(0, 14)
ax.set_ylim(0, 9.5)
ax.axis("off")

BLUE = "#2f6f9f"
GREY = "#9a9a9a"
RED = "#c0392b"
GREEN = "#1e8449"

# ---------------- TOP: the de Bruijn graph ----------------
ax.text(0.6, 9.15, "de Bruijn graph: nodes = k-mers, edges = 1bp shift", fontsize=15, weight="bold", color="#222")

nodes = {
    "A": (1.5, 7.4),
    "B": (3.6, 7.4),
    "C": (5.7, 7.4),
    "D": (6.9, 8.4),
    "X": (6.9, 6.4),
}
for name, (x, y) in nodes.items():
    ax.add_patch(Circle((x, y), 0.34, fc=BLUE, ec="white", zorder=3))
    ax.text(x, y, name, ha="center", va="center", color="white", fontsize=14, weight="bold", zorder=4)

edges = [("A", "B"), ("B", "C"), ("C", "D"), ("C", "X")]
for a, b in edges:
    (x1, y1), (x2, y2) = nodes[a], nodes[b]
    ax.add_patch(FancyArrowPatch((x1 + 0.32, y1), (x2 - 0.32, y2), arrowstyle="-|>", mutation_scale=18, color="#555", lw=2, zorder=2))

ax.text(3.6, 7.95, "indeg=1\noutdeg=1\n(internal)", ha="center", va="bottom", fontsize=10.5, color="#333")
ax.text(5.7, 7.95, "outdeg=2\n(branch)", ha="center", va="bottom", fontsize=10.5, color=RED)
ax.text(7.0, 5.15, "unitig = chain of internal nodes\n(indeg=1 AND outdeg=1)", ha="center", fontsize=12, color="#222")
ax.plot([1.5, 3.6, 5.7], [7.06, 7.06, 7.06], color=GREEN, lw=0, zorder=1)  # noop anchor

# ---------------- BOTTOM-LEFT: OLD ----------------
old = FancyBboxPatch((0.7, 0.7), 5.9, 3.9, boxstyle="round,pad=0.12", fc="#fdf0ee", ec=RED, lw=2)
ax.add_patch(old)
ax.text(3.65, 4.25, "OLD  (wasteful)", ha="center", fontsize=14, weight="bold", color=RED)

# many small set/list icons
import numpy as np
for i in range(6):
    for j in range(3):
        x = 1.1 + j * 0.75 + i * 0.04
        y = 2.6 + i * 0.22
        ax.add_patch(FancyBboxPatch((x, y), 0.6, 0.16, boxstyle="round,pad=0.03", fc=GREY, ec="#666", lw=0.7))
ax.text(3.65, 3.35, "18,000,000 sets  +  18,000,000 lists\nbuilt then thrown away", ha="center", fontsize=11.5, color="#333")
ax.plot([1.7, 5.6], [3.62, 2.35], color=RED, lw=4, alpha=0.85)
ax.text(3.65, 1.25, "76.5%  of assembly time", ha="center", fontsize=13, weight="bold", color=RED)

# ---------------- BOTTOM-RIGHT: NEW ----------------
new = FancyBboxPatch((7.4, 0.7), 5.9, 3.9, boxstyle="round,pad=0.12", fc="#eef8f1", ec=GREEN, lw=2)
ax.add_patch(new)
ax.text(10.35, 4.25, "NEW  (fixed)", ha="center", fontsize=14, weight="bold", color=GREEN)
ax.text(10.35, 3.45, "indeg[y] += 1\noutdeg[x] += 1", ha="center", va="center", fontsize=13, family="monospace",
        bbox=dict(fc="white", ec=GREEN, lw=1.5, boxstyle="round,pad=0.3"))
ax.text(10.35, 2.15, "only count — no sets, no lists", ha="center", fontsize=11.5, color="#333")
ax.text(10.35, 1.25, "2.16x  faster", ha="center", fontsize=13, weight="bold", color=GREEN)

plt.tight_layout(pad=0.6)
out = "docs/production-f30-assembly-optimization.png"
plt.savefig(out, dpi=160, bbox_inches="tight", facecolor="white")
print(f"wrote {out}")
