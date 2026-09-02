"""V22 Phase 3 schematic: loose vs tight junction fragment.

Draws, around one copy/flank junction (J = copy2_end), the two windows that the
frozen wording "junction fragment" collapses:

- loose  (junction-crossing): insert [s, s+210) contains J  -> s in [J-210, J);
- tight (placement-resolving): R1 fully in the copy and R2 fully in the flank
  -> s in [J-110, J-100].

Output: results/kmer_sphere_v22_junction_windows.png
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

OUT = "results/kmer_sphere_v22_junction_windows.png"
J = 0.0  # junction x-coordinate


def _fragment(ax, s: float, y: float, label: str) -> None:
    """Draw one paired fragment [s, s+210) with R1/R2 and the 10 bp gap."""
    h = 0.32
    ax.add_patch(
        Rectangle((s, y), 100, h, facecolor="#9ECAE1", edgecolor="#555555", lw=0.8)
    )
    ax.add_patch(
        Rectangle((s + 110, y), 100, h, facecolor="#A1D99B", edgecolor="#555555", lw=0.8)
    )
    ax.plot([s + 100, s + 110], [y + h / 2, y + h / 2], color="#555555", lw=0.8, ls=":")
    ax.text(s + 50, y + h / 2, "R1", ha="center", va="center", fontsize=8)
    ax.text(s + 160, y + h / 2, "R2", ha="center", va="center", fontsize=8)
    ax.text(-240, y + h / 2, label, ha="left", va="center", fontsize=9)


fig, ax = plt.subplots(figsize=(11.5, 4.6))

# --- top: PathLanguage bar (copy | flank) ---
bar_y, bar_h = 1.05, 0.42
ax.add_patch(Rectangle((-260, bar_y), 260, bar_h, facecolor="#4C78A8", edgecolor="none"))
ax.add_patch(Rectangle((0, bar_y), 115, bar_h, facecolor="#54A24B", edgecolor="none"))
ax.axvline(J, color="#D62728", ls="--", lw=1.5)
ax.text(J, bar_y + bar_h + 0.18, "J = copy2_end", color="#D62728", ha="center", fontsize=9)
ax.text(-130, bar_y + bar_h / 2, "copy2 (repeat)", ha="center", va="center", color="white", fontsize=9.5)
ax.text(58, bar_y + bar_h / 2, "unique flank", ha="center", va="center", color="white", fontsize=9.5)

# --- window bands ---
loose_y, loose_h = 0.42, 0.34
ax.add_patch(Rectangle((-210, loose_y), 210, loose_h, facecolor="#FFF2AE", edgecolor="#E0C000", lw=0.9))
ax.add_patch(Rectangle((-110, loose_y), 10, loose_h, facecolor="#D62728", edgecolor="none"))
ax.text(-160, loose_y + loose_h / 2, "loose  [J−210, J)  210 bp", ha="center", va="center", fontsize=9)
ax.annotate(
    "tight [J−110, J−100]  11 bp",
    xy=(-105, loose_y + loose_h / 2),
    xytext=(-60, 0.12),
    fontsize=8.5,
    color="#B01B1B",
    ha="center",
    arrowprops=dict(arrowstyle="->", color="#B01B1B", lw=0.9),
)

# --- two example fragments ---
_fragment(ax, s=-200, y=-0.55, label="loose, NOT resolving:")
_fragment(ax, s=-110, y=-1.45, label="tight, resolving:")
ax.text(8, -0.55 + 0.16, "R2 straddles J\n(part copy / part flank)", ha="left", va="center", fontsize=8, color="#333333")
ax.text(8, -1.45 + 0.16, "R1 in copy, R2 in flank\n-> insert geometry pins copy", ha="left", va="center", fontsize=8, color="#333333")

ax.set_xlim(-240, 120)
ax.set_ylim(-1.9, 1.9)
ax.set_yticks([])
ax.set_xticks(range(-240, 121, 30))
ax.set_xlabel("template (forward) coordinate, bp — J at 0", fontsize=9)
for spine in ("top", "right", "left"):
    ax.spines[spine].set_visible(False)
ax.set_title("V22 depth-3 arm: junction-crossing (loose) vs placement-resolving (tight)", fontsize=11)

fig.tight_layout()
fig.savefig(OUT, dpi=150)
print(OUT)
