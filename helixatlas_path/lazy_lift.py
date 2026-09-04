"""Lazy occurrence-lift — place reads on a collapsed cycle without materializing
the global occurrence graph.

The weighted sphere keeps every distinct k-mer as ONE node, so a tandem repeat
collapses into a cycle.  Placement of a read that lands on that cycle is
ambiguous (which copy?).  The lazy lift resolves it only when needed and only
locally:

- **detect** the cycle (k-mers whose occurrence-flow ratio to a unique
  reference exceeds 1);
- **lift** one cycle k-mer into its per-copy positions (transient, scoped to
  that k-mer, built on demand and discarded);
- **place** by propagating a unique anchor's coordinate through the paired-link
  insert offset (long edge) to select one occurrence;
- **discard** — nothing is stored on the graph, so the global occurrence graph
  is never materialized.

The repeat unit's internal order (k-mer -> offset within the unit) is an input;
it comes from the short-edge walk of the cycle (the existing sphere-automaton /
repeat-state machinery), not from this module.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Placement:
    kind: str  # "flank" (unique anchor) or "repeat"
    occurrence: int | None  # 0-based copy index; None when not a repeat / ambiguous
    resolved: bool  # True iff uniquely placed


@dataclass
class LazyOccurrenceLift:
    """Transiently expands a collapsed repeat cycle to place reads.

    Parameters describe the local linear frame around ONE repeat cycle:

    - ``cycle_offset``: cycle k-mer -> offset (bp) of that k-mer within the
      repeat unit;
    - ``left_boundary`` / ``right_boundary``: local coordinates where the
      repeat starts / ends (right - left = copy_number * repeat_length);
    - ``left_anchor_pos`` / ``right_anchor_pos``: unique flank k-mer -> local
      coordinate (the anchors whose coordinates are already known).
    """

    cycle_offset: dict[str, int]
    copy_number: int
    repeat_length: int
    left_boundary: int
    left_anchor_pos: dict[str, int] = field(default_factory=dict)
    right_anchor_pos: dict[str, int] = field(default_factory=dict)

    def occurrences(self, kmer: str) -> list[int]:
        """Lift one cycle k-mer into its per-copy local positions (transient).

        Returns the ``copy_number`` local coordinates where ``kmer`` sits, one
        per copy.  An empty list means the k-mer is not on this cycle.
        """
        offset = self.cycle_offset.get(kmer)
        if offset is None:
            return []
        return [
            self.left_boundary + c * self.repeat_length + offset
            for c in range(self.copy_number)
        ]

    def place(
        self,
        kmer: str,
        partner: str | None = None,
        partner_offset: int = 0,
    ) -> Placement:
        """Place ``kmer`` to one occurrence, or abstain when ambiguous.

        ``partner`` is the k-mer at the other end of a paired link; a positive
        ``partner_offset`` means the partner sits that many bp downstream of
        ``kmer`` (R1 -> R2 is +110), negative means upstream (R2 -> R1 is -110).

        A repeat k-mer with no uniquely-anchored partner has ``copy_number``
        candidates and abstains.  A partner inside a unique flank propagates its
        coordinate through the offset to select exactly one occurrence.
        """
        if kmer in self.left_anchor_pos or kmer in self.right_anchor_pos:
            return Placement("flank", None, True)
        occurrences = self.occurrences(kmer)
        if not occurrences:
            return Placement("repeat", None, False)
        if partner is None:
            return Placement("repeat", None, False)
        partner_pos = self.left_anchor_pos.get(partner)
        if partner_pos is None:
            partner_pos = self.right_anchor_pos.get(partner)
        if partner_pos is None:
            return Placement("repeat", None, False)
        kmer_pos = partner_pos - partner_offset
        occ = (kmer_pos - self.left_boundary) // self.repeat_length
        if 0 <= occ < self.copy_number and kmer_pos in occurrences:
            return Placement("repeat", occ, True)
        return Placement("repeat", None, False)


def detect_cycle(weight, reference_kmer: str, threshold: float = 1.5) -> set[str]:
    """Detect repeat-cycle k-mers by occurrence-flow ratio to a unique reference.

    ``weight`` is a mapping k-mer -> occurrence count (e.g. ``WeightedSphere``);
    the ratio to ``reference_kmer`` (a 1x unique k-mer) cancels coverage and
    leaves the local copy number, so a ratio above ``threshold`` marks a
    repeated (cycle) k-mer.
    """
    ref = weight[reference_kmer]
    if ref <= 0:
        return set()
    return {kmer for kmer, count in weight.items() if count / ref > threshold}
