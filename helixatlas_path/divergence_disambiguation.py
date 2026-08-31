"""Divergence disambiguation for a read against a PathLanguage.

Classifies each mismatch window between a read's literal sequence and the
PathLanguage major path into three cases:

- case-1 unique-coordinate variant: the window's major k-mers all have
  multiplicity 1 (a real variant at a resolvable coordinate);
- case-2 placement ambiguity: the read equals the major path (no sequence
  difference) but its k-mers have multiplicity >=2 — not a sequence event;
- case-3 multi-coordinate variant: the read differs from the major path and
  the window's major k-mers have multiplicity >=2 (a real variant whose
  coordinate is ambiguous).

``classify_read`` returns only case-1 and case-3 windows; case-2 is the
absence of a sequence divergence and is reported separately by the caller.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class DivergenceWindow:
    read_start: int
    read_end: int
    case: int
    max_multiplicity: int

    def label(self) -> str:
        return {1: "unique_coordinate_variant", 3: "multi_coordinate_variant"}[self.case]


def classify_read(
    read_literal: str,
    expected_literal: str,
    forward_positions: list[int],
    major: str,
    index,
    k: int,
) -> list[DivergenceWindow]:
    """Classify the sequence-divergence windows of one read.

    ``read_literal`` is the read's literal sequence (either strand).  It is
    compared to ``expected_literal`` — the exact literal sequence the read
    would carry if unmutated at its known placement — so the comparison is
    orientation-agnostic.  ``forward_positions[i]`` is the forward-major
    coordinate of the read's i-th k-mer start, used to look up the major k-mer
    multiplicity from ``index``.
    """
    if len(read_literal) != len(expected_literal):
        raise ValueError("read and expected literals must have equal length")
    n = len(read_literal) - k + 1
    windows: list[DivergenceWindow] = []
    i = 0
    while i < n:
        if read_literal[i : i + k] == expected_literal[i : i + k]:
            i += 1
            continue
        j = i
        while j < n and read_literal[j : j + k] != expected_literal[j : j + k]:
            j += 1
        multiplicities = [
            index.get(major[pos : pos + k], 1) for pos in forward_positions[i:j]
        ]
        maximum = max(multiplicities, default=1)
        case = 1 if maximum == 1 else 3
        windows.append(DivergenceWindow(i, j - 1, case, maximum))
        i = j
    return windows


def is_placement_ambiguous(
    read_literal: str, forward_positions: list[int], major: str, index, k: int
) -> bool:
    """True when a read has no sequence divergence but overlaps k-mers of
    multiplicity >=2 (case-2 placement ambiguity)."""
    for pos in forward_positions:
        if index.get(major[pos : pos + k], 1) >= 2:
            return True
    return False
