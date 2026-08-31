"""Oriented occurrence index and segment decomposition for a PathLanguage.

The occurrence index maps a literal k-mer string to how many times it appears
in the sequence being indexed.  It is oriented in the sense that both the
forward k-mer and its reverse complement are natural query keys: a read on
either strand is just a literal string, and its placement multiplicity is the
forward count of that literal.  A genome-wide forward count already contains
both orientations because the reverse complement of every forward k-mer also
appears as a literal forward k-mer at the reverse-complement locus.
"""

from __future__ import annotations

from collections import Counter

KMER = 20
RC_TABLE = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(RC_TABLE)[::-1]


def build_index(contigs: list[str], k: int = KMER, cap: int = 3) -> Counter:
    """Forward occurrence count of every literal k-mer, capped at ``cap``."""
    counts: Counter = Counter()
    for contig in contigs:
        for start in range(len(contig) - k + 1):
            kmer = contig[start : start + k]
            if counts[kmer] < cap:
                counts[kmer] += 1
    return counts


def multiplicity(context: str, index: Counter, k: int = KMER) -> list[int]:
    """Per-position multiplicity (k-mer start positions) within ``context``."""
    return [index[context[start : start + k]] for start in range(len(context) - k + 1)]


def segment_decomposition(
    context: str, index: Counter, k: int = KMER
) -> list[tuple[int, int, int]]:
    """Maximal contiguous runs of equal multiplicity.

    Returns ``(start, end, multiplicity)`` where ``start``/``end`` are inclusive
    k-mer-start coordinates within ``context``.
    """
    values = multiplicity(context, index, k)
    segments: list[tuple[int, int, int]] = []
    start = 0
    while start < len(values):
        end = start + 1
        while end < len(values) and values[end] == values[start]:
            end += 1
        segments.append((start, end - 1, values[start]))
        start = end
    return segments


def max_multiplicity(context: str, index: Counter, k: int = KMER) -> int:
    return max(multiplicity(context, index, k), default=1)


def oriented_count(kmer: str, index: Counter) -> int:
    """Occurrence count of the k-mer plus its reverse complement."""
    return index.get(kmer, 0) + index.get(reverse_complement(kmer), 0)
