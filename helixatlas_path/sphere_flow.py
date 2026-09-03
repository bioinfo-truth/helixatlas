"""Sphere-flow copy-number inference (V22 family B / G5).

The collapsed-sequence-graph view: reads are tiled over a PathLanguage window
in contig coordinates, each distinct k-mer is counted once per read, and a
segment's flow ratio to the interior-unique reference recovers its local copy
number.  The frozen G5 tolerance is the *unambiguous-rounding guard*
(``round_unambiguous``): commit ``round(R)`` only when ``R`` is more than
``2*std(R)`` away from every other integer, else abstain.

This module is the reusable form of the Phase 2 runner logic.  Production
callers measure flow from real reads and call ``infer_segments``; the tiled
simulation (``simulate_flow`` / ``infer_copy_number``) is the reproducible
reference for the frozen audit.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass

import numpy as np

from .occurrence_index import segment_decomposition

KMER = 20
READ_LENGTH = 100
MIN_SEGMENT_BP = 24


def round_unambiguous(
    value: float, std: float, multiplier: float = 2.0
) -> int | None:
    """Commit ``value`` to ``round(value)`` only if unambiguous, else abstain.

    Returns the committed integer, or ``None`` when ``value`` is within
    ``multiplier * std`` of a competing integer (ambiguous).  Non-finite
    ``value`` abstains; ``std`` must be non-negative.
    """
    if std < 0:
        raise ValueError("std must be non-negative")
    if not math.isfinite(value) or not math.isfinite(std):
        return None
    m_hat = round(value)
    competing = (m_hat - 1, m_hat + 1)
    if all(abs(value - other) > multiplier * std for other in competing):
        return m_hat
    return None


def local_multiplicity(context: str, k: int = KMER) -> Counter:
    """distinct k-mer -> number of occurrences within ``context``."""
    return Counter(context[i : i + k] for i in range(len(context) - k + 1))


def genome_multiplicity(contigs: list[str], k: int = KMER, cap: int = 3) -> Counter:
    """Genome-wide distinct k-mer -> occurrence count, capped at ``cap``."""
    counts: Counter = Counter()
    for contig in contigs:
        for start in range(len(contig) - k + 1):
            kmer = contig[start : start + k]
            if counts[kmer] < cap:
                counts[kmer] += 1
    return counts


def simulate_flow(
    contig: str,
    cs: int,
    cl: int,
    depth: int,
    seed: int,
    k: int = KMER,
    read_length: int = READ_LENGTH,
) -> Counter:
    """Tiled reads at ``depth`` over the window [cs, cs+cl), in contig coords.

    A read-length margin keeps boundary k-mers fully covered.  Flow is the
    **occurrence count** (multiset), not a per-distinct-k-mer dedup: a read that
    passes two close copies of the same k-mer counts twice, which is what copy
    number requires.  Only k-mers lying fully within the context are counted, so
    the flow window matches the ground-truth local-multiplicity window.
    """
    rng = np.random.default_rng(seed)
    n_reads = int(depth * cl / read_length)
    lo = cs - (read_length - k)
    hi = cs + cl - k
    starts = rng.integers(lo, hi + 1, n_reads)
    flow: Counter = Counter()
    for start in starts:
        read = contig[int(start) : int(start) + read_length]
        for i in range(read_length - k + 1):
            pos = int(start) + i
            if cs <= pos <= cs + cl - k:
                flow[read[i : i + k]] += 1
    return flow


def interior_unique_kmers(
    context: str, local_mu: Counter, genome_mu: Counter, k: int = KMER
) -> list[str]:
    """k-mers that are unique locally AND genome-wide (the 1x reference)."""
    return [
        context[i : i + k]
        for i in range(len(context) - k + 1)
        if local_mu[context[i : i + k]] == 1
        and genome_mu.get(context[i : i + k], 0) == 1
    ]


def reference_flow(flow: Counter, reference_kmers: list[str]) -> float:
    values = [flow.get(kmer, 0) for kmer in reference_kmers]
    return float(np.mean(values)) if values else 0.0


@dataclass(frozen=True)
class SegmentInference:
    kmer_start: int
    kmer_end: int
    bp_length: int
    local_multiplicity: int
    mean_R: float
    std_R: float
    m_hat: int | None
    committed: bool


def infer_segments(
    context: str,
    local_mu: Counter,
    genome_mu: Counter,
    flows: list[Counter],
    *,
    k: int = KMER,
    min_segment_bp: int = MIN_SEGMENT_BP,
    multiplier: float = 2.0,
) -> list[SegmentInference]:
    """Infer per-segment copy number from pre-measured flow counters.

    ``flows`` holds one flow Counter per realization (seed).  Segments are
    maximal runs of equal local multiplicity of at least ``min_segment_bp``.
    """
    reference_kmers = interior_unique_kmers(context, local_mu, genome_mu, k)
    refs = [reference_flow(flow, reference_kmers) for flow in flows]
    segments = [
        seg
        for seg in segment_decomposition(context, local_mu, k)
        if (seg[1] - seg[0]) + k >= min_segment_bp
    ]
    results: list[SegmentInference] = []
    for start, end, m in segments:
        seg_kmers = [context[i : i + k] for i in range(start, end + 1)]
        seg_flows = [
            float(np.mean([flow.get(kmer, 0) for kmer in seg_kmers])) for flow in flows
        ]
        # ratio of means (unbiased at low depth), not the mean of per-seed ratios.
        mean_r = (
            float(np.mean(seg_flows)) / float(np.mean(refs))
            if refs and float(np.mean(refs)) > 0
            else float("nan")
        )
        ratios = [sf / rf for sf, rf in zip(seg_flows, refs) if rf > 0]
        std_r = float(np.std(ratios)) if ratios else float("nan")
        m_hat = int(round(mean_r)) if math.isfinite(mean_r) else None
        committed = round_unambiguous(mean_r, std_r, multiplier)
        results.append(
            SegmentInference(
                kmer_start=start,
                kmer_end=end,
                bp_length=(end - start) + k,
                local_multiplicity=m,
                mean_R=mean_r,
                std_R=std_r,
                m_hat=m_hat,
                committed=committed is not None and committed == m_hat,
            )
        )
    return results


def infer_copy_number(
    contigs: list[str],
    contig_index: int,
    cs: int,
    cl: int,
    depth: int,
    seeds: list[int],
    *,
    k: int = KMER,
    read_length: int = READ_LENGTH,
    min_segment_bp: int = MIN_SEGMENT_BP,
) -> list[SegmentInference]:
    """Tile reads at ``depth`` over [cs, cs+cl) and infer copy number."""
    contig = contigs[contig_index]
    context = contig[cs : cs + cl]
    local_mu = local_multiplicity(context, k)
    genome_mu = genome_multiplicity(contigs, k)
    flows = [
        simulate_flow(contig, cs, cl, depth, seed, k, read_length) for seed in seeds
    ]
    return infer_segments(
        context, local_mu, genome_mu, flows, k=k, min_segment_bp=min_segment_bp
    )
