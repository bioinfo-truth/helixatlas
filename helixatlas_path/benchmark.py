"""Auditable paired-read simulation and observability diagnostics.

Truth is used only by the benchmark-side diagnostic helpers.  Callers consume the
``PairObservation`` values and never receive observability labels.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Iterable

import numpy as np

from pilot import reverse_complement

from .solver import PairObservation


@dataclass(frozen=True)
class SimulatedFragment:
    """One simulated DNA fragment and its paired-end observation."""

    observation: PairObservation
    source: str
    fragment_start: int
    realized_insert: int
    requested_insert_mean: float
    overlap_bases: int
    unsequenced_gap_bases: int


def _phred_character(error_rate: float) -> str:
    if not 0 < error_rate < 1:
        raise ValueError("error_rate must be between zero and one")
    score = int(np.clip(round(-10.0 * math.log10(error_rate)), 0, 40))
    return chr(score + 33)


def _add_errors(sequence: str, error_rate: float, rng: np.random.Generator) -> str:
    bases = np.asarray(list(sequence))
    for index in np.flatnonzero(rng.random(len(bases)) < error_rate):
        bases[index] = rng.choice([base for base in "ACGT" if base != bases[index]])
    return "".join(bases)


def simulate_pairs(
    sequence: str,
    coverage: float,
    error_rate: float,
    insert_mean: float,
    insert_sd: float,
    rng: np.random.Generator,
    prefix: str,
    *,
    source: str,
    read_length: int = 150,
) -> list[SimulatedFragment]:
    """Simulate PE reads without silently forbidding overlapping mates.

    Insert length is a physical fragment length.  It may be shorter than twice
    the read length, in which case mates overlap, but it cannot be shorter than a
    single read.  Coverage follows the conventional total sequenced-base depth.
    """
    if len(sequence) < read_length:
        raise ValueError("sequence must be at least one read long")
    if coverage < 0:
        raise ValueError("coverage must be non-negative")
    expected_pairs = coverage * len(sequence) / (2 * read_length)
    count = int(rng.poisson(expected_pairs))
    quality = _phred_character(error_rate) * read_length
    output = []
    for index in range(count):
        realized = int(np.clip(round(rng.normal(insert_mean, insert_sd)), read_length, len(sequence)))
        start = int(rng.integers(0, len(sequence) - realized + 1))
        fragment = sequence[start : start + realized]
        r1 = _add_errors(fragment[:read_length], error_rate, rng)
        r2 = _add_errors(reverse_complement(fragment[-read_length:]), error_rate, rng)
        overlap = max(0, 2 * read_length - realized)
        gap = max(0, realized - 2 * read_length)
        output.append(
            SimulatedFragment(
                observation=PairObservation(f"{prefix}:{index}", r1, r2, quality, quality),
                source=source,
                fragment_start=start,
                realized_insert=realized,
                requested_insert_mean=insert_mean,
                overlap_bases=overlap,
                unsequenced_gap_bases=gap,
            )
        )
    return output


def observed_edges(pairs: Iterable[PairObservation], kmer: int) -> set[tuple[str, str]]:
    """Return all oriented de Bruijn edges present in the read multiset."""
    edges: set[tuple[str, str]] = set()
    for pair in pairs:
        for sequence in (pair.r1, pair.r2):
            for oriented in (sequence, reverse_complement(sequence)):
                for start in range(len(oriented) - kmer + 1):
                    word = oriented[start : start + kmer]
                    if set(word) <= {"A", "C", "G", "T"}:
                        edges.add((word[:-1], word[1:]))
    return edges


def path_edges(sequence: str, kmer: int) -> set[tuple[str, str]]:
    """Return the oriented edges required to spell a truth path."""
    if len(sequence) < kmer:
        raise ValueError("truth path is shorter than kmer")
    return {
        (sequence[start : start + kmer - 1], sequence[start + 1 : start + kmer])
        for start in range(len(sequence) - kmer + 1)
    }


def observability(pairs: Iterable[PairObservation], truth_path: str, kmer: int) -> dict[str, float | int | bool]:
    """Measure truth-edge observability without changing the caller input."""
    required = path_edges(truth_path, kmer)
    seen = observed_edges(pairs, kmer)
    observed = len(required & seen)
    total = len(required)
    return {
        "truth_edges": total,
        "observed_truth_edges": observed,
        "truth_edge_observable_fraction": observed / total,
        "all_truth_edges_observed": observed == total,
    }


def geometry_summary(fragments: Iterable[SimulatedFragment]) -> dict[str, float | int | None]:
    """Summarize realized library geometry for one benchmark cell."""
    rows = list(fragments)
    if not rows:
        return {
            "fragment_count": 0,
            "mean_realized_insert": None,
            "minimum_realized_insert": None,
            "maximum_realized_insert": None,
            "mean_overlap_bases": None,
            "mean_unsequenced_gap_bases": None,
        }
    return {
        "fragment_count": len(rows),
        "mean_realized_insert": float(np.mean([row.realized_insert for row in rows])),
        "minimum_realized_insert": min(row.realized_insert for row in rows),
        "maximum_realized_insert": max(row.realized_insert for row in rows),
        "mean_overlap_bases": float(np.mean([row.overlap_bases for row in rows])),
        "mean_unsequenced_gap_bases": float(np.mean([row.unsequenced_gap_bases for row in rows])),
    }
