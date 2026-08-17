"""Observed directed-edge equivalence diagnostics for competing sphere walks."""

from __future__ import annotations

import hashlib
import math

import numpy as np

from pilot import reverse_complement

from .likelihood import (
    FragmentLikelihoodConfig,
    _candidate_kmer_positions,
    _conditional_fragment_scores,
)
from .solver import PairObservation


def _tokens(sequence: str, bases: int) -> set[str]:
    return {
        sequence[start : start + bases]
        for start in range(len(sequence) - bases + 1)
        if set(sequence[start : start + bases]) <= {"A", "C", "G", "T"}
    }


def _unique_pairs(pairs: list[PairObservation]) -> list[PairObservation]:
    output = []
    seen: set[tuple[str, str]] = set()
    for pair in pairs:
        observation = (pair.r1, pair.r2)
        if observation not in seen:
            seen.add(observation)
            output.append(pair)
    return output


def _observed_by_fragment(
    pairs: list[PairObservation], bases: int
) -> dict[str, tuple[set[str], set[str]]]:
    return {
        pair.pair_id: (
            _tokens(pair.r1, bases),
            _tokens(reverse_complement(pair.r2), bases),
        )
        for pair in pairs
    }


def _exclusive_summary(
    exclusive: set[str],
    observed: dict[str, tuple[set[str], set[str]]],
) -> dict[str, float | int | str]:
    support: dict[str, set[str]] = {}
    supporting_fragments: set[str] = set()
    two_sided = 0
    for fragment_id, (left, right) in observed.items():
        left_hits, right_hits = exclusive & left, exclusive & right
        hits = left_hits | right_hits
        if hits:
            supporting_fragments.add(fragment_id)
        if left_hits and right_hits:
            two_sided += 1
        for token in hits:
            support.setdefault(token, set()).add(fragment_id)
    observed_tokens = sorted(support)
    return {
        "candidate_exclusive_tokens": len(exclusive),
        "observed_exclusive_tokens": len(observed_tokens),
        "replicated_exclusive_tokens": sum(len(value) >= 2 for value in support.values()),
        "exclusive_supporting_fragments": len(supporting_fragments),
        "two_sided_exclusive_fragments": two_sided,
        "exclusive_support_mass": sum(math.log1p(len(value)) for value in support.values()),
        "observed_exclusive_digest": hashlib.sha256("\n".join(observed_tokens).encode()).hexdigest(),
    }


def _placement_summary(
    pairs: list[PairObservation],
    candidate: str,
    config: FragmentLikelihoodConfig,
) -> tuple[set[str], float]:
    positions = _candidate_kmer_positions(candidate, config.mapping_kmer)
    compatible: set[str] = set()
    linkage = []
    for pair in pairs:
        _, value, reason, _ = _conditional_fragment_scores(
            candidate, positions, pair, config
        )
        linkage.append(value)
        if reason == "compatible":
            compatible.add(pair.pair_id)
    return compatible, float(np.mean(linkage)) if linkage else 0.0


def compare_candidate_edge_evidence(
    pairs: list[PairObservation],
    first: str,
    second: str,
    config: FragmentLikelihoodConfig,
) -> dict:
    """Compare exactly observed edges and transitions unique to two paths.

    A 21-mer is one directed edge between 20-mer sphere nodes. A 22-mer is an
    observed adjacent-edge transition. Truth labels are deliberately absent from
    this function; callers decide which fixed candidate occupies each side.
    """
    pairs = _unique_pairs(pairs)
    levels = {}
    first_mass = second_mass = 0.0
    for bases, weight, name in ((21, 1.0, "directed_edges"), (22, 0.5, "edge_transitions")):
        first_tokens, second_tokens = _tokens(first, bases), _tokens(second, bases)
        observed = _observed_by_fragment(pairs, bases)
        first_summary = _exclusive_summary(first_tokens - second_tokens, observed)
        second_summary = _exclusive_summary(second_tokens - first_tokens, observed)
        first_mass += weight * float(first_summary["exclusive_support_mass"])
        second_mass += weight * float(second_summary["exclusive_support_mass"])
        levels[name] = {"first": first_summary, "second": second_summary, "weight": weight}

    first_compatible, first_linkage = _placement_summary(pairs, first, config)
    second_compatible, second_linkage = _placement_summary(pairs, second, config)
    first_only = first_compatible - second_compatible
    second_only = second_compatible - first_compatible
    edge_separable = first_mass > 0.0 or second_mass > 0.0
    preference_first = (
        first_mass,
        len(first_only),
        first_linkage,
    ) > (
        second_mass,
        len(second_only),
        second_linkage,
    )
    return {
        "deduplicated_fragments": len(pairs),
        "levels": levels,
        "first_edge_support_mass": first_mass,
        "second_edge_support_mass": second_mass,
        "edge_support_delta": first_mass - second_mass,
        "edge_separable": edge_separable,
        "first_compatible_fragments": len(first_compatible),
        "second_compatible_fragments": len(second_compatible),
        "first_only_compatible_fragments": len(first_only),
        "second_only_compatible_fragments": len(second_only),
        "first_mean_conditional_linkage": first_linkage,
        "second_mean_conditional_linkage": second_linkage,
        "first_favored": preference_first,
    }
