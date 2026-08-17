"""Denoised tandem-repeat states over a bounded sphere-path frontier.

The module separates three questions: whether a path-specific base event is
replicated beyond the sequencing-error expectation; which repeat-copy states
are compatible with entry/exit-normalized local flow; and which raw linear paths
become the same explanation after unsupported events are removed.

One physical read pair is always one independent observation. Reference strain
catalogues and truth labels are not accepted by this API.
"""

from __future__ import annotations

import hashlib
import math
from collections import Counter
from dataclasses import dataclass
from typing import Iterable

import numpy as np
from scipy.special import logsumexp

from pilot import reverse_complement

from .solver import PairObservation


@dataclass(frozen=True)
class RepeatStateConfig:
    event_kmer: int = 21
    minimum_event_fragments: int = 2
    minimum_error_log_surprisal: float = 6.0
    fallback_phred: int = 20
    minimum_motif_bases: int = 2
    maximum_motif_bases: int = 20
    minimum_repeat_copies: int = 3
    minimum_copy_number: int = 2
    maximum_copy_number: int = 10
    flow_overdispersion: float = 0.25
    credible_mass: float = 0.95


def _sequence_hash(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def _phred_error(character: str | None, fallback: int) -> float:
    score = fallback if not character or not 33 <= ord(character) <= 126 else ord(character) - 33
    return min(0.75, max(1e-6, 10 ** (-score / 10)))


def _oriented_mates(pair: PairObservation) -> Iterable[tuple[str, str]]:
    for sequence, quality in ((pair.r1, pair.q1), (pair.r2, pair.q2)):
        if len(quality) != len(sequence):
            quality = ""
        yield sequence, quality
        yield reverse_complement(sequence), quality[::-1]


def _best_token_quality(
    pair: PairObservation,
    token: str,
    focal_offset: int,
    fallback_phred: int,
) -> int | None:
    best = None
    for sequence, quality in _oriented_mates(pair):
        start = sequence.find(token)
        while start >= 0:
            index = start + focal_offset
            score = (
                ord(quality[index]) - 33
                if len(quality) == len(sequence) and 33 <= ord(quality[index]) <= 126
                else fallback_phred
            )
            best = score if best is None else max(best, score)
            start = sequence.find(token, start + 1)
    return best


def _poisson_log_tail(successes: int, expected: float) -> float:
    """Return -log P[X >= successes] for a Poisson error count."""
    if successes < 1:
        return 0.0
    expected = max(expected, 1e-12)
    below = sum(
        math.exp(-expected + count * math.log(expected) - math.lgamma(count + 1))
        for count in range(successes)
    )
    return -math.log(max(1e-300, 1.0 - min(1.0, below)))


def _event_token(sequence: str, position: int, kmer: int) -> tuple[str, int]:
    left = max(0, min(position - kmer // 2, len(sequence) - kmer))
    token = sequence[left : left + kmer]
    return token, position - left


def candidate_event_evidence(
    pairs: list[PairObservation],
    center: str,
    candidate: str,
    config: RepeatStateConfig | None = None,
) -> list[dict]:
    """Measure independent-fragment support for candidate deviations.

    The local token is only a coordinate bridge for partially overlapping WGS
    reads. Adjacent k-mers from one pair never become independent votes.
    """
    config = config or RepeatStateConfig()
    if len(center) != len(candidate):
        return [{
            "kind": "length_change",
            "retained": True,
            "center_length": len(center),
            "candidate_length": len(candidate),
        }]
    output = []
    for position, (reference, alternate) in enumerate(zip(center, candidate, strict=True)):
        if reference == alternate:
            continue
        candidate_token, focal = _event_token(candidate, position, config.event_kmer)
        center_token, center_focal = _event_token(center, position, config.event_kmer)
        candidate_quality: dict[str, int] = {}
        center_quality: dict[str, int] = {}
        for pair in pairs:
            value = _best_token_quality(pair, candidate_token, focal, config.fallback_phred)
            if value is not None:
                candidate_quality[pair.pair_id] = value
            value = _best_token_quality(pair, center_token, center_focal, config.fallback_phred)
            if value is not None:
                center_quality[pair.pair_id] = value
        ambiguous = set(candidate_quality) & set(center_quality)
        candidate_only = set(candidate_quality) - ambiguous
        center_only = set(center_quality) - ambiguous
        exposure_scores = [candidate_quality[key] for key in candidate_only]
        exposure_scores.extend(center_quality[key] for key in center_only)
        expected_errors = sum(
            _phred_error(chr(score + 33), config.fallback_phred) / 3.0
            for score in exposure_scores
        )
        support = len(candidate_only)
        surprisal = _poisson_log_tail(support, expected_errors) if support >= 2 else 0.0
        retained = (
            support >= config.minimum_event_fragments
            and surprisal >= config.minimum_error_log_surprisal
        )
        output.append({
            "kind": "substitution",
            "position": position,
            "center_base": reference,
            "candidate_base": alternate,
            "candidate_fragments": sorted(candidate_only),
            "center_fragments": sorted(center_only),
            "ambiguous_fragments": sorted(ambiguous),
            "independent_candidate_fragments": support,
            "independent_center_fragments": len(center_only),
            "mean_candidate_phred": (
                float(np.mean([candidate_quality[key] for key in candidate_only]))
                if candidate_only else None
            ),
            "expected_specific_errors": expected_errors,
            "error_log_surprisal": surprisal,
            "retained": retained,
        })
    return output


def denoise_sphere_frontier(
    pairs: list[PairObservation],
    rows: list[dict],
    config: RepeatStateConfig | None = None,
) -> dict:
    """Collapse unsupported path events around the depth-leading path center."""
    config = config or RepeatStateConfig()
    if not rows:
        return {"status": "non_identifiable", "reason": "empty_frontier", "classes": []}
    center_row = max(rows, key=lambda row: (row.get("edge_score", -math.inf), row["sequence"]))
    center = center_row["sequence"]
    normalized = []
    for row in rows:
        events = candidate_event_evidence(pairs, center, row["sequence"], config)
        if len(row["sequence"]) == len(center):
            sequence = list(center)
            for event in events:
                if event.get("kind") == "substitution" and event["retained"]:
                    sequence[event["position"]] = event["candidate_base"]
            denoised = "".join(sequence)
        else:
            denoised = row["sequence"]
        normalized.append({
            "raw_sequence": row["sequence"],
            "raw_sequence_sha256": _sequence_hash(row["sequence"]),
            "denoised_sequence": denoised,
            "denoised_sequence_sha256": _sequence_hash(denoised),
            "edge_score": row.get("edge_score", 0.0),
            "paired_rank": row.get("paired_rank"),
            "paired_posterior": row.get("paired_score_posterior", 0.0),
            "events": events,
            "retained_events": sum(event.get("retained", False) for event in events),
            "rejected_events": sum(not event.get("retained", False) for event in events),
        })
    grouped: dict[str, list[dict]] = {}
    for row in normalized:
        grouped.setdefault(row["denoised_sequence"], []).append(row)
    classes = []
    for sequence, members in grouped.items():
        representative = max(members, key=lambda row: (row["edge_score"], row["raw_sequence"]))
        classes.append({
            "class_id": _sequence_hash(sequence),
            "representative_sequence": sequence,
            "representative_sequence_sha256": _sequence_hash(sequence),
            "member_count": len(members),
            "member_sequence_sha256": sorted(row["raw_sequence_sha256"] for row in members),
            "posterior_mass": sum(row["paired_posterior"] for row in members),
            "best_edge_score": representative["edge_score"],
            "members": members,
        })
    classes.sort(
        key=lambda row: (row["posterior_mass"], row["best_edge_score"], row["class_id"]),
        reverse=True,
    )
    for rank, row in enumerate(classes, 1):
        row["rank"] = rank
    return {
        "status": "resolved" if len(classes) == 1 else "equivalence_classes",
        "reason": None,
        "center_sequence": center,
        "center_sequence_sha256": _sequence_hash(center),
        "raw_path_count": len(rows),
        "class_count": len(classes),
        "classes": classes,
    }


def collapse_repeat_explanations(explanations: list[dict]) -> dict:
    """Quotient linear paths by caller-visible observational state.

    Different strings remain separate members while identical entry/exit,
    repeat-family, copy-support, denoised-event, and length-evidence signatures
    define one honest multi-explanation class.
    """
    grouped: dict[tuple, list[dict]] = {}
    for row in explanations:
        signature = (
            row["entry"],
            row["exit"],
            row["repeat_family"],
            tuple(sorted(row["credible_copy_numbers"])),
            tuple(row["denoised_event_signature"]),
            tuple(row["length_evidence_signature"]),
        )
        grouped.setdefault(signature, []).append(row)
    classes = []
    for signature, members in grouped.items():
        classes.append({
            "class_id": hashlib.sha256(repr(signature).encode("utf-8")).hexdigest(),
            "entry": signature[0],
            "exit": signature[1],
            "repeat_family": signature[2],
            "credible_copy_numbers": list(signature[3]),
            "denoised_event_signature": list(signature[4]),
            "length_evidence_signature": list(signature[5]),
            "member_count": len(members),
            "member_sequence_sha256": sorted(_sequence_hash(row["sequence"]) for row in members),
            "posterior_mass": sum(row.get("posterior", 0.0) for row in members),
        })
    classes.sort(
        key=lambda row: (row["posterior_mass"], row["member_count"], row["class_id"]),
        reverse=True,
    )
    for rank, row in enumerate(classes, 1):
        row["rank"] = rank
    return {
        "status": "resolved" if all(row["member_count"] == 1 for row in classes) else "multi_explanation",
        "raw_explanation_count": len(explanations),
        "class_count": len(classes),
        "classes": classes,
    }


def find_tandem_repeat(
    sequence: str,
    config: RepeatStateConfig | None = None,
) -> dict | None:
    """Return the longest exact local tandem repeat in a path."""
    config = config or RepeatStateConfig()
    best = None
    for start in range(len(sequence)):
        for motif_bases in range(config.minimum_motif_bases, config.maximum_motif_bases + 1):
            motif = sequence[start : start + motif_bases]
            if len(motif) != motif_bases:
                continue
            copies = 1
            while sequence[
                start + copies * motif_bases : start + (copies + 1) * motif_bases
            ] == motif:
                copies += 1
            if copies < config.minimum_repeat_copies:
                continue
            span = copies * motif_bases
            candidate = (span, copies, -motif_bases, -start)
            if best is None or candidate > best[0]:
                best = (
                    candidate,
                    {
                        "start": start,
                        "end": start + span,
                        "motif": motif,
                        "motif_bases": motif_bases,
                        "copies": copies,
                        "span_bases": span,
                    },
                )
    return None if best is None else best[1]


def _canonical(word: str) -> str:
    reverse = reverse_complement(word)
    return min(word, reverse)


def _observed_kmer_counts(pairs: list[PairObservation], kmer: int) -> Counter[str]:
    counts: Counter[str] = Counter()
    for pair in pairs:
        for sequence in (pair.r1, pair.r2):
            for start in range(len(sequence) - kmer + 1):
                word = sequence[start : start + kmer]
                if set(word) <= {"A", "C", "G", "T"}:
                    counts[_canonical(word)] += 1
    return counts


def _negative_binomial_logpmf(observed: int, mean: float, overdispersion: float) -> float:
    mean = max(mean, 1e-12)
    if overdispersion <= 0:
        return observed * math.log(mean) - mean - math.lgamma(observed + 1)
    size = 1.0 / overdispersion
    probability = size / (size + mean)
    return (
        math.lgamma(observed + size)
        - math.lgamma(size)
        - math.lgamma(observed + 1)
        + size * math.log(probability)
        + observed * math.log1p(-probability)
    )


def copy_number_posterior(
    boundary_depth: float,
    cycle_kmer_mass: int,
    motif_bases: int,
    kmer: int,
    config: RepeatStateConfig | None = None,
) -> dict:
    """Infer repeat-copy support from cycle mass normalized by junction depth."""
    config = config or RepeatStateConfig()
    if boundary_depth <= 0 or motif_bases <= 0:
        return {
            "status": "non_identifiable",
            "reason": "missing_boundary_flow",
            "posterior": {},
            "credible_copy_numbers": [],
        }
    values = []
    for copies in range(config.minimum_copy_number, config.maximum_copy_number + 1):
        internal_positions = max(1, copies * motif_bases - kmer + 1)
        expected = boundary_depth * internal_positions
        values.append(
            (copies, _negative_binomial_logpmf(
                int(cycle_kmer_mass), expected, config.flow_overdispersion
            ))
        )
    normalizer = float(logsumexp([value for _, value in values]))
    posterior = {copies: math.exp(value - normalizer) for copies, value in values}
    ordered = sorted(posterior, key=lambda copies: (posterior[copies], -copies), reverse=True)
    credible = []
    mass = 0.0
    for copies in ordered:
        credible.append(copies)
        mass += posterior[copies]
        if mass >= config.credible_mass:
            break
    return {
        "status": "unique" if len(credible) == 1 else "bounded",
        "reason": None,
        "maximum_posterior_copy_number": ordered[0],
        "posterior": {str(key): value for key, value in sorted(posterior.items())},
        "credible_copy_numbers": sorted(credible),
        "credible_mass": mass,
        "boundary_depth": boundary_depth,
        "cycle_kmer_mass": cycle_kmer_mass,
    }


def repeat_flow_evidence(
    pairs: list[PairObservation],
    sequence: str,
    background_sequence: str | None = None,
    config: RepeatStateConfig | None = None,
) -> dict:
    """Estimate copy-number support from repeat-specific cycle and junction flow."""
    config = config or RepeatStateConfig()
    repeat = find_tandem_repeat(sequence, config)
    if repeat is None:
        return {"status": "non_identifiable", "reason": "no_exact_tandem_repeat"}
    kmer = config.event_kmer
    counts = _observed_kmer_counts(pairs, kmer)
    background_tokens = set()
    if background_sequence:
        background_tokens = {
            _canonical(background_sequence[start : start + kmer])
            for start in range(len(background_sequence) - kmer + 1)
        }
    internal = [
        _canonical(sequence[start : start + kmer])
        for start in range(repeat["start"], repeat["end"] - kmer + 1)
    ]
    internal_tokens = set(internal) - background_tokens
    boundary_starts = list(range(max(0, repeat["start"] - kmer + 1), repeat["start"]))
    boundary_starts.extend(
        range(max(0, repeat["end"] - kmer + 1), min(repeat["end"], len(sequence) - kmer + 1))
    )
    boundary = [_canonical(sequence[start : start + kmer]) for start in boundary_starts]
    boundary_tokens = (set(boundary) - internal_tokens) - background_tokens
    boundary_values = [counts[token] for token in boundary_tokens]
    boundary_depth = float(np.mean(boundary_values)) if boundary_values else 0.0
    cycle_mass = sum(counts[token] for token in internal_tokens)
    posterior = copy_number_posterior(
        boundary_depth, cycle_mass, repeat["motif_bases"], kmer, config
    )
    return {
        "status": posterior["status"],
        "reason": posterior.get("reason"),
        "repeat": repeat,
        "repeat_specific_cycle_tokens": len(internal_tokens),
        "repeat_specific_boundary_tokens": len(boundary_tokens),
        "boundary_token_counts": boundary_values,
        **{key: value for key, value in posterior.items() if key not in {"status", "reason"}},
    }
