"""Fragment-level residual path-block decisions on the observed k-mer sphere.

The module consumes a candidate-free entrance-to-exit frontier.  It does not
count adjacent k-mers as independent votes: original base observations are
scored once per physical fragment under H0 major/error and H1
major-plus-one-path.  One coherent multi-event fragment can therefore be strong
evidence, while a one-event path still needs independent molecular replication.
"""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from pilot import reverse_complement

from .repeat_generalization import collapse_exact_duplicate_families
from .solver import PairObservation


@dataclass(frozen=True)
class ResidualBlockConfig:
    expected_insert_mean: float
    insert_sd: float = 15.0
    path_edges: int = 140
    event_link_bases: int = 21
    minimum_fragment_log_bayes: float = 4.0
    minimum_supporting_fragments: int = 2
    minimum_single_fragment_events: int = 3
    minimum_net_gain: float = 0.0
    maximum_alignments_per_mate: int = 8
    maximum_insert_z: float = 5.0
    alternate_fractions: tuple[float, ...] = (0.05, 0.10, 0.20, 0.30, 0.40)
    fallback_phred: int = 20


def _error_probabilities(quality: str, length: int, fallback: int) -> np.ndarray:
    if len(quality) == length:
        scores = np.asarray(
            [ord(character) - 33 if 33 <= ord(character) <= 126 else fallback for character in quality],
            dtype=np.float64,
        )
    else:
        scores = np.full(length, fallback, dtype=np.float64)
    return np.clip(10.0 ** (-scores / 10.0), 1e-6, 0.75)


def _best_read_placements(
    read: str,
    quality: str,
    target: str,
    config: ResidualBlockConfig,
) -> list[tuple[float, int]]:
    """Return quality-aware ungapped placements as log odds versus random DNA."""
    if not read or len(read) > len(target) or set(read) - set("ACGT"):
        return []
    read_values = np.frombuffer(read.encode("ascii"), dtype=np.uint8)
    target_values = np.frombuffer(target.encode("ascii"), dtype=np.uint8)
    windows = sliding_window_view(target_values, len(read_values))
    matches = windows == read_values
    errors = _error_probabilities(quality, len(read), config.fallback_phred)
    match_scores = np.log1p(-errors) + math.log(4.0)
    mismatch_scores = np.log(errors / 3.0) + math.log(4.0)
    scores = matches @ match_scores + (~matches) @ mismatch_scores
    eligible = np.flatnonzero(scores > 0.0)
    order = sorted(eligible, key=lambda index: (scores[index], -int(index)), reverse=True)
    return [
        (float(scores[index]), int(index))
        for index in order[: config.maximum_alignments_per_mate]
    ]


def _oriented_pair(pair: PairObservation) -> tuple[tuple[str, str, str, str], ...]:
    return (
        (pair.r1, pair.q1, reverse_complement(pair.r2), pair.q2[::-1]),
        (pair.r2, pair.q2, reverse_complement(pair.r1), pair.q1[::-1]),
    )


def _pair_model(
    pair: PairObservation,
    target: str,
    config: ResidualBlockConfig,
) -> dict:
    best = None
    for orientation, (left_read, left_quality, right_read, right_quality) in enumerate(
        _oriented_pair(pair)
    ):
        left = _best_read_placements(left_read, left_quality, target, config)
        right = _best_read_placements(right_read, right_quality, target, config)
        options = []
        if left:
            options.append({
                "score": left[0][0], "orientation": orientation,
                "left_start": left[0][1], "right_start": None,
                "left_read": left_read, "left_quality": left_quality,
                "right_read": right_read, "right_quality": right_quality,
                "insert_z": None, "geometry": "left_only",
            })
        if right:
            options.append({
                "score": right[0][0], "orientation": orientation,
                "left_start": None, "right_start": right[0][1],
                "left_read": left_read, "left_quality": left_quality,
                "right_read": right_read, "right_quality": right_quality,
                "insert_z": None, "geometry": "right_only",
            })
        for left_score, left_start in left:
            for right_score, right_start in right:
                if right_start < left_start:
                    continue
                insert = right_start - left_start + len(right_read)
                z_score = abs(insert - config.expected_insert_mean) / config.insert_sd
                if z_score > config.maximum_insert_z:
                    continue
                options.append({
                    "score": left_score + right_score - 0.5 * z_score**2,
                    "orientation": orientation,
                    "left_start": left_start, "right_start": right_start,
                    "left_read": left_read, "left_quality": left_quality,
                    "right_read": right_read, "right_quality": right_quality,
                    "insert_z": z_score, "geometry": "compatible",
                })
        if options:
            candidate = max(
                options,
                key=lambda row: (
                    row["score"], row["geometry"] == "compatible", -row["orientation"]
                ),
            )
            candidate.update({
                "left_mate": "r1" if orientation == 0 else "r2",
                "right_mate": "r2" if orientation == 0 else "r1",
                "left_cycle_reversed": False,
                "right_cycle_reversed": True,
            })
            if best is None or candidate["score"] > best["score"]:
                best = candidate
    return best or {
        "score": 0.0, "orientation": None,
        "left_start": None, "right_start": None,
        "left_read": "", "left_quality": "",
        "right_read": "", "right_quality": "",
        "insert_z": None, "geometry": "non_mapping",
        "left_mate": None, "right_mate": None,
        "left_cycle_reversed": False, "right_cycle_reversed": False,
    }


def _model_cycle_log_scores(
    model: dict,
    target: str,
    config: ResidualBlockConfig,
) -> dict[tuple[str, int], float]:
    """Decompose one placement score on the original mate/cycle axis."""
    output = {}
    for side in ("left", "right"):
        start = model[f"{side}_start"]
        read = model[f"{side}_read"]
        quality = model[f"{side}_quality"]
        mate = model[f"{side}_mate"]
        if start is None or mate is None:
            continue
        errors = _error_probabilities(quality, len(read), config.fallback_phred)
        for offset, (base, error) in enumerate(zip(read, errors, strict=True)):
            cycle = (
                len(read) - 1 - offset
                if model[f"{side}_cycle_reversed"] else offset
            )
            output[(mate, cycle)] = (
                math.log1p(-error) + math.log(4.0)
                if base == target[start + offset]
                else math.log(error / 3.0) + math.log(4.0)
            )
    return output


def _positive_cycle_log_gain(
    candidate_model: dict,
    major_model: dict,
    candidate_target: str,
    major_target: str,
    config: ResidualBlockConfig,
) -> dict[int, float]:
    """Return quality-weighted candidate gains by raw sequencing cycle."""
    candidate = _model_cycle_log_scores(candidate_model, candidate_target, config)
    major = _model_cycle_log_scores(major_model, major_target, config)
    by_cycle: dict[int, float] = defaultdict(float)
    for key in set(candidate) | set(major):
        gain = candidate.get(key, 0.0) - major.get(key, 0.0)
        if gain > 0.0:
            by_cycle[key[1]] += gain
    return dict(sorted(by_cycle.items()))


def _event_blocks(candidate: str, major: str, link_bases: int) -> tuple[list[set[int]], dict[int, int]]:
    differences = [index for index, (first, second) in enumerate(zip(candidate, major, strict=True)) if first != second]
    blocks: list[set[int]] = []
    for position in differences:
        if not blocks or position - max(blocks[-1]) > link_bases:
            blocks.append({position})
        else:
            blocks[-1].add(position)
    lookup = {position: block for block, values in enumerate(blocks) for position in values}
    return blocks, lookup


def _supported_events(
    model: dict,
    candidate: str,
    major: str,
    left_flank_bases: int,
    block_lookup: dict[int, int],
) -> tuple[set[int], set[int], list[dict]]:
    events: set[int] = set()
    blocks: set[int] = set()
    observations = []
    for side in ("left", "right"):
        start = model[f"{side}_start"]
        read = model[f"{side}_read"]
        if start is None:
            continue
        for read_offset, base in enumerate(read):
            path_position = start + read_offset - left_flank_bases
            if path_position not in block_lookup:
                continue
            if base == candidate[path_position] and base != major[path_position]:
                events.add(path_position)
                blocks.add(block_lookup[path_position])
                cycle = (
                    len(read) - 1 - read_offset
                    if model[f"{side}_cycle_reversed"]
                    else read_offset
                )
                observations.append({
                    "path_position": path_position,
                    "read_cycle": cycle,
                    "mate": model[f"{side}_mate"],
                    "alignment_orientation": model["orientation"],
                })
    return events, blocks, observations


def _mixture_log_bayes(deltas: list[float], fractions: tuple[float, ...]) -> tuple[float, float]:
    if not deltas:
        return 0.0, fractions[0]
    values = []
    delta = np.asarray(deltas, dtype=np.float64)
    for fraction in fractions:
        terms = np.logaddexp(math.log1p(-fraction), math.log(fraction) + delta)
        values.append((float(np.sum(terms)), fraction))
    return max(values, key=lambda row: (row[0], -row[1]))


def _score_candidate(
    pairs: list[PairObservation],
    candidate: str,
    major: str,
    left_flank: str,
    right_flank: str,
    config: ResidualBlockConfig,
    major_models: list[dict],
) -> dict:
    if len(candidate) != len(major):
        return {
            "sequence": candidate, "eligible": False,
            "reason": "length_change_not_supported", "net_gain": -math.inf,
        }
    blocks, lookup = _event_blocks(candidate, major, config.event_link_bases)
    if not blocks:
        return {
            "sequence": candidate, "eligible": False,
            "reason": "no_candidate_specific_events", "net_gain": -math.inf,
        }
    extended_candidate = left_flank + candidate + right_flank
    extended_major = left_flank + major + right_flank
    deltas = []
    fragments = []
    supported_blocks: set[int] = set()
    for pair, major_model in zip(pairs, major_models, strict=True):
        candidate_model = _pair_model(pair, extended_candidate, config)
        delta = candidate_model["score"] - major_model["score"]
        deltas.append(delta)
        events, fragment_blocks, event_observations = _supported_events(
            candidate_model, candidate, major, len(left_flank), lookup
        )
        if delta >= config.minimum_fragment_log_bayes and events:
            cycle_gain = _positive_cycle_log_gain(
                candidate_model,
                major_model,
                extended_candidate,
                extended_major,
                config,
            )
            supported_blocks.update(fragment_blocks)
            fragments.append({
                "pair_id": pair.pair_id,
                "log_bayes": delta,
                "event_positions": sorted(events),
                "event_count": len(events),
                "block_ids": sorted(fragment_blocks),
                "geometry": candidate_model["geometry"],
                "insert_z": candidate_model["insert_z"],
                "event_observations": event_observations,
                "positive_cycle_log_gain": cycle_gain,
                "positive_cycle_log_gain_total": sum(cycle_gain.values()),
            })
    log_bayes, fraction = _mixture_log_bayes(deltas, config.alternate_fractions)
    penalty = len(blocks) * math.log1p(3 * config.path_edges)
    net_gain = log_bayes - penalty
    all_blocks_supported = supported_blocks == set(range(len(blocks)))
    replicated = len(fragments) >= config.minimum_supporting_fragments
    coherent_single = any(
        row["event_count"] >= config.minimum_single_fragment_events for row in fragments
    )
    eligible = all_blocks_supported and (replicated or coherent_single) and net_gain >= config.minimum_net_gain
    if not all_blocks_supported:
        reason = "not_all_specific_blocks_supported"
    elif not (replicated or coherent_single):
        reason = "insufficient_fragment_or_multi_event_support"
    elif net_gain < config.minimum_net_gain:
        reason = "path_block_does_not_pay_complexity"
    else:
        reason = "path_blocks_support_h1"
    return {
        "sequence": candidate,
        "eligible": eligible,
        "reason": reason,
        "specific_event_count": sum(len(block) for block in blocks),
        "specific_block_count": len(blocks),
        "supported_block_count": len(supported_blocks),
        "supporting_fragments": len(fragments),
        "maximum_fragment_events": max((row["event_count"] for row in fragments), default=0),
        "mixture_log_bayes": log_bayes,
        "fitted_alternate_fraction": fraction,
        "description_length_penalty": penalty,
        "net_gain": net_gain,
        "fragment_evidence": fragments,
    }


def _score_population(
    pairs: list[PairObservation],
    candidates: list[str],
    major: str,
    left_flank: str,
    right_flank: str,
    config: ResidualBlockConfig,
) -> list[dict]:
    extended_major = left_flank + major + right_flank
    major_models = [_pair_model(pair, extended_major, config) for pair in pairs]
    return [
        _score_candidate(
            pairs, sequence, major, left_flank, right_flank, config, major_models
        )
        for sequence in candidates
    ]


def score_residual_path_blocks(
    pairs: list[PairObservation],
    major_sequence: str,
    frontier_rows: list[dict],
    left_flank: str,
    right_flank: str,
    config: ResidualBlockConfig,
) -> dict:
    """Compare H0 with one minimal frontier path using molecule lower/upper bounds."""
    if config.insert_sd <= 0 or config.path_edges <= 0:
        raise ValueError("insert_sd and path_edges must be positive")
    if config.minimum_supporting_fragments < 2:
        raise ValueError("independent replication requires at least two fragments")
    candidates = list(dict.fromkeys(row["sequence"] for row in frontier_rows))
    if not candidates:
        return {
            "status": "non_identifiable", "reason": "empty_sphere_frontier",
            "best_path": None, "rows": [], "reference_candidate_count": 0,
        }
    molecules, duplicate_audit = collapse_exact_duplicate_families(pairs)
    lower = _score_population(
        molecules, candidates, major_sequence, left_flank, right_flank, config
    )
    if len(molecules) == len(pairs):
        upper = lower
    else:
        upper = _score_population(
            pairs, candidates, major_sequence, left_flank, right_flank, config
        )
    upper_by_sequence = {row["sequence"]: row for row in upper}
    for row in lower:
        upper_row = upper_by_sequence[row["sequence"]]
        row["upper_bound_eligible"] = upper_row["eligible"]
        row["upper_bound_net_gain"] = upper_row["net_gain"]
    lower.sort(
        key=lambda row: (
            row["eligible"], row["net_gain"], row.get("supporting_fragments", 0), row["sequence"]
        ),
        reverse=True,
    )
    for rank, row in enumerate(lower, 1):
        row["rank"] = rank
    best = lower[0]
    if best["eligible"]:
        status, reason = "h1_added", "minimal_path_blocks_support_h1"
    elif any(row["upper_bound_eligible"] for row in lower):
        status, reason = "molecule_identity_ambiguous", "h1_only_under_independence_upper_bound"
    else:
        status, reason = "h0_sufficient", "path_blocks_do_not_support_h1"
    return {
        "status": status,
        "reason": reason,
        "best_path": best["sequence"] if status == "h1_added" else None,
        "best_lower_bound_net_gain": best["net_gain"],
        "candidate_count": len(lower),
        "duplicates": duplicate_audit,
        "rows": lower,
        "reference_candidate_count": 0,
    }
