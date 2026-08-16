"""Candidate-fair fragment/background likelihood over sphere branch paths."""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from scipy.special import logsumexp

from pilot import reverse_complement

from .embedding import (
    build_fragment_pathlet_embedding,
    build_sphere_pathlet_graph,
    candidate_fragment_similarity,
    factor_candidate_similarity,
    factorize_sphere_paths,
    project_sphere_branch_neighborhood,
)
from .solver import CandidatePathSet, PairObservation


@dataclass(frozen=True)
class FragmentLikelihoodConfig:
    """Frozen knobs for a major/alternate/background mixture comparison."""

    pathlet_bases: int = 41
    minimum_fragment_support: int = 2
    branch_radius: int = 20
    graph_weight: float = 1.0
    sequence_score_scale: float = 4.0
    geometry_score_weight: float = 0.1
    missing_geometry_penalty: float = 1.0
    expected_insert_mean: float = 420.0
    insert_sd: float = 30.0
    read_length: int = 150
    mapping_kmer: int = 21
    minimum_mapping_kmers: int = 3
    maximum_insert_z: float = 3.0
    background_fraction: float = 0.10
    alternate_fractions: tuple[float, ...] = (0.05, 0.10, 0.20, 0.30, 0.40)
    maximum_major_basin_paths: int = 3
    multiplicity_penalty: float = 1.0
    minimum_log_bayes_factor: float = 4.0
    minimum_log_bayes_factor_margin: float = 1.0
    minimum_eligible_fragments: int = 4
    factor_seed: int = 2026081605
    factor_iterations: int = 300
    hard_factor_filter: bool = True
    factor_prior_weight: float = 0.0
    ordered_specific_run_weight: float = 0.0
    shared_transition_vote_weight: float = 0.0
    minimum_shared_fragment_support: int = 2
    joint_pair_likelihood_weight: float = 0.0
    joint_interval_vote_weight: float = 0.0
    maximum_joint_placements: int = 16
    joint_placement_ambiguity_penalty: float = 0.25
    marginal_mate_alignment_weight: float = 0.0
    conditional_linkage_weight: float = 0.0
    scoring_flank_bases: int = 0
    scoring_left_flank: str = ""
    scoring_right_flank: str = ""
    relative_linkage_weight: float = 0.0
    minimum_positive_relative_linkage_fragments: int = 0
    relative_linkage_clip: float = 2.0


def _validate_config(config: FragmentLikelihoodConfig) -> None:
    if config.pathlet_bases < 2 or config.mapping_kmer < 2:
        raise ValueError("pathlet and mapping k-mers must be at least two bases")
    if config.minimum_fragment_support < 1 or config.minimum_eligible_fragments < 1:
        raise ValueError("fragment support limits must be positive")
    if config.branch_radius < 0 or config.graph_weight < 0:
        raise ValueError("branch radius and graph weight must be non-negative")
    if config.sequence_score_scale < 0 or config.geometry_score_weight < 0:
        raise ValueError("likelihood weights must be non-negative")
    if config.missing_geometry_penalty < 0:
        raise ValueError("missing geometry penalty must be non-negative")
    if config.insert_sd <= 0 or config.maximum_insert_z <= 0:
        raise ValueError("insert dispersion and maximum z must be positive")
    if not 0 < config.background_fraction < 1:
        raise ValueError("background fraction must be in (0, 1)")
    if not config.alternate_fractions:
        raise ValueError("at least one alternate fraction is required")
    if any(value <= 0 or value + config.background_fraction >= 1 for value in config.alternate_fractions):
        raise ValueError("alternate fractions must leave positive major mixture mass")
    if config.maximum_major_basin_paths < 1:
        raise ValueError("maximum_major_basin_paths must be positive")
    if min(
        config.factor_prior_weight,
        config.ordered_specific_run_weight,
        config.shared_transition_vote_weight,
        config.joint_pair_likelihood_weight,
        config.joint_interval_vote_weight,
        config.joint_placement_ambiguity_penalty,
        config.marginal_mate_alignment_weight,
        config.conditional_linkage_weight,
        config.relative_linkage_weight,
    ) < 0:
        raise ValueError("soft prior and ordered vote weights must be non-negative")
    if config.minimum_shared_fragment_support < 2:
        raise ValueError("shared transition support must be at least two fragments")
    if config.maximum_joint_placements < 1:
        raise ValueError("maximum_joint_placements must be positive")
    if config.scoring_flank_bases < 0:
        raise ValueError("scoring_flank_bases must be non-negative")
    if config.minimum_positive_relative_linkage_fragments < 0:
        raise ValueError("relative linkage fragment support must be non-negative")
    if config.relative_linkage_clip <= 0:
        raise ValueError("relative_linkage_clip must be positive")
    if bool(config.scoring_left_flank) != bool(config.scoring_right_flank):
        raise ValueError("fixed scoring flanks must be supplied together")
    if any(
        set(sequence) - {"A", "C", "G", "T"}
        for sequence in (config.scoring_left_flank, config.scoring_right_flank)
    ):
        raise ValueError("fixed scoring flanks must contain only A/C/G/T")


def _read_offsets(sequence: str, candidate: str, kmer: int, minimum: int) -> list[int]:
    positions: dict[str, list[int]] = {}
    for path_position in range(len(candidate) - kmer + 1):
        word = candidate[path_position : path_position + kmer]
        positions.setdefault(word, []).append(path_position)
    offsets: dict[int, int] = {}
    for read_position in range(len(sequence) - kmer + 1):
        word = sequence[read_position : read_position + kmer]
        for path_position in positions.get(word, ()):
            offset = path_position - read_position
            offsets[offset] = offsets.get(offset, 0) + 1
    if not offsets:
        return []
    best = max(offsets.values())
    if best < minimum:
        return []
    return sorted(offset for offset, count in offsets.items() if count == best)


def _fragment_geometry_score(
    candidate: str,
    pair: PairObservation,
    config: FragmentLikelihoodConfig,
) -> tuple[float, str]:
    first = _read_offsets(pair.r1, candidate, config.mapping_kmer, config.minimum_mapping_kmers)
    second = _read_offsets(
        reverse_complement(pair.r2), candidate, config.mapping_kmer, config.minimum_mapping_kmers
    )
    if not first or not second:
        return -config.missing_geometry_penalty, "mate_non_mapping"
    inserts = [
        right - left + config.read_length
        for left in first
        for right in second
        if right >= left
    ]
    if not inserts:
        return -config.missing_geometry_penalty, "wrong_order"
    z_score = min(abs(value - config.expected_insert_mean) / config.insert_sd for value in inserts)
    bounded = min(z_score, config.maximum_insert_z + 2.0)
    scale = 0.5 * config.maximum_insert_z**2
    score = 0.5 * (config.maximum_insert_z**2 - bounded**2) / max(scale, 1e-12)
    return score, "compatible" if z_score <= config.maximum_insert_z else "insert_outlier"


def _log_mixture(weights: tuple[float, ...], scores: tuple[np.ndarray, ...]) -> np.ndarray:
    stacked = np.vstack(
        [math.log(weight) + score for weight, score in zip(weights, scores, strict=True)]
    )
    return logsumexp(stacked, axis=0)


def _candidate_scores(
    candidate: str,
    scoring_candidate: str,
    pairs_by_id: dict[str, PairObservation],
    fragment_ids: tuple[str, ...],
    embedding,
    config: FragmentLikelihoodConfig,
) -> tuple[
    np.ndarray,
    dict[str, int],
    dict[str, int],
    dict[str, "_JointPlacement"],
    dict[str, int],
    float,
    float,
    np.ndarray,
]:
    sequence_similarity = candidate_fragment_similarity(candidate, embedding)
    scores = config.sequence_score_scale * (2.0 * sequence_similarity - 1.0)
    geometry_reasons: dict[str, int] = {}
    if config.geometry_score_weight:
        geometry = []
        for fragment_id in fragment_ids:
            value, reason = _fragment_geometry_score(candidate, pairs_by_id[fragment_id], config)
            geometry.append(value)
            geometry_reasons[reason] = geometry_reasons.get(reason, 0) + 1
        scores = scores + config.geometry_score_weight * np.asarray(geometry)
    joint_reasons: dict[str, int] = {}
    joint_profiles: dict[str, _JointPlacement] = {}
    if config.joint_pair_likelihood_weight or config.joint_interval_vote_weight:
        positions = _candidate_kmer_positions(candidate, config.mapping_kmer)
        joint = []
        for fragment_id in fragment_ids:
            value, reason, profile = _joint_fragment_score(
                candidate, positions, pairs_by_id[fragment_id], config
            )
            joint.append(value)
            joint_reasons[reason] = joint_reasons.get(reason, 0) + 1
            if profile is not None:
                joint_profiles[fragment_id] = profile
        scores = scores + config.joint_pair_likelihood_weight * np.asarray(joint)
    conditional_reasons: dict[str, int] = {}
    marginal_values = []
    linkage_values = []
    if (
        config.marginal_mate_alignment_weight
        or config.conditional_linkage_weight
        or config.relative_linkage_weight
    ):
        scoring_positions = _candidate_kmer_positions(scoring_candidate, config.mapping_kmer)
        for fragment_id in fragment_ids:
            marginal, linkage, reason, profile = _conditional_fragment_scores(
                scoring_candidate,
                scoring_positions,
                pairs_by_id[fragment_id],
                config,
            )
            marginal_values.append(marginal)
            linkage_values.append(linkage)
            conditional_reasons[reason] = conditional_reasons.get(reason, 0) + 1
            if profile is not None:
                joint_profiles[fragment_id] = profile
        scores = scores + config.marginal_mate_alignment_weight * np.asarray(marginal_values)
        scores = scores + config.conditional_linkage_weight * np.asarray(linkage_values)
    return (
        scores,
        geometry_reasons,
        joint_reasons,
        joint_profiles,
        conditional_reasons,
        float(np.mean(marginal_values)) if marginal_values else 0.0,
        float(np.mean(linkage_values)) if linkage_values else 0.0,
        np.asarray(linkage_values, dtype=np.float64),
    )


@dataclass(frozen=True)
class _ReadPlacement:
    start: int
    seed_hits: int
    alignment_log_odds_per_base: float


@dataclass(frozen=True)
class _JointPlacement:
    r1_start: int
    r2_start: int
    insert: int
    insert_z: float
    score: float
    placement_pairs: int


def _candidate_kmer_positions(candidate: str, kmer: int) -> dict[str, tuple[int, ...]]:
    positions: dict[str, list[int]] = {}
    for start in range(len(candidate) - kmer + 1):
        word = candidate[start : start + kmer]
        positions.setdefault(word, []).append(start)
    return {word: tuple(values) for word, values in positions.items()}


def _alignment_log_odds_per_base(
    sequence: str,
    quality: str,
    candidate: str,
    start: int,
    fallback_phred: int = 20,
) -> float:
    if len(quality) != len(sequence) or any(ord(value) < 33 or ord(value) > 126 for value in quality):
        phreds = [fallback_phred] * len(sequence)
    else:
        phreds = [ord(value) - 33 for value in quality]
    total = 0.0
    reference = candidate[start : start + len(sequence)]
    for observed, expected, phred in zip(sequence, reference, phreds, strict=True):
        error = min(0.75, max(1e-6, 10 ** (-phred / 10)))
        probability = 1.0 - error if observed == expected else error / 3.0
        total += math.log(max(1e-12, probability) / 0.25)
    return total / max(1, len(sequence))


def _read_placements(
    sequence: str,
    quality: str,
    candidate: str,
    positions: dict[str, tuple[int, ...]],
    config: FragmentLikelihoodConfig,
) -> list[_ReadPlacement]:
    counts: dict[int, int] = {}
    for read_start in range(len(sequence) - config.mapping_kmer + 1):
        word = sequence[read_start : read_start + config.mapping_kmer]
        for candidate_start in positions.get(word, ()):
            offset = candidate_start - read_start
            if 0 <= offset and offset + len(sequence) <= len(candidate):
                counts[offset] = counts.get(offset, 0) + 1
    ranked = sorted(
        (
            _ReadPlacement(
                start=offset,
                seed_hits=hits,
                alignment_log_odds_per_base=_alignment_log_odds_per_base(
                    sequence, quality, candidate, offset
                ),
            )
            for offset, hits in counts.items()
            if hits >= config.minimum_mapping_kmers
        ),
        key=lambda row: (row.seed_hits, row.alignment_log_odds_per_base, -row.start),
        reverse=True,
    )
    return ranked[: config.maximum_joint_placements]


def _joint_fragment_score(
    candidate: str,
    positions: dict[str, tuple[int, ...]],
    pair: PairObservation,
    config: FragmentLikelihoodConfig,
) -> tuple[float, str, _JointPlacement | None]:
    first = _read_placements(pair.r1, pair.q1, candidate, positions, config)
    forward_r2 = reverse_complement(pair.r2)
    second = _read_placements(forward_r2, pair.q2[::-1], candidate, positions, config)
    if not first or not second:
        return -config.missing_geometry_penalty, "mate_non_mapping", None
    raw: list[tuple[float, _ReadPlacement, _ReadPlacement, int, float]] = []
    for left in first:
        for right in second:
            if right.start < left.start:
                continue
            insert = right.start - left.start + len(forward_r2)
            z_score = abs(insert - config.expected_insert_mean) / config.insert_sd
            bounded = min(z_score, config.maximum_insert_z + 2.0)
            geometry = (
                config.maximum_insert_z**2 - bounded**2
            ) / config.maximum_insert_z**2
            alignment = (
                left.alignment_log_odds_per_base + right.alignment_log_odds_per_base
            ) / (2.0 * math.log(4.0))
            raw.append((alignment + geometry, left, right, insert, z_score))
    if not raw:
        return -config.missing_geometry_penalty, "wrong_order", None
    raw.sort(key=lambda row: (row[0], -row[4], -row[1].start, -row[2].start), reverse=True)
    values = np.asarray([row[0] for row in raw], dtype=np.float64)
    marginalized = float(logsumexp(values) - math.log(len(values)))
    marginalized -= config.joint_placement_ambiguity_penalty * math.log1p(len(values) - 1)
    _, left, right, insert, z_score = raw[0]
    profile = _JointPlacement(
        r1_start=left.start,
        r2_start=right.start,
        insert=insert,
        insert_z=z_score,
        score=marginalized,
        placement_pairs=len(raw),
    )
    reason = "compatible" if z_score <= config.maximum_insert_z else "insert_outlier"
    return marginalized, reason, profile


def _conditional_fragment_scores(
    candidate: str,
    positions: dict[str, tuple[int, ...]],
    pair: PairObservation,
    config: FragmentLikelihoodConfig,
) -> tuple[float, float, str, _JointPlacement | None]:
    """Separate marginal mate alignment from conditional physical linkage."""
    first = _read_placements(pair.r1, pair.q1, candidate, positions, config)
    forward_r2 = reverse_complement(pair.r2)
    second = _read_placements(forward_r2, pair.q2[::-1], candidate, positions, config)
    if not first or not second:
        present = first or second
        if present:
            aligned = np.asarray(
                [row.alignment_log_odds_per_base / math.log(4.0) for row in present],
                dtype=np.float64,
            )
            marginal = 0.5 * (
                float(logsumexp(aligned) - math.log(len(aligned)))
                - config.missing_geometry_penalty
            )
        else:
            marginal = -config.missing_geometry_penalty
        return marginal, -config.missing_geometry_penalty, "mate_non_mapping", None
    first_values = np.asarray(
        [row.alignment_log_odds_per_base / math.log(4.0) for row in first],
        dtype=np.float64,
    )
    second_values = np.asarray(
        [row.alignment_log_odds_per_base / math.log(4.0) for row in second],
        dtype=np.float64,
    )
    marginal = 0.5 * (
        float(logsumexp(first_values) - math.log(len(first_values)))
        + float(logsumexp(second_values) - math.log(len(second_values)))
    )
    marginal -= 0.5 * config.joint_placement_ambiguity_penalty * (
        math.log1p(len(first_values) - 1) + math.log1p(len(second_values) - 1)
    )
    base_scores = []
    linked_scores = []
    profiles = []
    for left, left_value in zip(first, first_values, strict=True):
        for right, right_value in zip(second, second_values, strict=True):
            base = 0.5 * (float(left_value) + float(right_value))
            if right.start >= left.start:
                insert = right.start - left.start + len(forward_r2)
                z_score = abs(insert - config.expected_insert_mean) / config.insert_sd
            else:
                insert = right.start - left.start + len(forward_r2)
                z_score = config.maximum_insert_z + 2.0
            bounded = min(z_score, config.maximum_insert_z + 2.0)
            geometry = (
                config.maximum_insert_z**2 - bounded**2
            ) / config.maximum_insert_z**2
            base_scores.append(base)
            linked_scores.append(base + geometry)
            profiles.append((base + geometry, left, right, insert, z_score))
    base_array = np.asarray(base_scores, dtype=np.float64)
    linked_array = np.asarray(linked_scores, dtype=np.float64)
    linkage = float(logsumexp(linked_array) - logsumexp(base_array))
    profiles.sort(
        key=lambda row: (row[0], -row[4], -row[1].start, -row[2].start), reverse=True
    )
    _, left, right, insert, z_score = profiles[0]
    profile = _JointPlacement(
        r1_start=left.start,
        r2_start=right.start,
        insert=insert,
        insert_z=z_score,
        score=linkage,
        placement_pairs=len(profiles),
    )
    if right.start < left.start:
        reason = "wrong_order"
    else:
        reason = "compatible" if z_score <= config.maximum_insert_z else "insert_outlier"
    return marginal, linkage, reason, profile


def _common_scoring_flanks(
    pairs: list[PairObservation],
    candidate_sequences: list[str],
    config: FragmentLikelihoodConfig,
) -> tuple[str, str]:
    """Infer identical depth-leading oriented sphere flanks for every candidate."""
    if config.scoring_left_flank and config.scoring_right_flank:
        return config.scoring_left_flank, config.scoring_right_flank
    if not candidate_sequences or config.scoring_flank_bases == 0:
        return "", ""
    kmer = config.mapping_kmer
    fragment_support: dict[str, set[str]] = defaultdict(set)
    for pair in pairs:
        for sequence in (pair.r1, reverse_complement(pair.r2)):
            for start in range(len(sequence) - kmer + 1):
                word = sequence[start : start + kmer]
                if set(word) <= {"A", "C", "G", "T"}:
                    fragment_support[word].add(pair.pair_id)
    predecessors: dict[str, list[tuple[int, str]]] = defaultdict(list)
    successors: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for word, fragments in fragment_support.items():
        support = len(fragments)
        if support < config.minimum_fragment_support:
            continue
        predecessors[word[1:]].append((support, word))
        successors[word[:-1]].append((support, word))

    left_bases = []
    current = candidate_sequences[0][: kmer - 1]
    used: set[str] = set()
    for _ in range(config.scoring_flank_bases):
        choices = [row for row in predecessors.get(current, ()) if row[1] not in used]
        if not choices:
            break
        _, word = max(choices, key=lambda row: (row[0], row[1]))
        used.add(word)
        left_bases.append(word[0])
        current = word[:-1]

    right_bases = []
    current = candidate_sequences[0][-kmer + 1 :]
    used.clear()
    for _ in range(config.scoring_flank_bases):
        choices = [row for row in successors.get(current, ()) if row[1] not in used]
        if not choices:
            break
        _, word = max(choices, key=lambda row: (row[0], row[1]))
        used.add(word)
        right_bases.append(word[-1])
        current = word[1:]
    return "".join(reversed(left_bases)), "".join(right_bases)


def _ordered_pathlets(sequence: str, bases: int) -> list[str]:
    return [
        sequence[start : start + bases]
        for start in range(len(sequence) - bases + 1)
        if set(sequence[start : start + bases]) <= {"A", "C", "G", "T"}
    ]


def _longest_true_run(values: list[bool]) -> int:
    longest = current = 0
    for value in values:
        current = current + 1 if value else 0
        longest = max(longest, current)
    return longest


def _specific_path_votes(
    candidate: str,
    major_sequences: list[str],
    pairs_by_id: dict[str, PairObservation],
    fragment_ids: tuple[str, ...],
    config: FragmentLikelihoodConfig,
) -> tuple[np.ndarray, int, int]:
    """Return per-fragment ordered runs and replicated candidate-path support."""
    major_tokens = {
        token
        for sequence in major_sequences
        for token in _ordered_pathlets(sequence, config.pathlet_bases)
    }
    candidate_tokens = _ordered_pathlets(candidate, config.pathlet_bases)
    is_specific = [token not in major_tokens for token in candidate_tokens]
    observed_by_fragment = []
    runs = []
    for fragment_id in fragment_ids:
        pair = pairs_by_id[fragment_id]
        observed = set(_ordered_pathlets(pair.r1, config.pathlet_bases))
        observed.update(
            _ordered_pathlets(reverse_complement(pair.r2), config.pathlet_bases)
        )
        observed_by_fragment.append(observed)
        runs.append(
            _longest_true_run(
                [specific and token in observed for specific, token in zip(is_specific, candidate_tokens)]
            )
        )
    support = [
        sum(token in observed for observed in observed_by_fragment) if specific else 0
        for specific, token in zip(is_specific, candidate_tokens)
    ]
    shared_run = _longest_true_run(
        [value >= config.minimum_shared_fragment_support for value in support]
    )
    supporting_fragments = sum(value > 0 for value in runs)
    return np.log1p(np.asarray(runs, dtype=np.float64)), shared_run, supporting_fragments


def _candidate_specific_blocks(
    candidate: str,
    major_sequences: list[str],
    kmer: int,
) -> tuple[list[int | None], int]:
    major_tokens = {
        major[start : start + kmer]
        for major in major_sequences
        for start in range(len(major) - kmer + 1)
    }
    block_ids: list[int | None] = []
    block = -1
    previous_specific = False
    for start in range(len(candidate) - kmer + 1):
        specific = candidate[start : start + kmer] not in major_tokens
        if specific and not previous_specific:
            block += 1
        block_ids.append(block if specific else None)
        previous_specific = specific
    return block_ids, block + 1


def _observed_specific_blocks(
    read: str,
    candidate: str,
    placement_start: int,
    block_ids: list[int | None],
    kmer: int,
) -> set[int]:
    observed: set[int] = set()
    for read_start in range(len(read) - kmer + 1):
        candidate_start = placement_start + read_start
        block = block_ids[candidate_start]
        if block is None:
            continue
        if read[read_start : read_start + kmer] == candidate[candidate_start : candidate_start + kmer]:
            observed.add(block)
    return observed


def _joint_interval_votes(
    candidate: str,
    major_sequences: list[str],
    pairs_by_id: dict[str, PairObservation],
    fragment_ids: tuple[str, ...],
    profiles: dict[str, _JointPlacement],
    config: FragmentLikelihoodConfig,
) -> tuple[np.ndarray, float, dict[str, int]]:
    """Score jointly placed mate anchors and replicated ordered branch blocks."""
    block_ids, block_count = _candidate_specific_blocks(
        candidate, major_sequences, config.mapping_kmer
    )
    block_support: dict[int, set[str]] = {}
    transition_support: dict[tuple[int, int], set[str]] = {}
    fragment_scores = []
    supporting_fragments = two_sided_fragments = 0
    for fragment_id in fragment_ids:
        profile = profiles.get(fragment_id)
        if profile is None or profile.insert_z > config.maximum_insert_z:
            fragment_scores.append(0.0)
            continue
        pair = pairs_by_id[fragment_id]
        left = _observed_specific_blocks(
            pair.r1,
            candidate,
            profile.r1_start,
            block_ids,
            config.mapping_kmer,
        )
        forward_r2 = reverse_complement(pair.r2)
        right = _observed_specific_blocks(
            forward_r2,
            candidate,
            profile.r2_start,
            block_ids,
            config.mapping_kmer,
        )
        observed = left | right
        if not observed:
            fragment_scores.append(0.0)
            continue
        supporting_fragments += 1
        for block in observed:
            block_support.setdefault(block, set()).add(fragment_id)
        transitions = {(first, second) for first in left for second in right if first < second}
        for transition in transitions:
            transition_support.setdefault(transition, set()).add(fragment_id)
        if left and right:
            two_sided_fragments += 1
            fragment_scores.append(math.log1p(len(observed)) + 0.5 * math.log1p(len(transitions)))
        else:
            fragment_scores.append(0.25 * math.log1p(len(observed)))
    shared_blocks = {
        block: len(support)
        for block, support in block_support.items()
        if len(support) >= config.minimum_shared_fragment_support
    }
    shared_transitions = {
        transition: len(support)
        for transition, support in transition_support.items()
        if len(support) >= config.minimum_shared_fragment_support
    }
    shared_bonus = 0.25 * sum(math.log1p(value) for value in shared_blocks.values())
    shared_bonus += sum(math.log1p(value) for value in shared_transitions.values())
    return np.asarray(fragment_scores, dtype=np.float64), shared_bonus, {
        "candidate_specific_blocks": block_count,
        "joint_interval_supporting_fragments": supporting_fragments,
        "joint_interval_two_sided_fragments": two_sided_fragments,
        "shared_specific_blocks": len(shared_blocks),
        "shared_block_transitions": len(shared_transitions),
    }


def _relative_linkage_scores(
    candidate_linkage: np.ndarray,
    major_linkage: np.ndarray,
    config: FragmentLikelihoodConfig,
) -> tuple[np.ndarray, int, bool, float]:
    """Contrast one candidate with the strongest leave-one-out major explanation."""
    if candidate_linkage.shape != major_linkage.shape:
        raise ValueError("candidate and major linkage vectors must have equal shape")
    delta = candidate_linkage - major_linkage
    clipped = np.clip(delta, -config.relative_linkage_clip, config.relative_linkage_clip)
    positive = int(np.sum(delta > 0.0))
    gate_pass = positive >= config.minimum_positive_relative_linkage_fragments
    if not gate_pass:
        clipped = np.minimum(clipped, 0.0)
    return clipped, positive, gate_pass, float(np.mean(delta)) if len(delta) else 0.0


def score_candidate_fair_paths(
    pairs: list[PairObservation],
    candidate_sequences: list[str],
    config: FragmentLikelihoodConfig,
) -> dict:
    """Compare one inferred major basin with candidate alternate mixtures.

    The eligible fragment rows are fixed before candidate scoring. Every retained
    fragment contributes to H0 and to every H1 candidate, including an explicit
    non-mapping or background contribution.
    """
    _validate_config(config)
    unique_candidates = list(dict.fromkeys(candidate_sequences))
    if len(unique_candidates) < 2:
        return {
            "status": "non_identifiable",
            "reason": "fewer_than_two_candidate_paths",
            "sequence": None,
            "candidate_count": len(unique_candidates),
        }
    embedding = build_fragment_pathlet_embedding(
        pairs,
        pathlet_bases=config.pathlet_bases,
        minimum_fragment_support=config.minimum_fragment_support,
        maximum_fragment_fraction=1.0,
    )
    graph = build_sphere_pathlet_graph(embedding)
    projection = project_sphere_branch_neighborhood(
        embedding, graph, radius=config.branch_radius
    )
    nonzero_rows = np.flatnonzero(np.diff(projection.embedding.matrix.indptr) > 0)
    if len(projection.original_branch_columns) == 0 or len(nonzero_rows) < config.minimum_eligible_fragments:
        return {
            "status": "non_identifiable",
            "reason": "insufficient_candidate_independent_branch_fragments",
            "sequence": None,
            "candidate_count": len(unique_candidates),
            "branch_seeds": len(projection.original_branch_columns),
            "eligible_fragments": len(nonzero_rows),
        }
    factors = factorize_sphere_paths(
        projection.embedding,
        projection.graph,
        components=2,
        graph_weight=config.graph_weight,
        seed=config.factor_seed,
        maximum_iterations=config.factor_iterations,
    )
    factor_mass = np.sum(factors.fragment_membership[nonzero_rows], axis=0)
    major_factor = int(np.argmax(factor_mass))
    factor_similarities = [
        factor_candidate_similarity(sequence, projection.embedding, factors)
        for sequence in unique_candidates
    ]
    candidate_factor = [int(np.argmax(values)) for values in factor_similarities]
    major_ranked = sorted(
        (
            (float(values[major_factor]), index)
            for index, values in enumerate(factor_similarities)
            if candidate_factor[index] == major_factor
        ),
        reverse=True,
    )
    # The depth-leading generated path remains a major-basin safety anchor even
    # when factor labels are noisy; it is never evaluated as its own alternate.
    major_indices = [index for _, index in major_ranked[: config.maximum_major_basin_paths]]
    if 0 not in major_indices:
        major_indices = [0, *major_indices[: config.maximum_major_basin_paths - 1]]
    major_indices = list(dict.fromkeys(major_indices))
    if config.hard_factor_filter:
        alternate_indices = [
            index
            for index in range(1, len(unique_candidates))
            if index not in major_indices and candidate_factor[index] != major_factor
        ]
    else:
        alternate_indices = list(range(1, len(unique_candidates)))
    if not alternate_indices:
        return {
            "status": "non_identifiable",
            "reason": "no_candidate_decodes_outside_major_basin",
            "sequence": None,
            "candidate_count": len(unique_candidates),
            "branch_seeds": len(projection.original_branch_columns),
            "eligible_fragments": len(nonzero_rows),
            "major_basin_sequences": [unique_candidates[index] for index in major_indices],
        }

    fragment_ids = tuple(projection.embedding.fragment_ids[index] for index in nonzero_rows)
    eligible_embedding = projection.embedding
    eligible_embedding = type(eligible_embedding)(
        fragment_ids=fragment_ids,
        vocabulary=eligible_embedding.vocabulary,
        matrix=eligible_embedding.matrix[nonzero_rows].tocsr(),
        document_frequency=eligible_embedding.document_frequency,
        inverse_document_frequency=eligible_embedding.inverse_document_frequency,
        pathlet_bases=eligible_embedding.pathlet_bases,
        minimum_fragment_support=eligible_embedding.minimum_fragment_support,
        maximum_fragment_fraction=eligible_embedding.maximum_fragment_fraction,
        stride=eligible_embedding.stride,
    )
    pairs_by_id = {pair.pair_id: pair for pair in pairs}
    left_flank, right_flank = _common_scoring_flanks(pairs, unique_candidates, config)
    all_scores: dict[int, np.ndarray] = {}
    geometry_diagnostics: dict[int, dict[str, int]] = {}
    joint_diagnostics: dict[int, dict[str, int]] = {}
    joint_profiles: dict[int, dict[str, _JointPlacement]] = {}
    conditional_diagnostics: dict[int, dict[str, int]] = {}
    marginal_alignment_means: dict[int, float] = {}
    conditional_linkage_means: dict[int, float] = {}
    conditional_linkage_values: dict[int, np.ndarray] = {}
    for index in sorted(set(major_indices + alternate_indices)):
        (
            all_scores[index],
            geometry_diagnostics[index],
            joint_diagnostics[index],
            joint_profiles[index],
            conditional_diagnostics[index],
            marginal_alignment_means[index],
            conditional_linkage_means[index],
            conditional_linkage_values[index],
        ) = _candidate_scores(
            unique_candidates[index],
            left_flank + unique_candidates[index] + right_flank,
            pairs_by_id,
            fragment_ids,
            eligible_embedding,
            config,
        )
    background_scores = np.zeros(len(fragment_ids), dtype=np.float64)
    multiplicity_correction = config.multiplicity_penalty * math.log1p(len(alternate_indices))
    rows = []
    for index in alternate_indices:
        candidate_major_indices = [value for value in major_indices if value != index]
        if not candidate_major_indices:
            candidate_major_indices = [0]
        major_stack = np.vstack([all_scores[value] for value in candidate_major_indices])
        major_scores = logsumexp(major_stack, axis=0) - math.log(len(candidate_major_indices))
        null_scores = _log_mixture(
            (1.0 - config.background_fraction, config.background_fraction),
            (major_scores, background_scores),
        )
        ordered_runs, shared_run, supporting_fragments = _specific_path_votes(
            unique_candidates[index],
            [unique_candidates[value] for value in candidate_major_indices],
            pairs_by_id,
            fragment_ids,
            config,
        )
        alternate_scores = (
            all_scores[index] + config.ordered_specific_run_weight * ordered_runs
        )
        if config.joint_interval_vote_weight:
            interval_scores, shared_interval_bonus, interval_diagnostics = _joint_interval_votes(
                unique_candidates[index],
                [unique_candidates[value] for value in candidate_major_indices],
                pairs_by_id,
                fragment_ids,
                joint_profiles[index],
                config,
            )
        else:
            interval_scores = np.zeros(len(fragment_ids), dtype=np.float64)
            shared_interval_bonus = 0.0
            interval_diagnostics = {
                "candidate_specific_blocks": 0,
                "joint_interval_supporting_fragments": 0,
                "joint_interval_two_sided_fragments": 0,
                "shared_specific_blocks": 0,
                "shared_block_transitions": 0,
            }
        alternate_scores = (
            alternate_scores + config.joint_interval_vote_weight * interval_scores
        )
        if config.relative_linkage_weight:
            major_linkage = np.max(
                np.vstack(
                    [conditional_linkage_values[value] for value in candidate_major_indices]
                ),
                axis=0,
            )
            (
                relative_linkage,
                positive_relative_fragments,
                relative_linkage_gate_pass,
                mean_relative_linkage,
            ) = _relative_linkage_scores(
                conditional_linkage_values[index], major_linkage, config
            )
            alternate_scores = (
                alternate_scores + config.relative_linkage_weight * relative_linkage
            )
        else:
            positive_relative_fragments = 0
            relative_linkage_gate_pass = True
            mean_relative_linkage = 0.0
        minor_factor = 1 - major_factor
        factor_log_prior = config.factor_prior_weight * float(
            factor_similarities[index][minor_factor] - factor_similarities[index][major_factor]
        )
        shared_vote_bonus = (
            config.shared_transition_vote_weight
            * math.log1p(shared_run)
            * math.log1p(supporting_fragments)
        )
        joint_interval_vote_bonus = (
            config.joint_interval_vote_weight * shared_interval_bonus
        )
        best_fraction = None
        best_log_bayes = -math.inf
        best_raw = -math.inf
        for alternate_fraction in config.alternate_fractions:
            alternative_scores = _log_mixture(
                (
                    1.0 - config.background_fraction - alternate_fraction,
                    alternate_fraction,
                    config.background_fraction,
                ),
                (major_scores, alternate_scores, background_scores),
            )
            raw = float(np.sum(alternative_scores - null_scores))
            adjusted = (
                raw
                - multiplicity_correction
                + factor_log_prior
                + shared_vote_bonus
                + joint_interval_vote_bonus
            )
            if adjusted > best_log_bayes:
                best_log_bayes = adjusted
                best_raw = raw
                best_fraction = alternate_fraction
        rows.append(
            {
                "sequence": unique_candidates[index],
                "factor": candidate_factor[index],
                "factor_similarity": [float(value) for value in factor_similarities[index]],
                "log_bayes_factor": best_log_bayes,
                "raw_log_bayes_factor": best_raw,
                "selected_alternate_fraction": best_fraction,
                "fragment_contributions": len(fragment_ids),
                "geometry_reasons": geometry_diagnostics[index],
                "joint_pair_reasons": joint_diagnostics[index],
                "conditional_linkage_reasons": conditional_diagnostics[index],
                "mean_marginal_mate_alignment": marginal_alignment_means[index],
                "mean_conditional_linkage_llr": conditional_linkage_means[index],
                "positive_relative_linkage_fragments": positive_relative_fragments,
                "relative_linkage_gate_pass": relative_linkage_gate_pass,
                "mean_relative_linkage_delta": mean_relative_linkage,
                "factor_log_prior": factor_log_prior,
                "longest_shared_specific_run": shared_run,
                "specific_supporting_fragments": supporting_fragments,
                "shared_transition_vote_bonus": shared_vote_bonus,
                "joint_interval_vote_bonus": joint_interval_vote_bonus,
                **interval_diagnostics,
                "major_basin_paths_for_candidate": len(candidate_major_indices),
            }
        )
    rows.sort(key=lambda row: (row["log_bayes_factor"], row["sequence"]), reverse=True)
    best = rows[0]
    runner = rows[1]["log_bayes_factor"] if len(rows) > 1 else -math.inf
    margin = math.inf if not math.isfinite(runner) else best["log_bayes_factor"] - runner
    if best["log_bayes_factor"] < config.minimum_log_bayes_factor:
        reason = "insufficient_fragment_background_likelihood"
    elif margin < config.minimum_log_bayes_factor_margin:
        reason = "competing_candidate_likelihood"
    else:
        reason = None
    return {
        "status": "reconstructed" if reason is None else "non_identifiable",
        "reason": reason,
        "sequence": best["sequence"] if reason is None else None,
        "candidate_count": len(unique_candidates),
        "alternate_candidate_count": len(alternate_indices),
        "branch_seeds": len(projection.original_branch_columns),
        "projected_pathlets": len(projection.embedding.vocabulary),
        "eligible_fragments": len(fragment_ids),
        "fragment_set_digest": _fragment_set_digest(fragment_ids),
        "major_factor": major_factor,
        "factor_mass": [float(value) for value in factor_mass],
        "scoring_left_flank_bases": len(left_flank),
        "scoring_right_flank_bases": len(right_flank),
        "major_basin_sequences": [unique_candidates[index] for index in major_indices],
        "best_log_bayes_factor": best["log_bayes_factor"],
        "log_bayes_factor_margin": margin,
        "multiplicity_correction": multiplicity_correction,
        "rows": rows,
    }


def _fragment_set_digest(fragment_ids: tuple[str, ...]) -> str:
    import hashlib

    return hashlib.sha256("\n".join(fragment_ids).encode()).hexdigest()


def score_candidate_fair_set(
    candidate_set: CandidatePathSet,
    config: FragmentLikelihoodConfig,
) -> dict:
    """Score paths from the existing bounded candidate generator."""
    return score_candidate_fair_paths(
        candidate_set.pairs,
        [candidate["sequence"] for candidate in candidate_set.candidates],
        config,
    )
