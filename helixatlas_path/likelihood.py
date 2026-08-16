"""Candidate-fair fragment/background likelihood over sphere branch paths."""

from __future__ import annotations

import math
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
    ) < 0:
        raise ValueError("soft prior and ordered vote weights must be non-negative")
    if config.minimum_shared_fragment_support < 2:
        raise ValueError("shared transition support must be at least two fragments")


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
    pairs_by_id: dict[str, PairObservation],
    fragment_ids: tuple[str, ...],
    embedding,
    config: FragmentLikelihoodConfig,
) -> tuple[np.ndarray, dict[str, int]]:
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
    return scores, geometry_reasons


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
    all_scores: dict[int, np.ndarray] = {}
    geometry_diagnostics: dict[int, dict[str, int]] = {}
    for index in sorted(set(major_indices + alternate_indices)):
        all_scores[index], geometry_diagnostics[index] = _candidate_scores(
            unique_candidates[index], pairs_by_id, fragment_ids, eligible_embedding, config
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
        minor_factor = 1 - major_factor
        factor_log_prior = config.factor_prior_weight * float(
            factor_similarities[index][minor_factor] - factor_similarities[index][major_factor]
        )
        shared_vote_bonus = (
            config.shared_transition_vote_weight
            * math.log1p(shared_run)
            * math.log1p(supporting_fragments)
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
                "factor_log_prior": factor_log_prior,
                "longest_shared_specific_run": shared_run,
                "specific_supporting_fragments": supporting_fragments,
                "shared_transition_vote_bonus": shared_vote_bonus,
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
