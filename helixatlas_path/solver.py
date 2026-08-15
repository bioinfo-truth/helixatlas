"""Deterministic bounded local path solver with explicit abstention."""

from __future__ import annotations

import base64
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from helixatlas_sphere.codec import decode_sequence
from helixatlas_sphere.store import iter_observations, validate_store
from pilot import reverse_complement


@dataclass(frozen=True)
class PairObservation:
    pair_id: str
    r1: str
    r2: str
    q1: str = ""
    q2: str = ""


@dataclass(frozen=True)
class SolverConfig:
    kmer: int = 21
    minimum_edge_count: int = 1
    beam_width: int = 32
    minimum_fragments: int = 1
    minimum_score_margin: float = 0.0
    use_pair_identity: bool = True
    maximum_path_edges: int = 220
    maximum_node_visits: int = 1
    maximum_edge_visits: int = 1
    maximum_repeat_edges: int = 0
    repeat_copy_penalty_weight: float = 0.0
    use_base_qualities: bool = False
    quality_score_weight: float = 0.0
    minimum_quality_log_odds: float = -1_000_000_000.0
    quality_multiple_testing_penalty: float = 1.0
    missing_quality_phred: int = 20
    use_pair_geometry: bool = False
    expected_insert_mean: float | None = None
    insert_sd: float = 30.0
    read_length: int = 150
    minimum_pair_kmers: int = 3
    maximum_pair_z: float = 3.0
    pair_geometry_weight: float = 0.0
    minimum_compatible_pairs: int = 0
    minimum_joint_log_odds: float = -1_000_000_000.0
    ordered_span_weight: float = 0.0
    minimum_ordered_spanning_fragments: int = 0


@dataclass
class _Edge:
    count: int
    fragments: set[str]
    fragment_quality_log_odds: dict[str, float]


@dataclass
class CandidatePathSet:
    """Opaque candidate-generation result consumed by statistical scoring."""

    pairs: list[PairObservation]
    graph: dict[str, dict[str, _Edge]]
    candidates: list[dict]


def observations_from_store(store: str | Path) -> list[PairObservation]:
    """Load exact ordered pairs through the validated V20R public boundary."""
    validate_store(store)
    output = []
    for row in iter_observations(store):
        output.append(
            PairObservation(
                pair_id=row["pair_id"],
                r1=decode_sequence(row["r1"]["sequence"]),
                r2=decode_sequence(row["r2"]["sequence"]),
                q1=base64.b64decode(row["r1"]["quality"], validate=True).decode("ascii"),
                q2=base64.b64decode(row["r2"]["quality"], validate=True).decode("ascii"),
            )
        )
    return output


def _quality_log_odds(quality: str, fallback_phred: int) -> float:
    """Log odds that every base in a k-mer is correct rather than erroneous."""
    if not quality or any(ord(char) < 33 or ord(char) > 126 for char in quality):
        phreds = [fallback_phred] * max(1, len(quality))
    else:
        phreds = [ord(char) - 33 for char in quality]
    log_correct = sum(math.log1p(-(10 ** (-score / 10))) for score in phreds if score > 0)
    if any(score == 0 for score in phreds):
        probability_correct = 0.0
    else:
        probability_correct = math.exp(log_correct)
    probability_error = max(1e-12, 1.0 - probability_correct)
    return math.log(max(1e-12, probability_correct) / probability_error)


def _graph(pairs: Iterable[PairObservation], config: SolverConfig) -> dict[str, dict[str, _Edge]]:
    counts: Counter[tuple[str, str]] = Counter()
    fragments: dict[tuple[str, str], set[str]] = defaultdict(set)
    quality_support: dict[tuple[str, str], dict[str, float]] = defaultdict(dict)
    quality_enabled = config.use_base_qualities or config.quality_score_weight != 0.0
    for pair_index, pair in enumerate(pairs):
        for mate_index, (sequence, raw_quality) in enumerate(((pair.r1, pair.q1), (pair.r2, pair.q2)), 1):
            fragment = pair.pair_id if config.use_pair_identity else f"{pair_index}:{mate_index}"
            quality = raw_quality if len(raw_quality) == len(sequence) else chr(config.missing_quality_phred + 33) * len(sequence)
            for oriented, oriented_quality in ((sequence, quality), (reverse_complement(sequence), quality[::-1])):
                for start in range(len(oriented) - config.kmer + 1):
                    word = oriented[start : start + config.kmer]
                    if set(word) <= {"A", "C", "G", "T"}:
                        edge = (word[:-1], word[1:])
                        counts[edge] += 1
                        fragments[edge].add(fragment)
                        if quality_enabled:
                            value = _quality_log_odds(
                                oriented_quality[start : start + config.kmer], config.missing_quality_phred
                            )
                            quality_support[edge][fragment] = max(
                                value, quality_support[edge].get(fragment, -math.inf)
                            )
    graph: dict[str, dict[str, _Edge]] = defaultdict(dict)
    for (left, right), count in counts.items():
        if count >= config.minimum_edge_count:
            graph[left][right] = _Edge(count, fragments[(left, right)], quality_support[(left, right)])
    return graph


def _enumerate_paths(
    graph: dict[str, dict[str, _Edge]], entrance: str, exit_node: str, config: SolverConfig
) -> list[dict]:
    if len(entrance) != config.kmer - 1 or len(exit_node) != config.kmer - 1:
        raise ValueError("entrance and exit must be (k-1)-mer nodes")
    if min(config.maximum_node_visits, config.maximum_edge_visits) < 1:
        raise ValueError("visit limits must be positive")
    if config.maximum_repeat_edges < 0:
        raise ValueError("maximum_repeat_edges must be non-negative")
    states = [(entrance, (entrance,), 0.0, Counter({entrance: 1}), Counter())]
    completed: dict[str, dict] = {}
    for _ in range(config.maximum_path_edges):
        expanded = []
        for node, path, score, node_visits, edge_visits in states:
            for successor, edge in graph.get(node, {}).items():
                traversed_edge = (node, successor)
                if node_visits[successor] >= config.maximum_node_visits:
                    continue
                if edge_visits[traversed_edge] >= config.maximum_edge_visits:
                    continue
                next_path = path + (successor,)
                next_nodes = node_visits.copy()
                next_nodes[successor] += 1
                next_edges = edge_visits.copy()
                next_edges[traversed_edge] += 1
                repeat_edges = len(next_path) - 1 - len(next_edges)
                if repeat_edges > config.maximum_repeat_edges:
                    continue
                next_score = score + math.log1p(edge.count)
                if successor == exit_node:
                    sequence = entrance + "".join(value[-1] for value in next_path[1:])
                    edges = list(zip(next_path[:-1], next_path[1:], strict=True))
                    mean_log = next_score / max(1, len(edges))
                    completed[sequence] = {
                        "sequence": sequence,
                        "path": next_path,
                        "edges": edges,
                        "depth_score": mean_log,
                        "repeat_edges": repeat_edges,
                    }
                else:
                    expanded.append((successor, next_path, next_score, next_nodes, next_edges))
        if not expanded:
            break
        expanded.sort(key=lambda row: (row[2] / len(row[1]), row[0], row[1]), reverse=True)
        states = expanded[: config.beam_width]
    return sorted(completed.values(), key=lambda row: (row["depth_score"], row["sequence"]), reverse=True)


def _repeat_copy_fit(candidate: dict, dominant_edges: set[tuple[str, str]], graph: dict[str, dict[str, _Edge]]) -> float:
    """Return a normalized Poisson deviance penalty for repeated specific edges."""
    multiplicity = Counter(edge for edge in candidate["edges"] if edge not in dominant_edges)
    if not multiplicity or max(multiplicity.values()) == 1:
        return 0.0
    observed = {edge: graph[edge[0]][edge[1]].count for edge in multiplicity}
    scale = sum(observed.values()) / sum(multiplicity.values())
    deviance = 0.0
    for edge, copies in multiplicity.items():
        actual = observed[edge]
        expected = max(1e-9, scale * copies)
        if actual:
            deviance += 2.0 * (actual * math.log(actual / expected) - (actual - expected))
        else:
            deviance += 2.0 * expected
    return deviance / max(1, sum(observed.values()))


def _read_offsets(
    sequence: str,
    positions: dict[tuple[str, str], list[int]],
    kmer: int,
    minimum: int,
) -> list[int]:
    """Return every equally best path offset supported by enough read k-mers.

    Keeping tied offsets matters in repeats: choosing the left-most occurrence can
    manufacture an impossible insert even when another copy has valid geometry.
    """
    offsets: Counter[int] = Counter()
    for read_position in range(len(sequence) - kmer + 1):
        edge = (
            sequence[read_position : read_position + kmer - 1],
            sequence[read_position + 1 : read_position + kmer],
        )
        for path_position in positions.get(edge, ()):
            offsets[path_position - read_position] += 1
    if not offsets:
        return []
    best_count = max(offsets.values())
    if best_count < minimum:
        return []
    return sorted(offset for offset, count in offsets.items() if count == best_count)


def _pair_geometry(
    candidate: dict,
    pairs: list[PairObservation],
    dominant_edges: set[tuple[str, str]],
    config: SolverConfig,
) -> dict[str, int | float]:
    if config.expected_insert_mean is None or config.insert_sd <= 0:
        return {
            "informative_pairs": 0,
            "compatible_pairs": 0,
            "incompatible_pairs": 0,
            "duplicate_pairs": 0,
            "geometry_score": 0.0,
            "mean_best_insert_z": 0.0,
        }
    positions: dict[tuple[str, str], list[int]] = defaultdict(list)
    for index, edge in enumerate(candidate["edges"]):
        positions[edge].append(index)
    specific = set(candidate["edges"]) - dominant_edges
    informative = compatible = incompatible = duplicate_pairs = 0
    geometry_score = 0.0
    best_z_scores = []
    seen_observations: set[tuple[str, str]] = set()
    for pair in pairs:
        observation_key = (pair.r1, pair.r2)
        if observation_key in seen_observations:
            duplicate_pairs += 1
            continue
        seen_observations.add(observation_key)
        forward_r2 = reverse_complement(pair.r2)
        r1_edges = {
            (pair.r1[index : index + config.kmer - 1], pair.r1[index + 1 : index + config.kmer])
            for index in range(len(pair.r1) - config.kmer + 1)
        }
        r2_edges = {
            (forward_r2[index : index + config.kmer - 1], forward_r2[index + 1 : index + config.kmer])
            for index in range(len(forward_r2) - config.kmer + 1)
        }
        if not ((r1_edges | r2_edges) & specific):
            continue
        first_offsets = _read_offsets(pair.r1, positions, config.kmer, config.minimum_pair_kmers)
        second_offsets = _read_offsets(forward_r2, positions, config.kmer, config.minimum_pair_kmers)
        if not first_offsets or not second_offsets:
            continue
        informative += 1
        implied = [
            second - first + config.read_length
            for first in first_offsets
            for second in second_offsets
            if second >= first
        ]
        if implied:
            z_score = min(abs(value - config.expected_insert_mean) / config.insert_sd for value in implied)
        else:
            z_score = config.maximum_pair_z + 2.0
        best_z_scores.append(z_score)
        # A bounded normal log-likelihood ratio replaces the former +/-1 vote.
        # A fragment at the library mean receives positive evidence, a fragment
        # at the compatibility boundary is neutral, and implausible geometry is
        # increasingly (but boundedly) negative.
        bounded_z = min(z_score, config.maximum_pair_z + 2.0)
        geometry_score += 0.5 * (config.maximum_pair_z**2 - bounded_z**2)
        if implied and z_score <= config.maximum_pair_z:
            compatible += 1
        else:
            incompatible += 1
    return {
        "informative_pairs": informative,
        "compatible_pairs": compatible,
        "incompatible_pairs": incompatible,
        "duplicate_pairs": duplicate_pairs,
        "geometry_score": geometry_score,
        "mean_best_insert_z": sum(best_z_scores) / max(1, len(best_z_scores)),
    }


def paired_path_constraints(
    candidate_set: CandidatePathSet,
    config: SolverConfig,
    pairs: list[PairObservation] | None = None,
) -> dict:
    """Summarize how joint paired-fragment geometry compresses path candidates.

    Candidate generation remains fixed.  Callers may supply a deterministic prefix
    of observations to obtain a constraint curve without rebuilding the graph.  The
    effective candidate count is ``exp(entropy)`` after a softmax over the same
    weighted geometry likelihood used by the caller.
    """
    observations = candidate_set.pairs if pairs is None else pairs
    candidates = candidate_set.candidates
    if len(candidates) < 2:
        return {
            "candidate_count": max(0, len(candidates) - 1),
            "pair_count": len(observations),
            "unique_pair_observations": len({(row.r1, row.r2) for row in observations}),
            "informative_candidate_count": 0,
            "effective_candidate_count": 0.0,
            "surviving_candidate_count": 0,
            "top_sequence": None,
            "rows": [],
        }
    dominant_edges = set(candidates[0]["edges"])
    rows = []
    for candidate in candidates[1:]:
        geometry = _pair_geometry(candidate, observations, dominant_edges, config)
        rows.append(
            {
                "sequence": candidate["sequence"],
                "path_edges": len(candidate["edges"]),
                **geometry,
                "weighted_geometry_log_likelihood": config.pair_geometry_weight * geometry["geometry_score"],
            }
        )
    maximum = max(row["weighted_geometry_log_likelihood"] for row in rows)
    unnormalized = [math.exp(row["weighted_geometry_log_likelihood"] - maximum) for row in rows]
    total = sum(unnormalized)
    probabilities = [value / total for value in unnormalized]
    for row, probability in zip(rows, probabilities, strict=True):
        row["geometry_posterior"] = probability
    entropy = -sum(value * math.log(value) for value in probabilities if value > 0)
    rows.sort(
        key=lambda row: (
            row["weighted_geometry_log_likelihood"],
            row["compatible_pairs"],
            -row["incompatible_pairs"],
            row["sequence"],
        ),
        reverse=True,
    )
    return {
        "candidate_count": len(rows),
        "pair_count": len(observations),
        "unique_pair_observations": len({(row.r1, row.r2) for row in observations}),
        "informative_candidate_count": sum(row["informative_pairs"] > 0 for row in rows),
        "effective_candidate_count": math.exp(entropy),
        "surviving_candidate_count": sum(
            maximum - row["weighted_geometry_log_likelihood"] <= 2.0 for row in rows
        ),
        "top_sequence": rows[0]["sequence"],
        "top_geometry_posterior": rows[0]["geometry_posterior"],
        "rows": rows,
    }


def _ordered_spanning_fragments(sequence: str, pairs: list[PairObservation]) -> int:
    """Count fragments containing the complete candidate traversal in one mate."""
    reverse = reverse_complement(sequence)
    return sum(
        sequence in pair.r1 or reverse in pair.r1 or sequence in pair.r2 or reverse in pair.r2
        for pair in pairs
    )


def generate_candidate_paths(
    pairs: list[PairObservation], entrance: str, exit_node: str, config: SolverConfig
) -> CandidatePathSet:
    """Generate bounded paths without applying a biological call threshold."""
    graph = _graph(pairs, config)
    candidates = _enumerate_paths(graph, entrance, exit_node, config)
    return CandidatePathSet(pairs=pairs, graph=graph, candidates=candidates)


def score_secondary_candidates(candidate_set: CandidatePathSet, config: SolverConfig) -> dict:
    """Compare major/error, alternate, and non-identifiable path hypotheses."""
    pairs, graph, candidates = candidate_set.pairs, candidate_set.graph, candidate_set.candidates
    if not pairs:
        return {
            "status": "non_identifiable",
            "reason": "no_reads",
            "sequence": None,
            "candidate_count": 0,
            "hypotheses": {"major_only_or_error": 0.0, "alternate": None, "non_identifiable": True},
        }
    if len(candidates) < 2:
        return {
            "status": "non_identifiable",
            "reason": "fewer_than_two_complete_paths",
            "sequence": None,
            "candidate_count": len(candidates),
            "observed_edges": sum(len(row) for row in graph.values()),
            "hypotheses": {"major_only_or_error": 0.0, "alternate": None, "non_identifiable": True},
        }
    dominant = candidates[0]
    dominant_edges = set(dominant["edges"])
    ranked = []
    for candidate in candidates[1:]:
        specific = list(dict.fromkeys(edge for edge in candidate["edges"] if edge not in dominant_edges))
        support: Counter[str] = Counter()
        quality_by_fragment: dict[str, float] = defaultdict(float)
        for left, right in specific:
            support.update(graph[left][right].fragments)
            for fragment, value in graph[left][right].fragment_quality_log_odds.items():
                quality_by_fragment[fragment] += value / config.kmer
        required = max(1, min(3, math.ceil(len(specific) * 0.10)))
        independent = sum(count >= required for count in support.values())
        pair_bonus = math.log1p(independent) if config.use_pair_identity else 0.0
        raw_quality_log_odds = sum(
            quality_by_fragment[fragment] for fragment, count in support.items() if count >= required
        )
        quality_log_odds = raw_quality_log_odds - config.quality_multiple_testing_penalty * math.log1p(
            sum(len(row) for row in graph.values())
        )
        repeat_copy_penalty = _repeat_copy_fit(candidate, dominant_edges, graph)
        geometry = _pair_geometry(candidate, pairs, dominant_edges, config) if config.use_pair_geometry else {
            "informative_pairs": 0,
            "compatible_pairs": 0,
            "incompatible_pairs": 0,
            "duplicate_pairs": 0,
            "geometry_score": 0.0,
            "mean_best_insert_z": 0.0,
        }
        ordered_spans = _ordered_spanning_fragments(candidate["sequence"], pairs)
        geometry["ordered_spanning_fragments"] = ordered_spans
        score = (
            candidate["depth_score"]
            + 0.20 * pair_bonus
            - config.repeat_copy_penalty_weight * repeat_copy_penalty
            + config.quality_score_weight * quality_log_odds
            + config.pair_geometry_weight * geometry["geometry_score"]
            + config.ordered_span_weight * math.log1p(ordered_spans)
        )
        ranked.append((score, independent, repeat_copy_penalty, quality_log_odds, geometry, candidate))
    ranked.sort(
        key=lambda row: (
            row[0],
            row[4]["ordered_spanning_fragments"],
            row[4]["compatible_pairs"],
            row[1],
            row[3],
            -row[2],
            row[5]["sequence"],
        ),
        reverse=True,
    )
    best = ranked[0]
    runner_score = ranked[1][0] if len(ranked) > 1 else -math.inf
    margin = math.inf if not math.isfinite(runner_score) else (best[0] - runner_score) / max(abs(best[0]), 1e-9)
    joint_log_odds = (
        best[3]
        + config.pair_geometry_weight * best[4]["geometry_score"]
        - config.repeat_copy_penalty_weight * best[2]
        + config.ordered_span_weight * math.log1p(best[4]["ordered_spanning_fragments"])
    )
    if best[1] < config.minimum_fragments:
        reason = "insufficient_independent_fragments"
    elif config.use_base_qualities and best[3] < config.minimum_quality_log_odds:
        reason = "insufficient_quality_likelihood"
    elif config.use_pair_geometry and best[4]["compatible_pairs"] < config.minimum_compatible_pairs:
        reason = "insufficient_compatible_pairs"
    elif joint_log_odds < config.minimum_joint_log_odds:
        reason = "insufficient_joint_likelihood"
    elif best[4]["ordered_spanning_fragments"] < config.minimum_ordered_spanning_fragments:
        reason = "insufficient_ordered_spanning_fragments"
    elif margin < config.minimum_score_margin:
        reason = "competing_path_margin"
    else:
        reason = None
    if reason:
        return {
            "status": "non_identifiable",
            "reason": reason,
            "sequence": None,
            "candidate_count": len(candidates),
            "independent_fragments": best[1],
            "repeat_copy_penalty": best[2],
            "quality_log_odds": best[3],
            "pair_geometry": best[4],
            "ordered_spanning_fragments": best[4]["ordered_spanning_fragments"],
            "joint_log_odds": joint_log_odds,
            "score_margin": margin,
            "observed_edges": sum(len(row) for row in graph.values()),
            "hypotheses": {
                "major_only_or_error": 0.0,
                "alternate": joint_log_odds,
                "non_identifiable": True,
            },
        }
    return {
        "status": "reconstructed",
        "reason": None,
        "sequence": best[5]["sequence"],
        "candidate_count": len(candidates),
        "independent_fragments": best[1],
        "repeat_copy_penalty": best[2],
        "quality_log_odds": best[3],
        "pair_geometry": best[4],
        "ordered_spanning_fragments": best[4]["ordered_spanning_fragments"],
        "joint_log_odds": joint_log_odds,
        "score": best[0],
        "score_margin": margin,
        "path_edges": len(best[5]["edges"]),
        "repeat_edges": best[5]["repeat_edges"],
        "observed_edges": sum(len(row) for row in graph.values()),
        "unsupported_edge_fraction": 0.0,
        "hypotheses": {
            "major_only_or_error": 0.0,
            "alternate": joint_log_odds,
            "non_identifiable": False,
        },
    }


def reconstruct_secondary_path(
    pairs: list[PairObservation], entrance: str, exit_node: str, config: SolverConfig
) -> dict:
    """Generate, score, and return a secondary path or explicit abstention."""
    return score_secondary_candidates(generate_candidate_paths(pairs, entrance, exit_node, config), config)
