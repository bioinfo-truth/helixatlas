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


@dataclass
class _Edge:
    count: int
    fragments: set[str]
    fragment_quality_log_odds: dict[str, float]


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


def reconstruct_secondary_path(
    pairs: list[PairObservation], entrance: str, exit_node: str, config: SolverConfig
) -> dict:
    """Return a secondary path or an explicit non-identifiable result."""
    if not pairs:
        return {"status": "non_identifiable", "reason": "no_reads", "sequence": None, "candidate_count": 0}
    graph = _graph(pairs, config)
    candidates = _enumerate_paths(graph, entrance, exit_node, config)
    if len(candidates) < 2:
        return {
            "status": "non_identifiable",
            "reason": "fewer_than_two_complete_paths",
            "sequence": None,
            "candidate_count": len(candidates),
            "observed_edges": sum(len(row) for row in graph.values()),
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
        score = (
            candidate["depth_score"]
            + 0.20 * pair_bonus
            - config.repeat_copy_penalty_weight * repeat_copy_penalty
            + config.quality_score_weight * quality_log_odds
        )
        ranked.append((score, independent, repeat_copy_penalty, quality_log_odds, candidate))
    ranked.sort(key=lambda row: (row[0], row[1], row[3], -row[2], row[4]["sequence"]), reverse=True)
    best = ranked[0]
    runner_score = ranked[1][0] if len(ranked) > 1 else -math.inf
    margin = math.inf if not math.isfinite(runner_score) else (best[0] - runner_score) / max(abs(best[0]), 1e-9)
    if best[1] < config.minimum_fragments:
        reason = "insufficient_independent_fragments"
    elif config.use_base_qualities and best[3] < config.minimum_quality_log_odds:
        reason = "insufficient_quality_likelihood"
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
            "score_margin": margin,
            "observed_edges": sum(len(row) for row in graph.values()),
        }
    return {
        "status": "reconstructed",
        "reason": None,
        "sequence": best[4]["sequence"],
        "candidate_count": len(candidates),
        "independent_fragments": best[1],
        "repeat_copy_penalty": best[2],
        "quality_log_odds": best[3],
        "score": best[0],
        "score_margin": margin,
        "path_edges": len(best[4]["edges"]),
        "repeat_edges": best[4]["repeat_edges"],
        "observed_edges": sum(len(row) for row in graph.values()),
        "unsupported_edge_fraction": 0.0,
    }
