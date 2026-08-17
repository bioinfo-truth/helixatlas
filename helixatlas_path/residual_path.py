"""Candidate-free residual path pursuit on the observed k-mer sphere.

The caller first fits one depth-leading entrance-to-exit path (H0), then asks
whether unexplained, independently replicated edges support one coherent added
path (H1).  Reference strain sequences are deliberately absent from this API.
"""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from typing import Callable, Iterable

from pilot import reverse_complement

from .solver import PairObservation


EdgeKey = tuple[str, str]


@dataclass(frozen=True)
class ResidualPathConfig:
    kmer: int = 21
    path_edges: int = 340
    beam_width: int = 128
    minimum_replicated_edge_fragments: int = 2
    minimum_residual_fragments: int = 2
    minimum_net_gain: float = 0.0
    fallback_base_error_rate: float = 0.01
    maximum_node_visits: int = 6
    maximum_edge_visits: int = 5
    maximum_repeat_edges: int = 40
    singleton_edge_penalty: float = 0.25


@dataclass
class _SphereEdge:
    fragments: set[str]


@dataclass
class _SearchState:
    node: str
    path: tuple[str, ...]
    score: float
    node_visits: Counter[str]
    edge_visits: Counter[EdgeKey]


def _observed_graph(
    pairs: Iterable[PairObservation], config: ResidualPathConfig
) -> dict[str, dict[str, _SphereEdge]]:
    """Build an orientation-complete graph with fragment-deduplicated support."""
    fragments: dict[EdgeKey, set[str]] = defaultdict(set)
    for pair in pairs:
        for sequence in (pair.r1, pair.r2):
            for oriented in (sequence, reverse_complement(sequence)):
                for start in range(len(oriented) - config.kmer + 1):
                    word = oriented[start : start + config.kmer]
                    if set(word) <= {"A", "C", "G", "T"}:
                        fragments[word[:-1], word[1:]].add(pair.pair_id)
    graph: dict[str, dict[str, _SphereEdge]] = defaultdict(dict)
    for (left, right), support in fragments.items():
        graph[left][right] = _SphereEdge(support)
    return graph


def _best_path(
    graph: dict[str, dict[str, _SphereEdge]],
    entrance: str,
    exit_node: str,
    config: ResidualPathConfig,
    edge_score: Callable[[EdgeKey, _SphereEdge], float],
) -> tuple[dict | None, int]:
    """Return one bounded best path; do not materialize the candidate path set."""
    if len(entrance) != config.kmer - 1 or len(exit_node) != config.kmer - 1:
        raise ValueError("entrance and exit must be (k-1)-mer nodes")
    if config.path_edges < 1 or config.beam_width < 1:
        raise ValueError("path_edges and beam_width must be positive")
    states = [
        _SearchState(
            entrance,
            (entrance,),
            0.0,
            Counter({entrance: 1}),
            Counter(),
        )
    ]
    expanded_states = 0
    for step in range(config.path_edges):
        expanded: list[_SearchState] = []
        for state in states:
            for successor, observed in graph.get(state.node, {}).items():
                edge = (state.node, successor)
                if state.node_visits[successor] >= config.maximum_node_visits:
                    continue
                if state.edge_visits[edge] >= config.maximum_edge_visits:
                    continue
                node_visits = state.node_visits.copy()
                node_visits[successor] += 1
                edge_visits = state.edge_visits.copy()
                edge_visits[edge] += 1
                repeat_edges = step + 1 - len(edge_visits)
                if repeat_edges > config.maximum_repeat_edges:
                    continue
                expanded.append(
                    _SearchState(
                        successor,
                        state.path + (successor,),
                        state.score + edge_score(edge, observed),
                        node_visits,
                        edge_visits,
                    )
                )
        expanded_states += len(expanded)
        if not expanded:
            return None, expanded_states
        expanded.sort(key=lambda row: (row.score, row.node, row.path), reverse=True)
        states = expanded[: config.beam_width]
    completed = [row for row in states if row.node == exit_node]
    if not completed:
        return None, expanded_states
    best = max(completed, key=lambda row: (row.score, row.path))
    edges = list(zip(best.path[:-1], best.path[1:], strict=True))
    return {
        "sequence": entrance + "".join(node[-1] for node in best.path[1:]),
        "edges": edges,
        "score": best.score,
        "repeat_edges": len(edges) - len(set(edges)),
    }, expanded_states


def _base_error_rate(pairs: list[PairObservation], fallback: float) -> float:
    rates = []
    for pair in pairs:
        for sequence, quality in ((pair.r1, pair.q1), (pair.r2, pair.q2)):
            if len(quality) != len(sequence):
                continue
            rates.extend(10 ** (-(ord(char) - 33) / 10) for char in quality if 33 <= ord(char) <= 126)
    if not rates:
        return fallback
    return sum(rates) / len(rates)


def _binomial_log_likelihood_gain(successes: int, failures: int, null_probability: float) -> float:
    trials = successes + failures
    if not trials:
        return 0.0
    fitted = successes / trials
    if fitted <= null_probability:
        return 0.0
    null_probability = min(max(null_probability, 1e-12), 1 - 1e-12)
    fitted = min(max(fitted, 1e-12), 1 - 1e-12)
    return successes * math.log(fitted / null_probability) + failures * math.log(
        (1 - fitted) / (1 - null_probability)
    )


def _specific_blocks(edges: list[EdgeKey], background: set[EdgeKey]) -> list[tuple[int, int]]:
    blocks = []
    start = None
    for index, edge in enumerate(edges + [("", "")]):
        if edge not in background and start is None:
            start = index
        elif edge in background and start is not None:
            blocks.append((start, index))
            start = None
    return blocks


def pursue_residual_path(
    pairs: list[PairObservation],
    entrance: str,
    exit_node: str,
    config: ResidualPathConfig | None = None,
) -> dict:
    """Compare H0 major/error with H1 H0 plus one residual sphere path.

    The returned path is discovered directly in the observed graph.  Truth and
    reference candidates are not accepted, which keeps both the inference and
    its work accounting independent of the theoretical strain catalogue size.
    """
    config = config or ResidualPathConfig()
    graph = _observed_graph(pairs, config)
    observed_edges = sum(len(successors) for successors in graph.values())
    if not pairs:
        return {"status": "non_identifiable", "reason": "no_reads", "added_path": None}

    major, major_states = _best_path(
        graph,
        entrance,
        exit_node,
        config,
        lambda _key, edge: math.log1p(len(edge.fragments)),
    )
    if major is None:
        return {
            "status": "non_identifiable",
            "reason": "no_complete_major_path",
            "added_path": None,
            "observed_edges": observed_edges,
            "expanded_states": major_states,
        }
    major_edges = set(major["edges"])

    def residual_score(key: EdgeKey, edge: _SphereEdge) -> float:
        support = len(edge.fragments)
        if key in major_edges:
            return 1e-6 * math.log1p(support)
        if support >= config.minimum_replicated_edge_fragments:
            return math.log1p(support)
        return -config.singleton_edge_penalty

    added, residual_states = _best_path(graph, entrance, exit_node, config, residual_score)
    if added is None or added["sequence"] == major["sequence"]:
        return {
            "status": "h0_sufficient",
            "reason": "no_distinct_complete_residual_path",
            "major_path": major["sequence"],
            "added_path": None,
            "observed_edges": observed_edges,
            "expanded_states": major_states + residual_states,
        }

    added_edges = set(added["edges"])
    added_specific = added_edges - major_edges
    major_specific = major_edges - added_edges
    replicated = {
        edge for edge in added_specific
        if len(graph[edge[0]][edge[1]].fragments) >= config.minimum_replicated_edge_fragments
    }
    added_fragments = set().union(
        *(graph[left][right].fragments for left, right in replicated)
    ) if replicated else set()
    major_fragments = set().union(
        *(graph[left][right].fragments for left, right in major_specific)
    ) if major_specific else set()
    ambiguous = added_fragments & major_fragments
    residual_only = added_fragments - ambiguous
    major_only = major_fragments - ambiguous
    blocks = _specific_blocks(added["edges"], major_edges)
    base_error = _base_error_rate(pairs, config.fallback_base_error_rate)
    # At a fixed branch, a substitution must choose one of three non-reference
    # bases.  Searching its location is handled separately by the MDL penalty.
    null_probability = min(0.05, max(1e-6, base_error / 3.0))
    log_likelihood_gain = _binomial_log_likelihood_gain(
        len(residual_only), len(major_only), null_probability
    )
    # One branch can be proposed at any path position, with three base choices.
    # Each extra disconnected residual block pays that search cost again.
    description_length_penalty = len(blocks) * math.log1p(3 * config.path_edges)
    net_gain = log_likelihood_gain - description_length_penalty
    passes_support = (
        len(residual_only) >= config.minimum_residual_fragments and bool(replicated)
    )
    status = "h1_added" if passes_support and net_gain >= config.minimum_net_gain else "h0_sufficient"
    reason = "residual_path_beats_error_model" if status == "h1_added" else "residual_path_does_not_pay_complexity"
    return {
        "status": status,
        "reason": reason,
        "major_path": major["sequence"],
        "added_path": added["sequence"],
        "major_depth_score": major["score"] / config.path_edges,
        "residual_search_score": added["score"],
        "added_specific_edges": len(added_specific),
        "replicated_specific_edges": len(replicated),
        "residual_blocks": len(blocks),
        "residual_fragments": len(residual_only),
        "major_fragments": len(major_only),
        "ambiguous_fragments": len(ambiguous),
        "base_error_rate": base_error,
        "null_event_probability": null_probability,
        "log_likelihood_gain": log_likelihood_gain,
        "description_length_penalty": description_length_penalty,
        "net_gain": net_gain,
        "observed_edges": observed_edges,
        "expanded_states": major_states + residual_states,
        "reference_candidate_count": 0,
    }
