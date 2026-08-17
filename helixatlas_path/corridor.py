"""Joint paired-fragment compression of an observed sphere-path frontier."""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass

import numpy as np
from scipy.special import logsumexp

from pilot import reverse_complement

from .likelihood import (
    FragmentLikelihoodConfig,
    _candidate_kmer_positions,
    _common_scoring_flanks,
    _read_placements,
)
from .paired_residual import _unlinked_mates
from .residual_path import (
    EdgeKey,
    ResidualPathConfig,
    _SphereEdge,
    _best_path,
    _observed_graph,
    pursue_residual_path,
)
from .solver import PairObservation


@dataclass(frozen=True)
class SphereCorridorConfig:
    expected_insert_mean: float
    insert_sd: float
    read_length: int = 150
    mapping_kmer: int = 21
    minimum_mapping_kmers: int = 3
    maximum_joint_placements: int = 32
    scoring_flank_bases: int = 120
    maximum_paths: int = 64
    missing_log_likelihood: float = -6.0
    alternate_fractions: tuple[float, ...] = (0.05, 0.10, 0.20, 0.30, 0.40)
    pair_score_weight: float = 1.0


@dataclass
class _FrontierState:
    node: str
    path: tuple[str, ...]
    score: float
    node_visits: Counter[str]
    edge_visits: Counter[EdgeKey]


def _residual_path_frontier(
    graph: dict[str, dict[str, _SphereEdge]],
    entrance: str,
    exit_node: str,
    major_edges: set[EdgeKey],
    config: ResidualPathConfig,
    maximum_paths: int,
) -> tuple[list[dict], int]:
    """Keep a bounded active frontier rather than enumerate reference strains."""
    states = [
        _FrontierState(
            entrance, (entrance,), 0.0, Counter({entrance: 1}), Counter()
        )
    ]
    expanded_states = 0
    for step in range(config.path_edges):
        expanded: list[_FrontierState] = []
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
                if step + 1 - len(edge_visits) > config.maximum_repeat_edges:
                    continue
                support = len(observed.fragments)
                if edge in major_edges:
                    reward = 1e-6 * math.log1p(support)
                elif support >= config.minimum_replicated_edge_fragments:
                    reward = math.log1p(support)
                else:
                    reward = -config.singleton_edge_penalty
                expanded.append(
                    _FrontierState(
                        successor,
                        state.path + (successor,),
                        state.score + reward,
                        node_visits,
                        edge_visits,
                    )
                )
        expanded_states += len(expanded)
        if not expanded:
            break
        expanded.sort(key=lambda row: (row.score, row.node, row.path), reverse=True)
        states = expanded[: config.beam_width]
    completed = [row for row in states if row.node == exit_node]
    by_sequence = {}
    for state in completed:
        sequence = entrance + "".join(node[-1] for node in state.path[1:])
        by_sequence[sequence] = {
            "sequence": sequence,
            "edges": list(zip(state.path[:-1], state.path[1:], strict=True)),
            "edge_score": state.score,
        }
    rows = sorted(
        by_sequence.values(), key=lambda row: (row["edge_score"], row["sequence"]), reverse=True
    )
    return rows[:maximum_paths], expanded_states


def _joint_log_likelihood(
    pair: PairObservation,
    candidate: str,
    positions: dict[str, tuple[int, ...]],
    config: SphereCorridorConfig,
) -> tuple[float, int]:
    placement_config = FragmentLikelihoodConfig(
        expected_insert_mean=config.expected_insert_mean,
        insert_sd=config.insert_sd,
        read_length=config.read_length,
        mapping_kmer=config.mapping_kmer,
        minimum_mapping_kmers=config.minimum_mapping_kmers,
        maximum_joint_placements=config.maximum_joint_placements,
    )
    first = _read_placements(pair.r1, pair.q1, candidate, positions, placement_config)
    forward_r2 = reverse_complement(pair.r2)
    second = _read_placements(
        forward_r2, pair.q2[::-1], candidate, positions, placement_config
    )
    values = []
    for left in first:
        for right in second:
            if right.start < left.start:
                continue
            insert = right.start - left.start + len(forward_r2)
            z_score = (insert - config.expected_insert_mean) / config.insert_sd
            # Convert the placement helper's per-base value back to a fragment
            # log likelihood.  Pair path decisions need the accumulated evidence
            # across both mates; averaging would nearly erase a few decisive bases.
            alignment = (
                len(pair.r1) * left.alignment_log_odds_per_base
                + len(forward_r2) * right.alignment_log_odds_per_base
            )
            values.append(alignment - 0.5 * z_score**2)
    if not values:
        return config.missing_log_likelihood, 0
    return float(logsumexp(values) - math.log(len(values))), len(values)


def _mixture_log_bayes_factor(
    major_values: np.ndarray,
    alternate_values: np.ndarray,
    fractions: tuple[float, ...],
) -> tuple[float, float]:
    best_gain, best_fraction = 0.0, 0.0
    for fraction in fractions:
        mixed = np.logaddexp(
            math.log1p(-fraction) + major_values,
            math.log(fraction) + alternate_values,
        )
        gain = float(np.sum(mixed - major_values))
        if gain > best_gain:
            best_gain, best_fraction = gain, fraction
    return best_gain, best_fraction


def _distribution(rows: list[dict], score_key: str) -> dict:
    if not rows:
        return {"entropy": 0.0, "effective_paths": 0.0, "top_posterior": 0.0}
    scores = np.asarray([row[score_key] for row in rows], dtype=np.float64)
    probabilities = np.exp(scores - logsumexp(scores))
    positive = probabilities > 0
    entropy = float(-np.sum(probabilities[positive] * np.log(probabilities[positive])))
    for row, probability in zip(rows, probabilities, strict=True):
        row[f"{score_key}_posterior"] = float(probability)
    return {
        "entropy": entropy,
        "effective_paths": math.exp(entropy),
        "top_posterior": float(np.max(probabilities)),
    }


def rank_sphere_path_frontier(
    pairs: list[PairObservation],
    entrance: str,
    exit_node: str,
    residual_config: ResidualPathConfig,
    corridor_config: SphereCorridorConfig,
    *,
    scoring_pairs: list[PairObservation] | None = None,
) -> dict:
    """Jointly rank a bounded observed path frontier with all physical pairs."""
    if corridor_config.insert_sd <= 0 or corridor_config.maximum_paths < 2:
        raise ValueError("insert_sd must be positive and maximum_paths at least two")
    unlinked = _unlinked_mates(pairs)
    presence = pursue_residual_path(unlinked, entrance, exit_node, residual_config)
    graph = _observed_graph(unlinked, residual_config)
    major, major_states = _best_path(
        graph,
        entrance,
        exit_node,
        residual_config,
        lambda _key, edge: math.log1p(len(edge.fragments)),
    )
    if major is None:
        return {
            "status": "non_identifiable", "reason": "no_complete_major_path",
            "rows": [], "reference_candidate_count": 0,
            "expanded_states": major_states,
        }
    candidates, frontier_states = _residual_path_frontier(
        graph,
        entrance,
        exit_node,
        set(major["edges"]),
        residual_config,
        corridor_config.maximum_paths + 1,
    )
    candidates = [row for row in candidates if row["sequence"] != major["sequence"]]
    candidates = candidates[: corridor_config.maximum_paths]
    if not candidates:
        return {
            "status": "non_identifiable", "reason": "no_distinct_residual_paths",
            "major_path": major["sequence"], "rows": [], "reference_candidate_count": 0,
            "expanded_states": major_states + frontier_states,
        }
    likelihood_config = FragmentLikelihoodConfig(
        mapping_kmer=corridor_config.mapping_kmer,
        minimum_mapping_kmers=corridor_config.minimum_mapping_kmers,
        scoring_flank_bases=corridor_config.scoring_flank_bases,
    )
    left, right = _common_scoring_flanks(
        unlinked, [major["sequence"], *(row["sequence"] for row in candidates)], likelihood_config
    )
    physical_pairs = pairs if scoring_pairs is None else scoring_pairs
    extended_major = left + major["sequence"] + right
    major_positions = _candidate_kmer_positions(extended_major, corridor_config.mapping_kmer)
    major_values = []
    major_placements = 0
    for pair in physical_pairs:
        value, placements = _joint_log_likelihood(
            pair, extended_major, major_positions, corridor_config
        )
        major_values.append(value)
        major_placements += placements
    major_array = np.asarray(major_values, dtype=np.float64)
    for row in candidates:
        specific_edges = set(row["edges"]) - set(major["edges"])
        row["specific_edges"] = len(specific_edges)
        # Presence evidence is handled by H0/H1.  Conditional path identity uses
        # mean residual-edge support so a path is not preferred merely because it
        # contains a longer variant block.
        row["edge_identity_score"] = row["edge_score"] / max(1, len(specific_edges))
        extended = left + row["sequence"] + right
        positions = _candidate_kmer_positions(extended, corridor_config.mapping_kmer)
        alternate_values = []
        placements = 0
        for pair in physical_pairs:
            value, count = _joint_log_likelihood(pair, extended, positions, corridor_config)
            alternate_values.append(value)
            placements += count
        pair_gain, fraction = _mixture_log_bayes_factor(
            major_array,
            np.asarray(alternate_values, dtype=np.float64),
            corridor_config.alternate_fractions,
        )
        row["pair_log_bayes_factor"] = pair_gain
        row["fitted_alternate_fraction"] = fraction
        row["joint_placement_count"] = placements
        row["paired_score"] = row["edge_identity_score"] + corridor_config.pair_score_weight * pair_gain
    edge_order = sorted(candidates, key=lambda row: (row["edge_identity_score"], row["sequence"]), reverse=True)
    paired_order = sorted(candidates, key=lambda row: (row["paired_score"], row["sequence"]), reverse=True)
    for rank, row in enumerate(edge_order, 1):
        row["edge_rank"] = rank
    for rank, row in enumerate(paired_order, 1):
        row["paired_rank"] = rank
    edge_distribution = _distribution(candidates, "edge_identity_score")
    paired_distribution = _distribution(candidates, "paired_score")
    paired_order = sorted(candidates, key=lambda row: row["paired_rank"])
    return {
        "status": "ranked",
        "reason": None,
        "presence_status": presence["status"],
        "presence_net_gain": presence.get("net_gain", 0.0),
        "major_path": major["sequence"],
        "best_edge_path": edge_order[0]["sequence"],
        "best_paired_path": paired_order[0]["sequence"],
        "path_count": len(candidates),
        "physical_pair_count": len(physical_pairs),
        "major_joint_placement_count": major_placements,
        "scoring_left_flank_bases": len(left),
        "scoring_right_flank_bases": len(right),
        "edge_distribution": edge_distribution,
        "paired_distribution": paired_distribution,
        "effective_path_compression": edge_distribution["effective_paths"] - paired_distribution["effective_paths"],
        "expanded_states": major_states + frontier_states,
        "reference_candidate_count": 0,
        "rows": paired_order,
    }
