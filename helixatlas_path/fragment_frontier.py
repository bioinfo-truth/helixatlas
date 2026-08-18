"""Fragment-coherent, diversity-preserving path proposals on the k-mer sphere."""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass

from .residual_path import (
    EdgeKey,
    ResidualPathConfig,
    _SphereEdge,
    _best_path,
    _observed_graph,
)
from .solver import PairObservation


@dataclass(frozen=True)
class FragmentFrontierConfig:
    portfolio_beam_width: int = 512
    maximum_paths: int = 256
    edge_quota_fraction: float = 0.25
    coherence_quota_fraction: float = 0.50
    fragment_coherence_weight: float = 1.0
    minimum_histories_per_node: int = 0
    evidence_class_edges: tuple[tuple[EdgeKey, ...], ...] = ()
    evidence_class_traces: tuple[tuple[tuple[EdgeKey, ...], ...], ...] = ()
    maximum_evidence_states: int = 0


@dataclass
class _FragmentState:
    node: str
    path: tuple[str, ...]
    edge_score: float
    coherence_score: float
    node_visits: Counter[str]
    edge_visits: Counter[EdgeKey]
    recent_fragments: frozenset[str]
    route_fragments: frozenset[str]
    last_specific: bool
    specific_edges: int

    @property
    def portfolio_score(self) -> float:
        return self.edge_score + self.coherence_score


def _state_key(state: _FragmentState) -> tuple:
    return state.node, state.path


def _take_unique(
    selected: list[_FragmentState],
    candidates: list[_FragmentState],
    target_count: int,
) -> None:
    if len(selected) >= target_count:
        return
    existing = {_state_key(row) for row in selected}
    for row in candidates:
        key = _state_key(row)
        if key in existing:
            continue
        selected.append(row)
        existing.add(key)
        if len(selected) >= target_count:
            break


def _portfolio_select(
    expanded: list[_FragmentState], config: FragmentFrontierConfig
) -> list[_FragmentState]:
    evidence_order = _evidence_progress_order(expanded, config)
    width = config.portfolio_beam_width
    if config.maximum_evidence_states and evidence_order:
        width = max(width, min(config.maximum_evidence_states, len(evidence_order)))
    edge_quota = max(1, round(width * config.edge_quota_fraction))
    coherence_quota = max(1, round(width * config.coherence_quota_fraction))
    edge_order = sorted(
        expanded,
        key=lambda row: (row.edge_score, row.coherence_score, row.node, row.path),
        reverse=True,
    )
    coherence_order = sorted(
        expanded,
        key=lambda row: (row.portfolio_score, row.coherence_score, row.edge_score, row.path),
        reverse=True,
    )
    selected: list[_FragmentState] = []

    # Evidence-closure mode reserves one non-dominated partial path for every
    # (current node, observed evidence class, completion progress) state.  This
    # makes retention depend on the finite observed edge/linkage constraints,
    # rather than on an arbitrary number of globally ranked histories.
    _take_unique(selected, evidence_order, width)

    # A de Bruijn/sphere node is not a sufficient state once physical-fragment
    # history matters: several walks can reconverge on the same k-mer and diverge
    # again later.  Preserve a small number of distinct histories per active node
    # before global score quotas are applied.
    if config.minimum_histories_per_node:
        by_node: dict[str, list[_FragmentState]] = {}
        for row in coherence_order:
            by_node.setdefault(row.node, []).append(row)
        node_history_order = []
        for history_rank in range(config.minimum_histories_per_node):
            layer = [
                values[history_rank]
                for values in by_node.values()
                if len(values) > history_rank
            ]
            layer.sort(
                key=lambda row: (
                    row.portfolio_score, row.coherence_score, row.edge_score, row.path
                ),
                reverse=True,
            )
            node_history_order.extend(layer)
        _take_unique(selected, node_history_order, width)

    _take_unique(selected, edge_order, min(width, len(selected) + edge_quota))
    _take_unique(selected, coherence_order, min(width, len(selected) + coherence_quota))

    # Reserve one route per observed fragment signature. This keeps a coherent
    # low-depth walk alive when high-depth/error recombinants dominate one scalar
    # edge objective.
    best_by_route: dict[tuple, _FragmentState] = {}
    for row in coherence_order:
        signature = tuple(sorted(row.route_fragments))
        route_key = (
            (row.node, signature)
            if config.evidence_class_edges or config.evidence_class_traces
            else signature
        )
        previous = best_by_route.get(route_key)
        if previous is None or (
            row.portfolio_score, row.edge_score, row.path
        ) > (
            previous.portfolio_score, previous.edge_score, previous.path
        ):
            best_by_route[route_key] = row
    route_order = sorted(
        best_by_route.values(),
        key=lambda row: (row.portfolio_score, row.edge_score, row.path),
        reverse=True,
    )
    _take_unique(selected, route_order, width)
    _take_unique(selected, coherence_order, width)
    return selected[:width]


def _evidence_progress_order(
    expanded: list[_FragmentState], config: FragmentFrontierConfig
) -> list[_FragmentState]:
    classes = config.evidence_class_traces or tuple(
        (edges,) for edges in config.evidence_class_edges
    )
    if not classes:
        return []
    best: dict[tuple[str, int, tuple[int, ...]], _FragmentState] = {}
    for row in expanded:
        traversed = list(zip(row.path[:-1], row.path[1:], strict=True))
        for class_index, traces in enumerate(classes):
            progress = tuple(
                _ordered_trace_prefix(trace, traversed) for trace in traces
            )
            if not any(progress):
                continue
            key = (row.node, class_index, progress)
            previous = best.get(key)
            if previous is None or (
                row.portfolio_score,
                row.coherence_score,
                row.edge_score,
                row.path,
            ) > (
                previous.portfolio_score,
                previous.coherence_score,
                previous.edge_score,
                previous.path,
            ):
                best[key] = row
    return sorted(
        best.values(),
        key=lambda row: (
            row.portfolio_score, row.coherence_score, row.edge_score, row.path
        ),
        reverse=True,
    )


def _ordered_trace_prefix(
    trace: tuple[EdgeKey, ...], traversed: list[EdgeKey]
) -> int:
    matched = 0
    for edge in traversed:
        if matched < len(trace) and edge == trace[matched]:
            matched += 1
    return matched


def _fragment_path_frontier(
    graph: dict[str, dict[str, _SphereEdge]],
    entrance: str,
    exit_node: str,
    major_edges: set[EdgeKey],
    residual_config: ResidualPathConfig,
    frontier_config: FragmentFrontierConfig,
) -> tuple[list[dict], int, int, dict]:
    states = [
        _FragmentState(
            entrance,
            (entrance,),
            0.0,
            0.0,
            Counter({entrance: 1}),
            Counter(),
            frozenset(),
            frozenset(),
            False,
            0,
        )
    ]
    expanded_states = 0
    peak_states = 1
    maximum_reconverged_nodes = 0
    maximum_node_history_count = 1
    maximum_evidence_reservations = 0
    evidence_reservation_cap_hit = False
    for step in range(residual_config.path_edges):
        expanded: list[_FragmentState] = []
        for state in states:
            for successor, observed in graph.get(state.node, {}).items():
                edge = (state.node, successor)
                if state.node_visits[successor] >= residual_config.maximum_node_visits:
                    continue
                if state.edge_visits[edge] >= residual_config.maximum_edge_visits:
                    continue
                node_visits = state.node_visits.copy()
                node_visits[successor] += 1
                edge_visits = state.edge_visits.copy()
                edge_visits[edge] += 1
                if step + 1 - len(edge_visits) > residual_config.maximum_repeat_edges:
                    continue
                support = frozenset(observed.fragments)
                specific = edge not in major_edges
                if specific:
                    reward = (
                        math.log1p(len(support))
                        if len(support) >= residual_config.minimum_replicated_edge_fragments
                        else -residual_config.singleton_edge_penalty
                    )
                else:
                    reward = 1e-6 * math.log1p(len(support))
                overlap = support & state.recent_fragments
                coherence_gain = (
                    frontier_config.fragment_coherence_weight * math.log1p(len(overlap))
                    if specific or state.last_specific
                    else 0.0
                )
                route = state.route_fragments | support if specific else state.route_fragments
                expanded.append(_FragmentState(
                    successor,
                    state.path + (successor,),
                    state.edge_score + reward,
                    state.coherence_score + coherence_gain,
                    node_visits,
                    edge_visits,
                    support,
                    route,
                    specific,
                    state.specific_edges + int(specific),
                ))
        expanded_states += len(expanded)
        if not expanded:
            states = []
            break
        histories_by_node = Counter(row.node for row in expanded)
        maximum_reconverged_nodes = max(
            maximum_reconverged_nodes,
            sum(count > 1 for count in histories_by_node.values()),
        )
        maximum_node_history_count = max(
            maximum_node_history_count,
            max(histories_by_node.values(), default=0),
        )
        evidence_reservations = len(_evidence_progress_order(expanded, frontier_config))
        maximum_evidence_reservations = max(
            maximum_evidence_reservations, evidence_reservations
        )
        if (
            frontier_config.maximum_evidence_states
            and evidence_reservations > frontier_config.maximum_evidence_states
        ):
            evidence_reservation_cap_hit = True
        states = _portfolio_select(expanded, frontier_config)
        peak_states = max(peak_states, len(states))
    completed = [row for row in states if row.node == exit_node]
    by_sequence = {}
    for state in completed:
        sequence = entrance + "".join(node[-1] for node in state.path[1:])
        by_sequence[sequence] = {
            "sequence": sequence,
            "edges": list(zip(state.path[:-1], state.path[1:], strict=True)),
            "edge_score": state.edge_score,
            "fragment_coherence_score": state.coherence_score,
            "proposal_score": state.portfolio_score,
            "specific_edges": state.specific_edges,
            "route_fragment_count": len(state.route_fragments),
            "paired_score_posterior": 0.0,
        }
    rows = sorted(
        by_sequence.values(),
        key=lambda row: (
            row["proposal_score"], row["fragment_coherence_score"], row["edge_score"],
            row["sequence"],
        ),
        reverse=True,
    )
    diagnostics = {
        "completed_path_count_before_limit": len(rows),
        "path_output_truncated": len(rows) > frontier_config.maximum_paths,
        "maximum_reconverged_nodes": maximum_reconverged_nodes,
        "maximum_node_history_count": maximum_node_history_count,
        "maximum_evidence_reservations": maximum_evidence_reservations,
        "evidence_reservation_cap_hit": evidence_reservation_cap_hit,
    }
    return (
        rows[: frontier_config.maximum_paths],
        expanded_states,
        peak_states,
        diagnostics,
    )


def propose_fragment_aware_frontier(
    pairs: list[PairObservation],
    entrance: str,
    exit_node: str,
    residual_config: ResidualPathConfig,
    frontier_config: FragmentFrontierConfig | None = None,
) -> dict:
    """Return a bounded observed path frontier plus the H0 path component."""
    frontier_config = frontier_config or FragmentFrontierConfig()
    if frontier_config.portfolio_beam_width < 4:
        raise ValueError("portfolio beam width must be at least four")
    if frontier_config.maximum_paths < 1:
        raise ValueError("maximum_paths must be positive")
    if frontier_config.minimum_histories_per_node < 0:
        raise ValueError("minimum histories per node must be non-negative")
    if frontier_config.maximum_evidence_states < 0:
        raise ValueError("maximum evidence states must be non-negative")
    graph = _observed_graph(pairs, residual_config)
    major, major_states = _best_path(
        graph,
        entrance,
        exit_node,
        residual_config,
        lambda _edge, observed: math.log1p(len(observed.fragments)),
    )
    if major is None:
        return {
            "status": "non_identifiable",
            "reason": "no_complete_major_path",
            "major_path": None,
            "rows": [],
            "expanded_states": major_states,
            "portfolio_peak_states": 0,
            "reference_candidate_count": 0,
        }
    rows, frontier_states, peak_states, diagnostics = _fragment_path_frontier(
        graph,
        entrance,
        exit_node,
        set(major["edges"]),
        residual_config,
        frontier_config,
    )
    rows = [row for row in rows if row["sequence"] != major["sequence"]]
    for rank, row in enumerate(rows, 1):
        row["proposal_rank"] = rank
    return {
        "status": "proposed" if rows else "non_identifiable",
        "reason": None if rows else "no_distinct_fragment_coherent_paths",
        "major_path": major["sequence"],
        "rows": rows,
        "path_count": len(rows),
        "expanded_states": major_states + frontier_states,
        "portfolio_peak_states": peak_states,
        **diagnostics,
        "reference_candidate_count": 0,
    }


def propose_adaptive_fragment_frontier(
    pairs: list[PairObservation],
    entrance: str,
    exit_node: str,
    residual_config: ResidualPathConfig,
    initial_config: FragmentFrontierConfig | None = None,
    expanded_config: FragmentFrontierConfig | None = None,
) -> dict:
    """Expand a saturated fragment frontier once, without consulting truth.

    Saturation is defined operationally: the retained state count reaches the
    configured initial beam width at any step.  Candidate identity, rank, and
    downstream presence calls are deliberately absent from the trigger.
    """
    initial_config = initial_config or FragmentFrontierConfig()
    expanded_config = expanded_config or FragmentFrontierConfig(
        portfolio_beam_width=768,
        maximum_paths=initial_config.maximum_paths,
        edge_quota_fraction=initial_config.edge_quota_fraction,
        coherence_quota_fraction=initial_config.coherence_quota_fraction,
        fragment_coherence_weight=initial_config.fragment_coherence_weight,
    )
    if expanded_config.portfolio_beam_width <= initial_config.portfolio_beam_width:
        raise ValueError("expanded beam width must exceed the initial beam width")

    initial = propose_fragment_aware_frontier(
        pairs, entrance, exit_node, residual_config, initial_config
    )
    saturated = (
        initial["portfolio_peak_states"] >= initial_config.portfolio_beam_width
    )
    selected = initial
    total_expanded_states = initial["expanded_states"]
    if saturated:
        selected = propose_fragment_aware_frontier(
            pairs, entrance, exit_node, residual_config, expanded_config
        )
        total_expanded_states += selected["expanded_states"]

    return {
        **selected,
        "expanded_states": total_expanded_states,
        "selected_run_expanded_states": selected["expanded_states"],
        "initial_portfolio_peak_states": initial["portfolio_peak_states"],
        "adaptive_expanded": saturated,
        "adaptive_trigger": "initial_frontier_saturated" if saturated else None,
        "adaptive_run_count": 2 if saturated else 1,
        "selected_beam_width": (
            expanded_config.portfolio_beam_width
            if saturated
            else initial_config.portfolio_beam_width
        ),
        "final_frontier_saturated": (
            selected["portfolio_peak_states"]
            >= (
                expanded_config.portfolio_beam_width
                if saturated
                else initial_config.portfolio_beam_width
            )
        ),
        "reference_candidate_count": 0,
    }
