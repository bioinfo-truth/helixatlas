"""Verify frontier candidates in a bounded, seed-rooted paired occurrence problem."""

from collections import defaultdict, deque
from dataclasses import dataclass

from scripts.fragment_multi_seed import _swap
from scripts.fragment_occurrence import OccurrenceFit, infer_occurrences
from scripts.fragment_raster import Projection


@dataclass(frozen=True)
class ContextAudit:
    fit: OccurrenceFit
    admitted_physical_ids: tuple[str, ...]
    unresolved_orientation_groups: int
    supported: dict[tuple[str, str], tuple[Projection, ...]]
    competing: dict[tuple[str, str], tuple[Projection, ...]]


def ancestral_scope(frontier):
    """Admit complete proposals and the selected original overlap witnesses behind them."""
    graph = frontier.graph
    orientations = defaultdict(set)
    queue = deque((group, option.reversed) for group in frontier.observations
                  for option in frontier.placements.get(graph.pairs[group], ()))
    while queue:
        group, reversed_ = queue.popleft()
        if reversed_ in orientations[group]:
            continue
        orientations[group].add(reversed_)
        for mate in (0, 1):
            for witnesses in frontier.observations[group].get((reversed_, mate), {}).values():
                for witness in witnesses.values():
                    source = witness.source
                    if source.group >= 0:
                        queue.append((source.group, source.reversed))
    return orientations


def audit_context(frontier, *, recognition_only=True):
    graph = frontier.graph
    orientations = ancestral_scope(frontier)
    rows, by_id = [], {}
    for group, poses in sorted(orientations.items()):
        if len(poses) != 1:
            continue
        switched, = poses
        pair = graph.pairs[group]
        for name in graph.members[pair]:
            row = graph.rows[name]
            rows.append(_swap(row) if switched else row)
            by_id[name] = pair, switched
    fit = infer_occurrences(graph.seed, rows, graph.config, seed_mate_offset=graph.seed_start,
                            seed_is_observation=True, compress_allocations=True, recognition_only=recognition_only,
                            path_state="constraints")
    exact = defaultdict(set)
    for layout, proofs in fit.inference.growth.proofs.items():
        if not proofs:
            continue
        for name in fit.owners[layout.molecule]:
            if name in by_id:
                pair, switched = by_id[name]
                exact[pair].add(Projection(layout.starts, switched))
    supported = {pair: matching for pair, options in frontier.placements.items()
                 if (matching := tuple(option for option in options if option in exact.get(pair, ())))}
    competing = {pair: tuple(sorted(extra)) for pair, options in exact.items()
                 if (extra := options.difference(frontier.placements.get(pair, ())))}
    return ContextAudit(fit, tuple(by_id), sum(len(poses) > 1 for poses in orientations.values()), supported, competing)
