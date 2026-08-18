"""Read-outcome-free reconvergence pressure on a fixed k-mer sphere corridor."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass


@dataclass(frozen=True)
class ReconvergenceGeometryConfig:
    kmer: int = 21
    saturation_width: int = 512
    history_count_cap: int = 1_000_000_000


def score_reconvergence_geometry(
    paths: list[str],
    config: ReconvergenceGeometryConfig | None = None,
) -> dict:
    """Count path-neutral walks in the union de Bruijn graph of fixed paths.

    This design-time score accepts sequences only.  It does not accept reads,
    qualities, fragment identities, coverage, caller outcomes, or truth labels.
    Walk counts are capped solely to keep the diagnostic bounded.
    """
    config = config or ReconvergenceGeometryConfig()
    if config.kmer < 2:
        raise ValueError("kmer must be at least two")
    if config.saturation_width < 1 or config.history_count_cap < 1:
        raise ValueError("geometry bounds must be positive")
    if len(paths) < 2:
        raise ValueError("at least two paths are required")
    lengths = {len(path) for path in paths}
    if len(lengths) != 1 or min(lengths) < config.kmer:
        raise ValueError("paths must have equal length and contain at least one k-mer")
    if any(set(path) - set("ACGT") for path in paths):
        raise ValueError("paths must contain uppercase A/C/G/T only")

    node_bases = config.kmer - 1
    entrance = paths[0][:node_bases]
    exit_node = paths[0][-node_bases:]
    if any(path[:node_bases] != entrance or path[-node_bases:] != exit_node for path in paths):
        raise ValueError("paths must share entrance and exit nodes")

    successors: dict[str, set[str]] = defaultdict(set)
    predecessors: dict[str, set[str]] = defaultdict(set)
    for path in paths:
        for index in range(len(path) - node_bases):
            left = path[index : index + node_bases]
            right = path[index + 1 : index + 1 + node_bases]
            successors[left].add(right)
            predecessors[right].add(left)

    counts = {entrance: 1}
    maximum_total_histories = 1
    maximum_same_node_histories = 1
    saturation_steps = 0
    reconverged_steps = 0
    for _step in range(len(paths[0]) - node_bases):
        following: dict[str, int] = defaultdict(int)
        for node, history_count in counts.items():
            for successor in successors.get(node, ()):
                following[successor] = min(
                    config.history_count_cap,
                    following[successor] + history_count,
                )
        counts = dict(following)
        total = sum(counts.values())
        same_node = max(counts.values(), default=0)
        maximum_total_histories = max(maximum_total_histories, total)
        maximum_same_node_histories = max(maximum_same_node_histories, same_node)
        saturation_steps += int(total >= config.saturation_width)
        reconverged_steps += int(same_node > 1)

    return {
        "geometry_only": True,
        "reads_or_caller_outcomes_accepted": False,
        "kmer": config.kmer,
        "path_bases": len(paths[0]),
        "path_edges": len(paths[0]) - node_bases,
        "input_path_count": len(paths),
        "union_node_count": len(set(successors) | set(predecessors)),
        "union_edge_count": sum(len(values) for values in successors.values()),
        "branch_node_count": sum(len(values) > 1 for values in successors.values()),
        "merge_node_count": sum(len(values) > 1 for values in predecessors.values()),
        "maximum_total_histories": maximum_total_histories,
        "maximum_same_node_histories": maximum_same_node_histories,
        "saturation_steps": saturation_steps,
        "reconverged_steps": reconverged_steps,
        "complete_walk_count": counts.get(exit_node, 0),
        "predicted_high_pressure": maximum_total_histories >= config.saturation_width,
        "history_count_capped": any(
            value >= config.history_count_cap for value in counts.values()
        ),
        "reference_candidate_count": 0,
    }
