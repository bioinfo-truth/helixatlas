"""Exact-depth grouping for locally unique placements in the bounded engine."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from time import perf_counter

from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_inference_engine import Inference, infer_local


@dataclass(frozen=True)
class GroupedInference:
    status: str
    inference: Inference | None
    owners: dict[str, tuple[str, ...]]
    index_seconds: float
    recognition_seconds: float


def infer_exact_depth(seed, fragments, config=GrowthConfig()):
    """Share recognition among exact observations when every group is unique."""
    started = perf_counter()
    by_molecule = {seed.pair_id: seed}
    groups = defaultdict(list)
    for fragment in fragments:
        name = fragment.pair_id
        if not isinstance(name, str) or not name:
            raise ValueError("nonempty physical molecule id required")
        if name in by_molecule:
            if fragment != by_molecule[name]:
                raise ValueError("one molecule id has conflicting read content")
            continue
        by_molecule[name] = fragment
        groups[fragment.r1, fragment.r2, fragment.q1, fragment.q2].append(fragment)
    ordered = [tuple(sorted(rows, key=lambda row: row.pair_id)) for rows in groups.values()]
    owners = {rows[0].pair_id: tuple(row.pair_id for row in rows) for rows in ordered}
    indexed = perf_counter()
    # To detect the first new placement of an identical group, two independent
    # members suffice. Before that placement, interchangeable witnesses share
    # a layout; the extra member is free to take the new placement.
    probe = infer_local(seed, (row for group in ordered for row in group[:2]), config)
    if probe.status != "bounded_complete":
        return GroupedInference(probe.status, None, owners, indexed - started, perf_counter() - indexed)
    if any(row.symbolic or len(row.local) != 1 for row in probe.growth.molecules.values()):
        return GroupedInference("grouped_placement_unresolved", None, owners,
                                indexed - started, perf_counter() - indexed)
    compact = infer_local(seed, (rows[0] for rows in ordered), config)
    if compact.status != "bounded_complete":
        return GroupedInference(compact.status, None, owners, indexed - started, perf_counter() - indexed)
    if any(compact.growth.molecules[group[0].pair_id] != probe.growth.molecules[row.pair_id]
           for group in ordered for row in group[:2]):
        return GroupedInference("grouped_placement_unresolved", None, owners,
                                indexed - started, perf_counter() - indexed)
    return GroupedInference(compact.status, compact, owners, indexed - started, perf_counter() - indexed)
