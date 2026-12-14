"""Propose fragile junctions between observed, oriented fragment contexts."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import combinations

from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_growth_engine import Layout
from scripts.fragment_occurrence import OccurrenceFit, literal_anchor


@dataclass(frozen=True, order=True)
class Track:
    starts: tuple[int, int]
    arms: tuple[str, str]


@dataclass(frozen=True)
class Contact:
    paired_starts: tuple[int, int]
    bridge: tuple[Layout, ...]
    continuation: tuple[Layout, ...]
    distinct_continuation_starts: int
    continuation_by_reach: tuple[int, ...]


@dataclass(frozen=True)
class ContextShape:
    status: str
    contacts: tuple[Contact, ...] = ()
    tracks: int = 0
    indexed_pathlets: int = 0
    overlap_checks: int = 0
    reachability_checks: int = 0
    operations: int = 0


@dataclass(frozen=True)
class FrameWitness:
    direction: int
    offset: int
    paired_starts: tuple[tuple[int, int], ...]
    physical_ids: tuple[str, ...]


def compare_context_frames(near, alternate, *, length):
    """Report relative frames supported by physical pairs seen on both sides."""
    def fixed(report):
        poses = defaultdict(set)
        for row in report["placement_groups"]:
            switched = set(row["mate_order_swapped_ids"])
            for name in row["physical_ids"]:
                poses[name].add((tuple(row["starts"]), name in switched))
        return {name: next(iter(possible)) for name, possible in poses.items() if len(possible) == 1}

    left, right = fixed(near), fixed(alternate)
    support = defaultdict(dict)
    for name in sorted(left.keys() & right.keys()):
        a, first_swapped = left[name]
        b, second_swapped = right[name]
        if first_swapped == second_swapped:
            direction = 1
            offsets = (a[0] - b[0], a[1] - b[1])
        else:
            direction = -1
            offsets = (a[0] + b[1] + length - 1, a[1] + b[0] + length - 1)
        if offsets[0] == offsets[1]:
            support[direction, offsets[0]][name] = a
    candidates = tuple(FrameWitness(direction, offset, tuple(sorted(set(molecules.values()))), tuple(molecules))
                       for (direction, offset), molecules in sorted(support.items()))
    shared = left.keys() & right.keys()
    witnessed = (len(candidates) == 1 and len(candidates[0].paired_starts) >= 2
                 and len(candidates[0].physical_ids) == len(shared))
    return ("paired_frame_witnessed" if witnessed else "unresolved"), candidates


class _BudgetExhausted(Exception):
    pass


def _reach(root, alternatives, excluded, maximum_hops, spend):
    known = {root: 0}
    pending = alternatives.keys() - {root} - excluded
    checks = 0
    for depth in range(1, maximum_hops + 1):
        spend(len(pending))
        checks += len(pending)
        added = {track for track in pending if all(known.keys() & parents for parents in alternatives[track])}
        if not added:
            break
        known.update((track, depth) for track in added)
        pending.difference_update(added)
    return known, checks


def _parent_mates(parent, child, overlap, quality=None):
    if quality is None:
        # The unique words propose a contact. The other overlapping arms
        # must also be compatible before it can support paired reachability.
        if not all(agrees(a, b, child_start - parent_start, 0)
                   for parent_start, a in zip(parent.starts, parent.arms, strict=True)
                   for child_start, b in zip(child.starts, child.arms, strict=True)):
            return ()
        return tuple(i for i, (start, raw) in enumerate(zip(child.starts, child.arms, strict=True))
                     if any(agrees(a, raw, start - offset, overlap)
                            for offset, a in zip(parent.starts, parent.arms, strict=True)))
    return tuple(i for i, (start, raw) in enumerate(zip(child.starts, child.arms, strict=True))
                 if any(literal_anchor(a, raw, start - offset, overlap, q) is not None
                        for offset, a, q in zip(parent.starts, parent.arms, quality, strict=True)))


def find_context_contacts(fit: OccurrenceFit, seed_id: str, *, overlap: int, maximum_hops: int,
                          budget: int = 300_000) -> ContextShape:
    """Locate extensions whose current frame depends on one paired-start group.

    Contacts are proposals only. Alternative placements, overlapping arms from
    one molecule, and unresolved continuations remain in the original fit.
    """
    growth = fit.inference.growth
    if growth.status != "bounded_complete":
        return ContextShape(growth.status)
    rows = {row.pair_id: row for row in growth.observations}
    root = next((layout for layout in growth.proofs if layout.molecule == seed_id), None)
    if root is None:
        return ContextShape("no_paired_seed_frame")
    return find_frontier_contacts(rows[seed_id], root, growth.proofs, rows, overlap=overlap,
                                  maximum_hops=maximum_hops, budget=budget)


def find_frontier_contacts(seed, root_layout, layouts, observations, *, overlap, maximum_hops,
                           budget=300_000, minimum_continuation_starts=2) -> ContextShape:
    """Find contacts given the paired layouts reached at a growth frontier."""
    if min(overlap, maximum_hops, budget, minimum_continuation_starts) < 1:
        raise ValueError("positive overlap, maximum hops, start count and budget are required")
    root = Track(root_layout.starts, (seed.r1, reverse_complement(seed.r2)))
    members = defaultdict(list)
    members[root].append(root_layout)
    for layout in sorted(layouts):
        if layout == root_layout:
            continue
        row = observations[layout.molecule]
        track = Track(layout.starts, (row.r1, reverse_complement(row.r2)))
        members[track].append(layout)

    remaining = budget

    def spend(amount):
        nonlocal remaining
        if amount > remaining:
            raise _BudgetExhausted
        remaining -= amount

    try:
        result = _find_contacts(members, seed, root, overlap, maximum_hops, spend, minimum_continuation_starts)
    except _BudgetExhausted:
        result = ContextShape("context_shape_budget", tracks=len(members))
    return replace(result, operations=budget - remaining)


def _find_contacts(members, seed, root, overlap, maximum_hops, spend, minimum_continuation_starts):
    postings = defaultdict(set)
    for track in members:
        for start, raw in zip(track.starts, track.arms, strict=True):
            spend(max(0, len(raw) - overlap + 1))
            for offset in range(len(raw) - overlap + 1):
                postings[start + offset, raw[offset:offset + overlap]].add(track)
    touching = set()
    for group in postings.values():
        spend(len(group) * (len(group) - 1) // 2)
        touching.update(combinations(sorted(group), 2))
    alternatives = {track: (set(), set()) for track in members}
    for first, second in sorted(touching):
        for parent, child in ((first, second), (second, first)):
            if child == root:
                continue
            quality = (seed.q1, seed.q2[::-1]) if parent == root else None
            for mate in _parent_mates(parent, child, overlap, quality):
                alternatives[child][mate].add(parent)

    reached, checks = _reach(root, alternatives, set(), maximum_hops, spend)
    starts = defaultdict(set)
    for track in reached.keys() - {root}:
        if track.starts != root.starts:
            starts[track.starts].add(track)
    contacts = []
    for coordinate, bridge in sorted(starts.items()):
        retained, work = _reach(root, alternatives, bridge, maximum_hops, spend)
        checks += work
        lost = reached.keys() - retained.keys() - bridge
        distinct = {track.starts for track in lost}
        if len(distinct) < minimum_continuation_starts:
            continue
        first_reach = min(reached[track] for track in lost)
        by_reach = tuple(len({track.starts for track in lost if reached[track] - first_reach < reach})
                         for reach in (1, 2, 4, 8))
        contacts.append(Contact(coordinate, tuple(sorted(layout for track in bridge for layout in members[track])),
                                tuple(sorted(layout for track in lost for layout in members[track])),
                                len(distinct), by_reach))
    return ContextShape("bounded_proposals", tuple(contacts), len(members), len(postings), len(touching), checks)
