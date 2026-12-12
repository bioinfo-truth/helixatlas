"""Share seed-relative placement proposals through positioned exact pathlets."""

from __future__ import annotations

from collections import defaultdict, deque
from dataclasses import dataclass
from functools import lru_cache
from time import perf_counter

from helixatlas_path.fragment_local import FragmentLocalConfig, _canonical
from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import Molecule, Placement, agrees
from scripts.factorized_local_deconvolution import group_footprints, prepare
from scripts.fragment_boundary_solver import solve_boundary
from scripts.fragment_growth_engine import Anchor, Growth, GrowthConfig, Layout, Proof
from scripts.fragment_inference_engine import Inference, LocalExplanation, Scenario, infer_local


@dataclass(frozen=True)
class TrajectoryInference:
    inference: Inference
    owners: dict[str, tuple[str, ...]]
    mode: str
    placement_checks: int
    incidence_visits: int
    index_seconds: float
    recognize_seconds: float
    solve_seconds: float


class _IncompatibleCoordinates(Exception):
    pass


class _Exhausted(Exception):
    pass


def infer_trajectory(seed, fragments, config=GrowthConfig()):
    """Infer a common coordinate where provable, with exact fallback for repeats."""
    if (config.overlap < 1 or config.maximum_hops < 1 or config.budget < 1
            or config.minimum_start > config.maximum_start
            or not 1 <= config.minimum_insert <= config.maximum_insert):
        raise ValueError("invalid growth configuration")
    started = perf_counter()
    by_name, groups = {seed.pair_id: seed}, defaultdict(list)
    for row in fragments:
        if not isinstance(row.pair_id, str) or not row.pair_id:
            raise ValueError("nonempty physical molecule id required")
        if row.pair_id in by_name:
            if by_name[row.pair_id] != row:
                raise ValueError("one molecule id has conflicting read content")
            continue
        by_name[row.pair_id] = row
        groups[row.r1, row.r2, row.q1, row.q2].append(row.pair_id)
    names = [tuple(sorted(group)) for group in groups.values()]
    owners = {group[0]: group for group in sorted(names)}
    canonical = _canonical((seed, *(by_name[name] for name in owners)), FragmentLocalConfig(k=1))
    pairs = {row.pair_id: (row.r1, reverse_complement(row.r2)) for row in canonical if row != seed}
    reads = set(raw for pair in pairs.values() for raw in pair)
    words = {raw: tuple(raw[i:i + config.overlap] for i in range(len(raw) - config.overlap + 1))
             for raw in sorted(reads | {seed.r1})}
    postings = defaultdict(list)
    for raw, pathlets in words.items():
        for offset, word in enumerate(pathlets):
            postings[word].append((raw, offset))
    indexed = perf_counter()
    checks = visits = 0

    def spend():
        nonlocal visits
        visits += 1
        if visits > config.budget:
            raise _Exhausted

    @lru_cache(maxsize=None)
    def verify(a, b, offset, minimum):
        nonlocal checks
        spend()
        checks += 1
        return agrees(a, b, offset, minimum)

    def failed():
        return Inference("resource_unresolved",
                         Growth("resource_unresolved", {}, {}, {}, canonical, min(visits, config.budget)))

    try:
        # A shared k-mer suggests an offset, which can only be verified later.
        # Conflicting offsets deliberately invalidate this acceleration.
        other = reverse_complement(seed.r2)
        if any(raw in reads for i in range(len(other) - config.overlap + 1)
               for raw, _ in postings.get(other[i:i + config.overlap], ())):
            raise _IncompatibleCoordinates
        origin = {seed.r1: 0}
        coordinates = {}
        queue = deque([seed.r1])
        while queue:
            raw = queue.popleft()
            for offset, word in enumerate(words[raw]):
                spend()
                coordinate = origin[raw] + offset
                if word in coordinates:
                    if coordinates[word] != coordinate:
                        raise _IncompatibleCoordinates
                    continue
                coordinates[word] = coordinate
                for neighbor, index_offset in postings[word]:
                    spend()
                    start = coordinate - index_offset
                    if neighbor in origin:
                        if origin[neighbor] != start:
                            raise _IncompatibleCoordinates
                    else:
                        origin[neighbor] = start
                        queue.append(neighbor)

        proposals = {}
        for name, ends in pairs.items():
            if any(raw not in origin for raw in ends):
                continue
            left, right = (origin[raw] for raw in ends)
            insert = right - left + len(ends[1])
            if (config.minimum_start <= left <= right <= config.maximum_start
                    and config.minimum_insert <= insert <= config.maximum_insert
                    and (not config.allowed_inserts or insert in config.allowed_inserts)
                    and verify(*ends, right - left, 0)
                    and all(verify(seed.r1, raw, start, 0) for raw, start in zip(ends, (left, right), strict=True))):
                proposals[name] = Layout(name, (left, right))

        positioned_sources = defaultdict(list)
        placed, proof = {}, {}
        partial = defaultdict(set)

        def span(parent, mate, raw, origin_at, start, child):
            return Anchor(parent, mate, start, (max(start, origin_at),
                          min(start + len(child), origin_at + len(raw))))

        def witness(child, mate):
            start = child.starts[mate]
            read = pairs[child.molecule][mate]
            if verify(seed.r1, read, start, config.overlap):
                return span(None, 0, seed.r1, 0, start, read)
            candidates = set()
            for offset, word in enumerate(words[read]):
                for parent, parent_mate in positioned_sources[start + offset, word]:
                    spend()
                    candidates.add((proof[parent].depth, parent, parent_mate))
            for _, parent, parent_mate in sorted(candidates):
                raw = pairs[parent.molecule][parent_mate]
                pos = parent.starts[parent_mate]
                if (verify(raw, read, start - pos, config.overlap) and all(
                        verify(parent_read, child_read, child_start - parent_start, 0)
                        for parent_read, parent_start in zip(pairs[parent.molecule], parent.starts, strict=True)
                        for child_read, child_start in zip(pairs[child.molecule], child.starts, strict=True)
                )):
                    return span(parent, parent_mate, raw, pos, start, read)
            return None

        remaining = set(proposals)
        for depth in range(1, config.maximum_hops + 2):
            newly_placed = []
            for name in sorted(remaining):
                spend()
                layout = proposals[name]
                anchors = tuple(witness(layout, mate) for mate in (0, 1))
                for mate, observed in enumerate(anchors):
                    if observed is not None:
                        partial[name].add((mate, observed.start))
                if any(anchor is None for anchor in anchors):
                    continue
                parents = {anchor.parent for anchor in anchors if anchor.parent is not None}
                layout_choices = {layout}
                for parent in parents:
                    layout_choices.update(proof[parent].layout_choices)
                proof[layout] = Proof(depth, tuple(sorted(layout_choices)), anchors,
                                      tuple((parent, proof[parent].layout_choices) for parent in sorted(parents)))
                newly_placed.append(layout)
            if not newly_placed:
                break
            if depth > config.maximum_hops:
                raise _Exhausted
            for layout in newly_placed:
                name = layout.molecule
                remaining.remove(name)
                first, second = pairs[name]
                left, right = layout.starts
                actual = dict(enumerate(first, left)) | dict(enumerate(second, right))
                placed[name] = Placement(layout.starts, right + len(second) - left, tuple(sorted(actual.items())))
                for mate, (start, raw) in enumerate(zip(layout.starts, pairs[name], strict=True)):
                    for offset, word in enumerate(words[raw]):
                        spend()
                        positioned_sources[start + offset, word].append((layout, mate))
        # Preserve literal one-sided anchors even when the mate has no
        # candidate coordinate or their proposed pair fails geometry.
        for name in sorted(set(pairs) - set(placed)):
            for mate, read in enumerate(pairs[name]):
                if read not in origin:
                    continue
                start = origin[read]
                if not config.minimum_start <= start <= config.maximum_start or not verify(seed.r1, read, start, 0):
                    continue
                if verify(seed.r1, read, start, config.overlap):
                    partial[name].add((mate, start))
                    continue
                candidates = set()
                for offset, word in enumerate(words[read]):
                    for parent, parent_mate in positioned_sources[start + offset, word]:
                        spend()
                        candidates.add((parent, parent_mate))
                if any(verify(pairs[parent.molecule][arm], read, start - parent.starts[arm], config.overlap)
                       and all(verify(sequence, read, start - pos, 0)
                               for pos, sequence in zip(parent.starts, pairs[parent.molecule], strict=True))
                       for parent, arm in sorted(candidates)):
                    partial[name].add((mate, start))
    except _Exhausted:
        return TrajectoryInference(failed(), owners, "trajectory", checks, visits,
                                   indexed - started, perf_counter() - indexed, 0.0)
    except _IncompatibleCoordinates:
        fallback = infer_local(seed, by_name.values(), config)
        physical = {name: (name,) for name in sorted(by_name) if name != seed.pair_id}
        return TrajectoryInference(fallback, physical, "exact_fallback", checks, visits,
                                   indexed - started, perf_counter() - indexed, 0.0)

    growth = Growth("bounded_complete",
                    {name: Molecule((placed[name],) if name in placed else (), ()) for name in pairs},
                    {layout: (proof[layout],) for layout in sorted(proof)},
                    {name: tuple(sorted(partial[name])) for name in pairs}, canonical, visits)
    recognized = perf_counter()
    if not placed:
        return TrajectoryInference(Inference("no_local_evidence", growth), owners, "trajectory", checks,
                                   visits, indexed - started, recognized - indexed, 0.0)
    shape, constraints = prepare(group_footprints(growth.molecules))
    fit, status = solve_boundary(shape, constraints)
    if fit is None:
        inference = Inference(status, growth)
    else:
        scenario = Scenario(tuple(sorted(proof)), frozenset(set(pairs) - set(placed)))
        inference = Inference("bounded_complete", growth, (LocalExplanation(scenario, constraints, fit),),
                              fit.minimum_paths)
    return TrajectoryInference(inference, owners, "trajectory", checks, visits,
                               indexed - started, recognized - indexed, perf_counter() - recognized)
