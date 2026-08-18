"""Candidate-free discovery of replicated residual sphere pathlets.

The discovery boundary deliberately stops before strain ranking.  Reads are
placed against the observed major-path context only to obtain a coordinate and
paired-fragment geometry.  Exact k-mer chains absent from that major context
are then assembled when independent molecules reproduce the same chain at the
same coordinates.  A discovered chain becomes a hard paired-pathlet constraint
on a :class:`PathLanguage`; incomplete chains remain conditional identities.
"""

from __future__ import annotations

import hashlib
from collections import Counter, defaultdict
from dataclasses import dataclass

from .path_language import (
    FragmentIntervalConstraint,
    OrderedPathletConstraint,
    PairedPathletConstraintPlugin,
)
from .repeat_generalization import collapse_exact_duplicate_families
from .residual_blocks import ResidualBlockConfig, _pair_model
from .solver import PairObservation


@dataclass(frozen=True)
class ResidualPathletDiscoveryConfig:
    """Conservative evidence boundary for local pathlet discovery."""

    expected_insert_mean: float
    insert_sd: float = 15.0
    kmer: int = 21
    minimum_supporting_fragments: int = 2
    minimum_base_events: int = 3
    minimum_event_phred: int = 15
    cycle_window_bases: int = 3
    maximum_cycle_window_fraction: float = 0.5
    maximum_alignments_per_mate: int = 12
    maximum_insert_z: float = 5.0
    maximum_path_states: int = 10_000
    maximum_pathlets: int = 256
    fallback_phred: int = 20


@dataclass(frozen=True)
class ResidualPathletDiscovery:
    """Constraint plugins plus a JSON-serializable discovery audit."""

    plugins: tuple[PairedPathletConstraintPlugin, ...]
    audit: dict


@dataclass(frozen=True)
class _Occurrence:
    fragment_id: str
    mate: str
    read_start: int
    read_length: int
    cycle_reversed: bool
    quality: str

    def phred_at(self, coordinate: int, fallback: int) -> int:
        offset = coordinate - self.read_start
        if not 0 <= offset < self.read_length:
            return -1
        if len(self.quality) != self.read_length:
            return fallback
        value = ord(self.quality[offset]) - 33
        return value if 0 <= value <= 93 else fallback

    def raw_axis(self, coordinate: int) -> tuple[str, int]:
        offset = coordinate - self.read_start
        cycle = self.read_length - 1 - offset if self.cycle_reversed else offset
        return self.mate, cycle


@dataclass(frozen=True)
class _PathState:
    start: int
    sequence: str
    nodes: tuple[tuple[int, str], ...]
    fragments: frozenset[str]

    @property
    def end(self) -> int:
        return self.start + len(self.sequence)


def _cycle_window_fraction(
    axes: list[tuple[str, int]], window_bases: int
) -> float:
    if not axes:
        return 1.0
    maximum = 0
    by_mate: dict[str, list[int]] = defaultdict(list)
    for mate, cycle in axes:
        by_mate[mate].append(cycle)
    for cycles in by_mate.values():
        ordered = sorted(cycles)
        right = 0
        for left, start in enumerate(ordered):
            right = max(right, left)
            while right < len(ordered) and ordered[right] < start + window_bases:
                right += 1
            maximum = max(maximum, right - left)
    return maximum / len(axes)


def _enumerate_path_states(
    nodes: list[tuple[int, str]],
    support: dict[tuple[int, str], set[str]],
    config: ResidualPathletDiscoveryConfig,
) -> tuple[list[_PathState], bool]:
    """Enumerate coordinate-ordered sphere chains without score/rank pruning."""
    states: list[_PathState] = []
    active_by_end: dict[int, list[_PathState]] = defaultdict(list)
    extended: set[_PathState] = set()
    exceeded = False
    for node in sorted(nodes):
        coordinate, word = node
        additions = [_PathState(
            coordinate, word, (node,), frozenset(support[node])
        )]
        for previous in active_by_end.get(coordinate + len(word) - 1, ()):
            if previous.sequence[-(len(word) - 1) :] != word[:-1]:
                continue
            fragments = previous.fragments & support[node]
            if len(fragments) < config.minimum_supporting_fragments:
                continue
            additions.append(_PathState(
                previous.start,
                previous.sequence + word[-1],
                (*previous.nodes, node),
                frozenset(fragments),
            ))
            extended.add(previous)
        states.extend(additions)
        for state in additions:
            active_by_end[state.end].append(state)
        if len(states) > config.maximum_path_states:
            exceeded = True
            break
    if exceeded:
        return [], True

    # Keep terminal chains.  A k-mer state that extended coherently is evidence
    # for that longer chain, not an additional pathlet vote.  Tracking this at
    # extension time avoids an O(number_of_states^2) containment pass.
    terminal = [state for state in states if state not in extended]
    maximal = []
    covered_suffixes: set[tuple[int, str]] = set()
    for state in sorted(
        terminal,
        key=lambda row: (-len(row.sequence), row.start, row.sequence),
    ):
        signature = state.start, state.sequence
        if signature in covered_suffixes:
            continue
        maximal.append(state)
        for offset in range(len(state.sequence) - config.kmer + 1):
            covered_suffixes.add((
                state.start + offset,
                state.sequence[offset:],
            ))
    unique = {
        (state.start, state.sequence, tuple(sorted(state.fragments))): state
        for state in maximal
    }
    output = sorted(
        unique.values(),
        key=lambda row: (row.start, row.sequence, tuple(sorted(row.fragments))),
    )
    return output[: config.maximum_pathlets], len(output) > config.maximum_pathlets


def discover_replicated_residual_pathlets(
    pairs: list[PairObservation],
    major_context: str,
    path_start: int,
    path_end: int,
    config: ResidualPathletDiscoveryConfig,
    plugin_scope: str = "residual-pathlet",
) -> ResidualPathletDiscovery:
    """Discover local non-major chains and emit one language branch per chain.

    ``major_context`` is an observed major-path scaffold, not a catalog of
    candidate strains.  ``path_start:path_end`` selects the equal-length path
    language within that scaffold.  Multiple incompatible chains are returned
    as separate plugin hypotheses instead of being incorrectly intersected.
    """
    if set(major_context) - set("ACGT"):
        raise ValueError("major context must contain only A/C/G/T")
    if not 0 <= path_start < path_end <= len(major_context):
        raise ValueError("path interval lies outside the major context")
    if config.kmer < 2 or config.kmer > path_end - path_start:
        raise ValueError("k-mer length is incompatible with the path interval")
    if config.minimum_supporting_fragments < 2:
        raise ValueError("replicated discovery requires at least two fragments")
    if not 0.0 <= config.maximum_cycle_window_fraction <= 1.0:
        raise ValueError("cycle-window fraction must lie in [0, 1]")

    molecules, duplicate_audit = collapse_exact_duplicate_families(pairs)
    placement_config = ResidualBlockConfig(
        expected_insert_mean=config.expected_insert_mean,
        insert_sd=config.insert_sd,
        path_edges=path_end - path_start - config.kmer + 1,
        maximum_alignments_per_mate=config.maximum_alignments_per_mate,
        maximum_insert_z=config.maximum_insert_z,
        fallback_phred=config.fallback_phred,
    )
    models = {
        pair.pair_id: _pair_model(pair, major_context, placement_config)
        for pair in molecules
    }
    geometry_counts = Counter(model["geometry"] for model in models.values())
    support: dict[tuple[int, str], set[str]] = defaultdict(set)
    occurrences: dict[tuple[int, str], list[_Occurrence]] = defaultdict(list)
    raw_novel_kmers = 0
    for fragment_id, model in models.items():
        if model["geometry"] != "compatible":
            continue
        for side in ("left", "right"):
            read = model[f"{side}_read"]
            quality = model[f"{side}_quality"]
            start = model[f"{side}_start"]
            mate = model[f"{side}_mate"]
            if start is None or mate is None:
                continue
            observation = _Occurrence(
                fragment_id=fragment_id,
                mate=mate,
                read_start=start,
                read_length=len(read),
                cycle_reversed=model[f"{side}_cycle_reversed"],
                quality=quality,
            )
            for offset in range(len(read) - config.kmer + 1):
                coordinate = start + offset
                word = read[offset : offset + config.kmer]
                if (
                    coordinate < path_start
                    or coordinate + config.kmer > path_end
                    or set(word) - set("ACGT")
                    or word in major_context
                ):
                    continue
                raw_novel_kmers += 1
                key = coordinate, word
                support[key].add(fragment_id)
                occurrences[key].append(observation)

    replicated_nodes = [
        node for node, fragments in support.items()
        if len(fragments) >= config.minimum_supporting_fragments
    ]
    states, exceeded = _enumerate_path_states(replicated_nodes, support, config)
    if exceeded:
        audit = {
            "status": "resource_bound_exceeded",
            "reason": "residual_pathlet_state_or_output_bound_exceeded",
            "plugins_emitted": 0,
            "reference_candidate_count": 0,
            "duplicates": duplicate_audit,
            "geometry_counts": dict(sorted(geometry_counts.items())),
            "raw_novel_kmer_observations": raw_novel_kmers,
            "replicated_coordinate_kmers": len(replicated_nodes),
            "pathlets": [],
        }
        return ResidualPathletDiscovery((), audit)

    accepted = []
    rejected = Counter()
    for state in states:
        major_segment = major_context[state.start : state.end]
        events = [
            state.start + offset
            for offset, (observed, major) in enumerate(
                zip(state.sequence, major_segment, strict=True)
            )
            if observed != major
        ]
        if len(events) < config.minimum_base_events:
            rejected["insufficient_base_events"] += 1
            continue
        axes: list[tuple[str, int]] = []
        complete_high_quality = True
        for coordinate in events:
            covering = next(
                node for node in state.nodes
                if node[0] <= coordinate < node[0] + config.kmer
            )
            by_fragment = {
                row.fragment_id: row
                for row in occurrences[covering]
                if row.fragment_id in state.fragments
            }
            if set(by_fragment) != set(state.fragments):
                complete_high_quality = False
                break
            for row in by_fragment.values():
                if row.phred_at(coordinate, config.fallback_phred) < config.minimum_event_phred:
                    complete_high_quality = False
                    break
                axes.append(row.raw_axis(coordinate))
            if not complete_high_quality:
                break
        if not complete_high_quality:
            rejected["low_quality_or_incomplete_event_support"] += 1
            continue
        cycle_fraction = _cycle_window_fraction(axes, config.cycle_window_bases)
        if cycle_fraction >= config.maximum_cycle_window_fraction:
            rejected["correlated_raw_cycle_window"] += 1
            continue
        accepted.append((state, events, cycle_fraction))

    plugins = []
    rows = []
    for state, events, cycle_fraction in accepted:
        relative_start = state.start - path_start
        content = (
            f"{plugin_scope}:{relative_start}:{state.sequence}:"
            f"{','.join(sorted(state.fragments))}"
        )
        digest = hashlib.sha256(content.encode("utf-8")).hexdigest()[:16]
        pathlet_id = f"{plugin_scope}:pathlet:{digest}"
        source_id = f"molecule-set:{digest}"
        pathlet = OrderedPathletConstraint(
            constraint_id=pathlet_id,
            source_id=source_id,
            start=relative_start,
            sequence=state.sequence,
            source_type="replicated_residual_pathlet",
            hard_bases=True,
        )
        intervals = []
        for fragment_id in sorted(state.fragments):
            model = models[fragment_id]
            left_start = model["left_start"] - path_start
            right_start = model["right_start"] - path_start
            intervals.append(FragmentIntervalConstraint(
                constraint_id=f"{plugin_scope}:fragment:{digest}:{fragment_id}",
                pair_id=fragment_id,
                left_start=left_start,
                right_start=right_start,
                unsequenced_start=left_start + len(model["left_read"]),
                unsequenced_end=right_start,
                insert_z=float(model["insert_z"]),
                source_type="residual_pathlet_pair_geometry",
            ))
        plugin = PairedPathletConstraintPlugin(
            plugin_id=f"{plugin_scope}:plugin:{digest}",
            pathlets=(pathlet,),
            intervals=tuple(intervals),
        )
        plugins.append(plugin)
        rows.append({
            "plugin_id": plugin.plugin_id,
            "pathlet_constraint_id": pathlet_id,
            "start": relative_start,
            "end": relative_start + len(state.sequence),
            "length": len(state.sequence),
            "sequence": state.sequence,
            "sequence_sha256": hashlib.sha256(
                state.sequence.encode("ascii")
            ).hexdigest(),
            "supporting_fragment_count": len(state.fragments),
            "supporting_fragment_ids": sorted(state.fragments),
            "base_event_count": len(events),
            "base_event_positions": [position - path_start for position in events],
            "maximum_cycle_window_fraction": cycle_fraction,
            "fragment_interval_count": len(intervals),
        })

    audit = {
        "status": "discovered" if plugins else "no_replicated_residual_pathlet",
        "reason": None if plugins else "no_chain_passed_replication_event_and_cycle_gates",
        "plugins_emitted": len(plugins),
        "reference_candidate_count": 0,
        "duplicates": duplicate_audit,
        "geometry_counts": dict(sorted(geometry_counts.items())),
        "raw_novel_kmer_observations": raw_novel_kmers,
        "replicated_coordinate_kmers": len(replicated_nodes),
        "maximal_chain_count": len(states),
        "rejected_pathlets": dict(sorted(rejected.items())),
        "pathlets": rows,
    }
    return ResidualPathletDiscovery(tuple(plugins), audit)
