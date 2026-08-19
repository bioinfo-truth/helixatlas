"""Quality-aware, fragment-aware soft denoising on the local path sphere.

Reads are never corrected in place.  Independently observed paired fragments
propose relative-shift pathlet overlaps; Phred likelihoods compare one shared
latent pathlet with the best major/error explanation.  Surviving explanations
become soft likelihood factors on :class:`PathLanguage`.  Membership is
unchanged, mutually exclusive offsets remain explicit alternatives, and a
path-independent null/error explanation prevents a weak factor from forcing a
path call.
"""

from __future__ import annotations

import hashlib
import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass

from .path_language import (
    PathletLikelihoodFactor,
    PathletLikelihoodPlugin,
    PathletPotential,
)
from .repeat_generalization import collapse_exact_duplicate_families
from .residual_blocks import ResidualBlockConfig, _pair_model
from .residual_pathlets import _cycle_window_fraction
from .solver import PairObservation


DNA = "ACGT"


@dataclass(frozen=True)
class PathletDenoiseConfig:
    expected_insert_mean: float
    insert_sd: float = 15.0
    seed_kmer: int = 11
    minimum_seed_votes: int = 2
    maximum_offsets_per_read_pair: int = 12
    minimum_overlap_bases: int = 30
    minimum_read_identity: float = 0.85
    minimum_base_events: int = 3
    minimum_event_log_odds: float = 4.0
    minimum_log_bayes_vs_major: float = 10.0
    consensus_log_tolerance: float = 2.0
    cycle_window_bases: int = 3
    maximum_cycle_window_fraction: float = 0.5
    mapped_start_slack: int = 5
    maximum_insert_z: float = 5.0
    maximum_alignments_per_mate: int = 12
    maximum_alternatives_per_factor: int = 16
    maximum_factors: int = 256
    maximum_candidate_states: int = 20_000
    fallback_phred: int = 20


@dataclass(frozen=True)
class PathletDenoiseDiscovery:
    plugin: PathletLikelihoodPlugin | None
    audit: dict


@dataclass(frozen=True)
class _ReadEvidence:
    fragment_id: str
    side: str
    sequence: str
    qualities: tuple[int, ...]
    mate: str
    cycle_reversed: bool
    start_min: int
    start_max: int

    def raw_axis(self, offset: int) -> tuple[str, int]:
        cycle = len(self.sequence) - 1 - offset if self.cycle_reversed else offset
        return self.mate, cycle


def _log_base_probabilities(base: str, phred: int) -> tuple[float, ...]:
    error = min(0.75, max(1e-6, 10.0 ** (-phred / 10.0)))
    return tuple(
        math.log1p(-error) if base == truth else math.log(error / 3.0)
        for truth in DNA
    )


def _seed_offsets(
    first: str, second: str, config: PathletDenoiseConfig
) -> list[tuple[int, int]]:
    kmer = config.seed_kmer
    index: dict[str, list[int]] = defaultdict(list)
    for position in range(len(second) - kmer + 1):
        word = second[position : position + kmer]
        if set(word) <= set(DNA):
            index[word].append(position)
    votes = Counter()
    for position in range(len(first) - kmer + 1):
        word = first[position : position + kmer]
        for other in index.get(word, ()):
            votes[position - other] += 1
    selected = [
        (delta, count) for delta, count in votes.items()
        if count >= config.minimum_seed_votes
    ]
    selected.sort(key=lambda row: (-row[1], abs(row[0]), row[0]))
    return selected


def _side_start_interval(
    model: dict, side: str, config: PathletDenoiseConfig
) -> tuple[int, int] | None:
    start = model[f"{side}_start"]
    if start is not None:
        return start - config.mapped_start_slack, start + config.mapped_start_slack
    if side == "left" and model["right_start"] is not None:
        expected = (
            model["right_start"] + len(model["right_read"])
            - config.expected_insert_mean
        )
    elif side == "right" and model["left_start"] is not None:
        expected = (
            model["left_start"] + config.expected_insert_mean
            - len(model["right_read"])
        )
    else:
        return None
    slack = math.ceil(config.maximum_insert_z * config.insert_sd)
    return math.floor(expected - slack), math.ceil(expected + slack)


def _read_evidence(
    fragment_id: str,
    model: dict,
    side: str,
    config: PathletDenoiseConfig,
) -> _ReadEvidence | None:
    interval = _side_start_interval(model, side, config)
    if interval is None:
        return None
    sequence = model[f"{side}_read"]
    quality = model[f"{side}_quality"]
    if not sequence or set(sequence) - set(DNA):
        return None
    if len(quality) == len(sequence):
        qualities = tuple(
            value if 0 <= (value := ord(character) - 33) <= 93
            else config.fallback_phred
            for character in quality
        )
    else:
        qualities = (config.fallback_phred,) * len(sequence)
    return _ReadEvidence(
        fragment_id=fragment_id,
        side=side,
        sequence=sequence,
        qualities=qualities,
        mate=model[f"{side}_mate"],
        cycle_reversed=model[f"{side}_cycle_reversed"],
        start_min=interval[0],
        start_max=interval[1],
    )


def _consensus_sha256(
    potentials: tuple[tuple[float, float, float, float], ...], tolerance: float
) -> str:
    consensus = []
    for values in potentials:
        maximum = max(values)
        consensus.append("".join(
            base for base, value in zip(DNA, values, strict=True)
            if maximum - value <= tolerance
        ))
    payload = json.dumps(consensus, separators=(",", ":")).encode("ascii")
    return hashlib.sha256(payload).hexdigest()


def _candidate(
    first: _ReadEvidence,
    second: _ReadEvidence,
    delta: int,
    seed_votes: int,
    major_context: str,
    path_start: int,
    path_end: int,
    config: PathletDenoiseConfig,
) -> tuple[PathletPotential, dict] | None:
    first_offset = max(0, delta)
    second_offset = max(0, -delta)
    length = min(
        len(first.sequence) - first_offset,
        len(second.sequence) - second_offset,
    )
    if length < config.minimum_overlap_bases or length > path_end - path_start:
        return None
    first_sequence = first.sequence[first_offset : first_offset + length]
    second_sequence = second.sequence[second_offset : second_offset + length]
    identity = sum(
        left == right
        for left, right in zip(first_sequence, second_sequence, strict=True)
    ) / length
    if identity < config.minimum_read_identity:
        return None

    raw_potentials = []
    for offset in range(length):
        left = _log_base_probabilities(
            first_sequence[offset], first.qualities[first_offset + offset]
        )
        right = _log_base_probabilities(
            second_sequence[offset], second.qualities[second_offset + offset]
        )
        values = tuple(a + b for a, b in zip(left, right, strict=True))
        maximum = max(values)
        raw_potentials.append(tuple(value - maximum for value in values))
    potentials = tuple(raw_potentials)

    best_major_score = -math.inf
    best_major_start = None
    for start in range(len(major_context) - length + 1):
        score = sum(
            values[DNA.index(major_context[start + offset])]
            for offset, values in enumerate(potentials)
        )
        if score > best_major_score:
            best_major_score = score
            best_major_start = start
    log_bayes = -best_major_score
    if log_bayes < config.minimum_log_bayes_vs_major:
        return None

    events = []
    axes = []
    for offset, values in enumerate(potentials):
        major_base = major_context[best_major_start + offset]
        maximum = max(values)
        winners = [
            base for base, value in zip(DNA, values, strict=True)
            if maximum - value < 1e-12
        ]
        if (
            len(winners) == 1
            and winners[0] != major_base
            and maximum - values[DNA.index(major_base)]
            >= config.minimum_event_log_odds
        ):
            events.append(offset)
            axes.extend((
                first.raw_axis(first_offset + offset),
                second.raw_axis(second_offset + offset),
            ))
    if len(events) < config.minimum_base_events:
        return None
    cycle_fraction = _cycle_window_fraction(axes, config.cycle_window_bases)
    if cycle_fraction >= config.maximum_cycle_window_fraction:
        return None

    global_start_min = max(
        path_start,
        first.start_min + first_offset,
        second.start_min + second_offset,
    )
    global_start_max = min(
        path_end - length,
        first.start_max + first_offset,
        second.start_max + second_offset,
    )
    if global_start_min > global_start_max:
        return None
    relative_start_min = global_start_min - path_start
    relative_start_max = global_start_max - path_start
    digest = _consensus_sha256(potentials, config.consensus_log_tolerance)
    potential = PathletPotential(
        start_min=relative_start_min,
        start_max=relative_start_max,
        base_log_potentials=potentials,
        log_bayes_vs_major=log_bayes,
        base_event_count=len(events),
        maximum_cycle_window_fraction=cycle_fraction,
        consensus_sha256=digest,
    )
    audit = {
        "start_interval": [relative_start_min, relative_start_max],
        "length": length,
        "relative_shift": delta,
        "seed_votes": seed_votes,
        "read_identity": identity,
        "log_bayes_vs_major": log_bayes,
        "base_event_count": len(events),
        "maximum_cycle_window_fraction": cycle_fraction,
        "consensus_sha256": digest,
        "first_side": first.side,
        "second_side": second.side,
    }
    return potential, audit


def discover_quality_aware_pathlet_factors(
    pairs: list[PairObservation],
    major_context: str,
    path_start: int,
    path_end: int,
    config: PathletDenoiseConfig,
    plugin_scope: str = "pathlet-denoise",
) -> PathletDenoiseDiscovery:
    """Return a soft likelihood plugin and an auditable bounded search result."""
    if set(major_context) - set(DNA):
        raise ValueError("major context must contain only A/C/G/T")
    if not 0 <= path_start < path_end <= len(major_context):
        raise ValueError("path interval lies outside the major context")
    if not 0 < config.seed_kmer <= config.minimum_overlap_bases:
        raise ValueError("seed k-mer must not exceed the minimum overlap")
    if config.minimum_base_events < 1:
        raise ValueError("minimum base events must be positive")
    if min(
        config.maximum_offsets_per_read_pair,
        config.maximum_alternatives_per_factor,
        config.maximum_factors,
        config.maximum_candidate_states,
    ) < 1:
        raise ValueError("all search bounds must be positive")

    molecules, duplicate_audit = collapse_exact_duplicate_families(pairs)
    placement_config = ResidualBlockConfig(
        expected_insert_mean=config.expected_insert_mean,
        insert_sd=config.insert_sd,
        path_edges=path_end - path_start - 20,
        maximum_alignments_per_mate=config.maximum_alignments_per_mate,
        maximum_insert_z=config.maximum_insert_z,
        fallback_phred=config.fallback_phred,
    )
    models = {
        pair.pair_id: _pair_model(pair, major_context, placement_config)
        for pair in molecules
    }
    geometry_counts = Counter(model["geometry"] for model in models.values())
    fragments = []
    for fragment_id, model in sorted(models.items()):
        if model["geometry"] == "non_mapping":
            continue
        reads = tuple(
            row for side in ("left", "right")
            if (row := _read_evidence(fragment_id, model, side, config)) is not None
        )
        if reads:
            fragments.append((fragment_id, reads))

    grouped: dict[tuple[str, str], list[tuple[PathletPotential, dict]]] = defaultdict(list)
    candidate_states = 0
    raw_offset_states = 0
    collapsed_offset_states = 0
    for index, (first_id, first_reads) in enumerate(fragments):
        for second_id, second_reads in fragments[index + 1 :]:
            key = first_id, second_id
            seen = set()
            for first in first_reads:
                for second in second_reads:
                    offsets = _seed_offsets(
                        first.sequence, second.sequence, config
                    )
                    raw_offset_states += len(offsets)
                    equivalent = {}
                    for delta, seed_votes in offsets:
                        signature = first.side, second.side, delta
                        if signature in seen:
                            continue
                        seen.add(signature)
                        selected = _candidate(
                            first, second, delta, seed_votes,
                            major_context, path_start, path_end, config,
                        )
                        if selected is not None:
                            potential, row = selected
                            equivalent.setdefault(potential, {
                                **row,
                                "source_ids": list(key),
                            })
                    if len(equivalent) > config.maximum_offsets_per_read_pair:
                        return PathletDenoiseDiscovery(None, {
                            "status": "resource_bound_exceeded",
                            "reason": "read_pair_offset_bound_exceeded",
                            "candidate_states": candidate_states,
                            "raw_offsets": len(offsets),
                            "observed_offsets": len(equivalent),
                            "maximum_offsets_per_read_pair": (
                                config.maximum_offsets_per_read_pair
                            ),
                            "factor_count": 0,
                            "reference_candidate_count": 0,
                            "duplicates": duplicate_audit,
                            "geometry_counts": dict(sorted(
                                geometry_counts.items()
                            )),
                            "factors": [],
                        })
                    collapsed_offset_states += len(equivalent)
                    candidate_states += len(equivalent)
                    if candidate_states > config.maximum_candidate_states:
                        return PathletDenoiseDiscovery(None, {
                            "status": "resource_bound_exceeded",
                            "reason": "candidate_state_bound_exceeded",
                            "candidate_states": candidate_states,
                            "factor_count": 0,
                            "reference_candidate_count": 0,
                            "duplicates": duplicate_audit,
                            "geometry_counts": dict(sorted(geometry_counts.items())),
                            "factors": [],
                        })
                    if equivalent:
                        grouped[key].extend(
                            (potential, equivalent[potential])
                            for potential in sorted(equivalent)
                        )

    # Pairwise overlaps are proposals, not independent observations.  Merge all
    # proposals connected through a shared molecule into one factor so the same
    # read cannot be counted repeatedly through AB, AC, and BC comparisons.
    parent = {fragment_id: fragment_id for fragment_id, _ in fragments}

    def find(fragment_id: str) -> str:
        while parent[fragment_id] != fragment_id:
            parent[fragment_id] = parent[parent[fragment_id]]
            fragment_id = parent[fragment_id]
        return fragment_id

    def union(first_id: str, second_id: str) -> None:
        first_root = find(first_id)
        second_root = find(second_id)
        if first_root != second_root:
            lower, upper = sorted((first_root, second_root))
            parent[upper] = lower

    for first_id, second_id in grouped:
        union(first_id, second_id)
    component_members: dict[str, set[str]] = defaultdict(set)
    component_candidates: dict[
        str, list[tuple[PathletPotential, dict]]
    ] = defaultdict(list)
    for source_ids, candidates in sorted(grouped.items()):
        root = find(source_ids[0])
        component_members[root].update(source_ids)
        component_candidates[root].extend(candidates)

    factors = []
    factor_rows = []
    for root in sorted(component_candidates):
        source_ids = tuple(sorted(component_members[root]))
        candidates = component_candidates[root]
        by_semantics = {}
        for potential, row in candidates:
            semantic = (
                potential.start_min,
                potential.start_max,
                potential.consensus_sha256,
                potential.base_event_count,
            )
            previous = by_semantics.get(semantic)
            if previous is None or potential.log_bayes_vs_major > previous[0].log_bayes_vs_major:
                by_semantics[semantic] = potential, row
        selected = sorted(
            by_semantics.values(),
            key=lambda item: (
                item[0].start_min,
                item[0].start_max,
                item[0].consensus_sha256,
            ),
        )
        if len(selected) > config.maximum_alternatives_per_factor:
            return PathletDenoiseDiscovery(None, {
                "status": "resource_bound_exceeded",
                "reason": "factor_alternative_bound_exceeded",
                "candidate_states": candidate_states,
                "factor_count": 0,
                "reference_candidate_count": 0,
                "duplicates": duplicate_audit,
                "geometry_counts": dict(sorted(geometry_counts.items())),
                "factors": [],
            })
        alternatives = tuple(item[0] for item in selected)
        payload = {
            "source_ids": source_ids,
            "alternatives": [item[1] for item in selected],
        }
        encoded = json.dumps(
            payload, sort_keys=True, separators=(",", ":")
        ).encode("utf-8")
        digest = hashlib.sha256(encoded).hexdigest()
        factor = PathletLikelihoodFactor(
            constraint_id=f"{plugin_scope}:factor:{digest[:16]}",
            source_ids=source_ids,
            alternatives=alternatives,
            null_log_weight=-max(
                alternative.log_bayes_vs_major for alternative in alternatives
            ),
            payload_sha256=digest,
        )
        factors.append(factor)
        factor_rows.append({
            "factor_id": factor.constraint_id,
            "source_ids": list(source_ids),
            "null_log_weight": factor.null_log_weight,
            "alternative_count": len(alternatives),
            "maximum_log_bayes_vs_major": max(
                row.log_bayes_vs_major for row in alternatives
            ),
            "alternatives": [item[1] for item in selected],
        })
    if len(factors) > config.maximum_factors:
        return PathletDenoiseDiscovery(None, {
            "status": "resource_bound_exceeded",
            "reason": "factor_bound_exceeded",
            "candidate_states": candidate_states,
            "factor_count": 0,
            "reference_candidate_count": 0,
            "duplicates": duplicate_audit,
            "geometry_counts": dict(sorted(geometry_counts.items())),
            "factors": [],
        })
    if not factors:
        return PathletDenoiseDiscovery(None, {
            "status": "no_quality_pathlet_factor",
            "reason": "no_overlap_passed_quality_geometry_event_and_cycle_gates",
            "candidate_states": candidate_states,
            "factor_count": 0,
            "reference_candidate_count": 0,
            "duplicates": duplicate_audit,
            "geometry_counts": dict(sorted(geometry_counts.items())),
            "factors": [],
        })
    plugin_payload = json.dumps(
        [row.constraint_id for row in factors], separators=(",", ":")
    ).encode("ascii")
    plugin_digest = hashlib.sha256(plugin_payload).hexdigest()[:16]
    plugin = PathletLikelihoodPlugin(
        plugin_id=f"{plugin_scope}:plugin:{plugin_digest}",
        factors=tuple(factors),
    )
    return PathletDenoiseDiscovery(plugin, {
        "status": "soft_factors_emitted",
        "reason": None,
        "candidate_states": candidate_states,
        "raw_offset_states": raw_offset_states,
        "collapsed_offset_states": collapsed_offset_states,
        "offset_equivalence_collapsed": (
            raw_offset_states - collapsed_offset_states
        ),
        "factor_count": len(factors),
        "alternative_count": sum(len(row.alternatives) for row in factors),
        "reference_candidate_count": 0,
        "duplicates": duplicate_audit,
        "geometry_counts": dict(sorted(geometry_counts.items())),
        "plugin_id": plugin.plugin_id,
        "factors": factor_rows,
    })
