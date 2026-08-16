"""Bounded multi-fragment consensus chains on candidate sphere walks."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from pilot import reverse_complement

from .likelihood import (
    FragmentLikelihoodConfig,
    _candidate_kmer_positions,
    _candidate_specific_blocks,
    _conditional_fragment_scores,
    _observed_specific_blocks,
)
from .solver import PairObservation


@dataclass(frozen=True)
class _PlacedFragment:
    fragment_id: str
    start: int
    end: int
    blocks: frozenset[int]
    two_sided: bool
    linkage: float


def _unique_pairs(pairs: list[PairObservation]) -> list[PairObservation]:
    output = []
    seen: set[tuple[str, str]] = set()
    for pair in pairs:
        observation = (pair.r1, pair.r2)
        if observation not in seen:
            seen.add(observation)
            output.append(pair)
    return output


def _overlap_components(records: list[_PlacedFragment]) -> list[list[_PlacedFragment]]:
    """Return connected components of closed fragment intervals on one path."""
    components: list[list[_PlacedFragment]] = []
    current: list[_PlacedFragment] = []
    current_end = -1
    for record in sorted(records, key=lambda row: (row.start, row.end, row.fragment_id)):
        if current and record.start > current_end:
            components.append(current)
            current = []
            current_end = -1
        current.append(record)
        current_end = max(current_end, record.end)
    if current:
        components.append(current)
    return components


def _component_summary(
    component: list[_PlacedFragment],
    *,
    block_count: int,
    path_bases: int,
    minimum_shared_fragment_support: int,
) -> dict[str, float | int | list[int]]:
    block_support: dict[int, int] = {}
    for record in component:
        for block in record.blocks:
            block_support[block] = block_support.get(block, 0) + 1
    observed_blocks = sorted(block_support)
    replicated = sum(
        value >= minimum_shared_fragment_support for value in block_support.values()
    )
    support_mass = sum(math.log1p(value) for value in block_support.values())
    normalized_support = support_mass / math.sqrt(max(1, block_count))
    two_sided = sum(record.two_sided for record in component)
    span = max(record.end for record in component) - min(record.start for record in component)
    span_fraction = min(1.0, span / max(1, path_bases))
    mean_linkage = float(np.mean([record.linkage for record in component]))
    # The formula is intentionally fixed and low-dimensional for the mechanism
    # pilot.  Identity support dominates; fragment replication, two-sided phase,
    # physical span and linkage only refine a connected candidate path.
    score = (
        normalized_support
        + math.log1p(len(component))
        + 0.5 * math.log1p(two_sided)
        + 0.25 * span_fraction
        + 0.25 * max(0.0, mean_linkage)
    )
    return {
        "score": score,
        "supporting_fragments": len(component),
        "observed_specific_blocks": len(observed_blocks),
        "replicated_specific_blocks": replicated,
        "two_sided_fragments": two_sided,
        "span_bases": span,
        "span_fraction": span_fraction,
        "mean_conditional_linkage": mean_linkage,
        "observed_block_ids": observed_blocks,
    }


def _score_one_path(
    pairs: list[PairObservation],
    candidate: str,
    major_paths: list[str],
    config: FragmentLikelihoodConfig,
) -> dict:
    block_ids, block_count = _candidate_specific_blocks(
        candidate, major_paths, config.mapping_kmer
    )
    positions = _candidate_kmer_positions(candidate, config.mapping_kmer)
    records: list[_PlacedFragment] = []
    for pair in pairs:
        _, linkage, reason, profile = _conditional_fragment_scores(
            candidate, positions, pair, config
        )
        if profile is None or reason != "compatible":
            continue
        left = _observed_specific_blocks(
            pair.r1,
            candidate,
            profile.r1_start,
            block_ids,
            config.mapping_kmer,
        )
        forward_r2 = reverse_complement(pair.r2)
        right = _observed_specific_blocks(
            forward_r2,
            candidate,
            profile.r2_start,
            block_ids,
            config.mapping_kmer,
        )
        blocks = left | right
        if not blocks:
            continue
        records.append(
            _PlacedFragment(
                fragment_id=pair.pair_id,
                start=profile.r1_start,
                end=profile.r2_start + len(forward_r2),
                blocks=frozenset(blocks),
                two_sided=bool(left and right),
                linkage=linkage,
            )
        )
    summaries = [
        _component_summary(
            component,
            block_count=block_count,
            path_bases=len(candidate),
            minimum_shared_fragment_support=config.minimum_shared_fragment_support,
        )
        for component in _overlap_components(records)
    ]
    best = max(
        summaries,
        key=lambda row: (
            row["score"],
            row["supporting_fragments"],
            row["observed_specific_blocks"],
        ),
        default=None,
    )
    if best is None:
        best = {
            "score": 0.0,
            "supporting_fragments": 0,
            "observed_specific_blocks": 0,
            "replicated_specific_blocks": 0,
            "two_sided_fragments": 0,
            "span_bases": 0,
            "span_fraction": 0.0,
            "mean_conditional_linkage": 0.0,
            "observed_block_ids": [],
        }
    return {
        "sequence": candidate,
        "candidate_specific_blocks": block_count,
        "connected_components": len(summaries),
        **best,
    }


def score_shared_path_chains(
    pairs: list[PairObservation],
    candidate_sequences: list[str],
    config: FragmentLikelihoodConfig,
) -> dict:
    """Rank connected alternate paths by joint support from multiple fragments.

    Candidate zero is the truth-blind depth-leading major path produced by the
    bounded sphere-path generator.  Every alternate is extended with the same
    fixed flanks and scored on the same deduplicated paired-fragment set.
    """
    candidates = list(dict.fromkeys(candidate_sequences))
    if len(candidates) < 2:
        return {"status": "non_identifiable", "reason": "fewer_than_two_candidate_paths", "rows": []}
    if bool(config.scoring_left_flank) != bool(config.scoring_right_flank):
        raise ValueError("fixed scoring flanks must be supplied together")
    pairs = _unique_pairs(pairs)
    left, right = config.scoring_left_flank, config.scoring_right_flank
    extended = [left + candidate + right for candidate in candidates]
    major_paths = [extended[0]]
    rows = [
        _score_one_path(pairs, candidate, major_paths, config)
        for candidate in extended[1:]
    ]
    for row, sequence in zip(rows, candidates[1:], strict=True):
        row["sequence"] = sequence
        row["fragment_contributions"] = len(pairs)
    rows.sort(
        key=lambda row: (
            row["score"],
            row["supporting_fragments"],
            row["observed_specific_blocks"],
            row["sequence"],
        ),
        reverse=True,
    )
    best = rows[0]
    return {
        "status": "ranked" if best["supporting_fragments"] else "non_identifiable",
        "reason": None if best["supporting_fragments"] else "no_connected_specific_fragment_chain",
        "sequence": best["sequence"] if best["supporting_fragments"] else None,
        "candidate_count": len(candidates),
        "alternate_candidate_count": len(rows),
        "fragment_contributions": len(pairs),
        "scoring_left_flank_bases": len(left),
        "scoring_right_flank_bases": len(right),
        "rows": rows,
    }
