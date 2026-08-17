"""Pair-conditioned decisions for candidate-free residual sphere paths."""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass

from pilot import reverse_complement

from .likelihood import (
    FragmentLikelihoodConfig,
    _candidate_kmer_positions,
    _common_scoring_flanks,
    _conditional_fragment_scores,
)
from .residual_path import ResidualPathConfig, pursue_residual_path
from .solver import PairObservation


@dataclass(frozen=True)
class PairedResidualConfig:
    expected_insert_mean: float
    insert_sd: float
    read_length: int = 150
    mapping_kmer: int = 21
    minimum_mapping_kmers: int = 3
    maximum_insert_z: float = 3.0
    maximum_joint_placements: int = 32
    placement_ambiguity_penalty: float = 0.25
    scoring_flank_bases: int = 120
    missing_geometry_penalty: float = 1.0
    minimum_compatible_specific_fragments: int = 2
    pair_linkage_weight: float = 1.0


def _unlinked_mates(pairs: list[PairObservation]) -> list[PairObservation]:
    """Create a pairing-invariant read multiset for the edge-only proposal stage."""
    # Normalize both mates to the physical fragment's forward orientation before
    # discarding their link.  Stored R2 is reverse-complemented FASTQ sequence;
    # treating it as an R1 would hide the right sphere flank from path placement.
    mates = [
        (pair.r1, pair.q1) for pair in pairs
    ] + [
        (reverse_complement(pair.r2), pair.q2[::-1]) for pair in pairs
    ]
    mates.sort()
    return [
        PairObservation(f"unlinked:{index}", sequence, "", quality, "")
        for index, (sequence, quality) in enumerate(mates)
    ]


def _words(sequence: str, kmer: int) -> set[str]:
    return {
        sequence[start : start + kmer]
        for start in range(len(sequence) - kmer + 1)
        if set(sequence[start : start + kmer]) <= {"A", "C", "G", "T"}
    }


def pair_condition_residual_path(
    pairs: list[PairObservation],
    entrance: str,
    exit_node: str,
    residual_config: ResidualPathConfig,
    pair_config: PairedResidualConfig,
) -> dict:
    """Propose a path from unlinked sphere edges, then condition H1 on real pairs.

    Proposal generation deliberately sees the mate multiset without R1/R2 links.
    Consequently correct and broken links produce the same path hypothesis.  The
    decision layer then retains all tied k-mer placements and asks whether each
    physical fragment can place both mates in the correct order and insert range.
    """
    if pair_config.insert_sd <= 0 or pair_config.expected_insert_mean <= 0:
        raise ValueError("insert mean and dispersion must be positive")
    if pair_config.minimum_compatible_specific_fragments < 1:
        raise ValueError("minimum compatible fragment count must be positive")
    unlinked = _unlinked_mates(pairs)
    proposal = pursue_residual_path(unlinked, entrance, exit_node, residual_config)
    output = {
        **proposal,
        "proposal_status": proposal["status"],
        "proposal_pairing_invariant": True,
        "physical_fragments": len(pairs),
        "pair_informative_fragments": 0,
        "pair_compatible_specific_fragments": 0,
        "pair_linkage_log_gain": 0.0,
        "mean_pair_linkage_gain": 0.0,
        "pair_geometry_reasons": {},
        "scoring_left_flank_bases": 0,
        "scoring_right_flank_bases": 0,
        "paired_net_gain": proposal.get("net_gain", 0.0),
    }
    major = proposal.get("major_path")
    added = proposal.get("added_path")
    if not major or not added:
        output["status"] = proposal["status"]
        return output

    likelihood_config = FragmentLikelihoodConfig(
        expected_insert_mean=pair_config.expected_insert_mean,
        insert_sd=pair_config.insert_sd,
        read_length=pair_config.read_length,
        mapping_kmer=pair_config.mapping_kmer,
        minimum_mapping_kmers=pair_config.minimum_mapping_kmers,
        maximum_insert_z=pair_config.maximum_insert_z,
        maximum_joint_placements=pair_config.maximum_joint_placements,
        joint_placement_ambiguity_penalty=pair_config.placement_ambiguity_penalty,
        scoring_flank_bases=pair_config.scoring_flank_bases,
        missing_geometry_penalty=pair_config.missing_geometry_penalty,
    )
    left_flank, right_flank = _common_scoring_flanks(
        unlinked, [major, added], likelihood_config
    )
    extended_added = left_flank + added + right_flank
    positions = _candidate_kmer_positions(extended_added, pair_config.mapping_kmer)
    specific = _words(added, pair_config.mapping_kmer) - _words(
        major, pair_config.mapping_kmer
    )
    linkage_values = []
    compatible = 0
    reasons: Counter[str] = Counter()
    seen: set[tuple[str, str]] = set()
    for pair in pairs:
        observation = (pair.r1, pair.r2)
        if observation in seen:
            continue
        seen.add(observation)
        observed = _words(pair.r1, pair_config.mapping_kmer)
        observed.update(_words(reverse_complement(pair.r2), pair_config.mapping_kmer))
        if not observed.intersection(specific):
            continue
        _, linkage, reason, profile = _conditional_fragment_scores(
            extended_added, positions, pair, likelihood_config
        )
        linkage_values.append(linkage)
        reasons[reason] += 1
        if profile is not None and reason == "compatible":
            compatible += 1
    pair_gain = sum(linkage_values)
    paired_net = proposal.get("net_gain", 0.0) + pair_config.pair_linkage_weight * pair_gain
    pair_supported = compatible >= pair_config.minimum_compatible_specific_fragments
    if proposal["status"] == "h1_added" and pair_supported and paired_net >= residual_config.minimum_net_gain:
        status = "h1_added"
        reason = "residual_path_and_joint_pairs_support_h1"
    else:
        status = "h0_sufficient"
        reason = (
            "insufficient_joint_pair_support"
            if not pair_supported
            else "pair_conditioned_path_does_not_pay_complexity"
        )
    output.update(
        status=status,
        reason=reason,
        pair_informative_fragments=len(linkage_values),
        pair_compatible_specific_fragments=compatible,
        pair_linkage_log_gain=pair_gain,
        mean_pair_linkage_gain=(pair_gain / len(linkage_values) if linkage_values else 0.0),
        pair_geometry_reasons=dict(sorted(reasons.items())),
        scoring_left_flank_bases=len(left_flank),
        scoring_right_flank_bases=len(right_flank),
        paired_net_gain=paired_net,
    )
    return output
