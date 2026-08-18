"""Paired-fragment conditional path languages on the observed k-mer sphere.

An artifact-eligible H1 frontier string is a coordinate scaffold, not an
identity claim.  This module projects the original mate paths onto an extended
observed flank, keeps their order and fragment geometry, and reports the
smallest per-position language supported by replicated quality-weighted base
observations.  Positions that are not resolved remain explicit wildcards.
"""

from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict
from dataclasses import dataclass

from .likelihood import FragmentLikelihoodConfig, _common_scoring_flanks
from .paired_residual import _unlinked_mates
from .repeat_generalization import collapse_exact_duplicate_families, exact_duplicate_key
from .residual_blocks import ResidualBlockConfig, _pair_model
from .solver import PairObservation


DNA = "ACGT"


@dataclass(frozen=True)
class ConditionalPathConfig:
    """Fixed limits for an equal-length conditional path prototype."""

    kmer: int = 21
    entrance_anchor_bases: int = 20
    exit_anchor_bases: int = 20
    scoring_flank_bases: int = 220
    minimum_compatible_fragments: int = 2
    minimum_independent_observations: int = 2
    maximum_log_likelihood_drop: float = math.log(100.0)
    fallback_phred: int = 20


def _validate_config(config: ConditionalPathConfig, path_length: int) -> None:
    if config.kmer < 2:
        raise ValueError("kmer must be at least two bases")
    if config.entrance_anchor_bases < 1 or config.exit_anchor_bases < 1:
        raise ValueError("entrance and exit anchors must be positive")
    if config.entrance_anchor_bases + config.exit_anchor_bases > path_length:
        raise ValueError("entrance and exit anchors overlap")
    if config.scoring_flank_bases < 0:
        raise ValueError("scoring flank bases must be non-negative")
    if config.minimum_compatible_fragments < 1:
        raise ValueError("minimum compatible fragments must be positive")
    if config.minimum_independent_observations < 2:
        raise ValueError("base consensus requires independent replication")
    if config.maximum_log_likelihood_drop < 0.0:
        raise ValueError("likelihood drop must be non-negative")


def _quality_error(character: str, fallback: int) -> float:
    score = ord(character) - 33 if len(character) == 1 else fallback
    if score < 0 or score > 93:
        score = fallback
    return min(0.75, max(1e-6, 10.0 ** (-score / 10.0)))


def _intervals(mask: list[bool]) -> list[list[int]]:
    output: list[list[int]] = []
    for position, selected in enumerate(mask):
        if not selected:
            continue
        if not output or output[-1][1] != position:
            output.append([position, position + 1])
        else:
            output[-1][1] = position + 1
    return output


def _fixed_segments(allowed: list[str]) -> list[dict]:
    output = []
    start = None
    sequence: list[str] = []
    for position, bases in enumerate([*allowed, ""]):
        if len(bases) == 1:
            if start is None:
                start = position
            sequence.append(bases)
        elif start is not None:
            output.append({
                "start": start,
                "end": position,
                "sequence": "".join(sequence),
            })
            start = None
            sequence = []
    return output


def _project_side(
    model: dict,
    side: str,
    pair_id: str,
    left_flank_bases: int,
    path_length: int,
    kmer: int,
    fallback_phred: int,
) -> tuple[dict | None, list[tuple[int, str, str, str]]]:
    start = model[f"{side}_start"]
    read = model[f"{side}_read"]
    quality = model[f"{side}_quality"]
    if start is None or not read:
        return None, []
    if len(quality) != len(read):
        quality = chr(fallback_phred + 33) * len(read)
    path_start = start - left_flank_bases
    path_end = path_start + len(read)
    clipped_start = max(0, path_start)
    clipped_end = min(path_length, path_end)
    if clipped_start >= clipped_end:
        return None, []
    read_start = clipped_start - path_start
    read_end = read_start + clipped_end - clipped_start
    clipped_sequence = read[read_start:read_end]
    clipped_quality = quality[read_start:read_end]
    pathlet = {
        "pair_id": pair_id,
        "mate": model[f"{side}_mate"],
        "start": clipped_start,
        "end": clipped_end,
        "sequence": clipped_sequence,
        "quality": clipped_quality,
        "kmer_node_count": max(0, len(clipped_sequence) - kmer + 1),
        "sphere_edge_count": max(0, len(clipped_sequence) - kmer),
    }
    observations = [
        (clipped_start + offset, base, quality_character, pair_id)
        for offset, (base, quality_character) in enumerate(
            zip(clipped_sequence, clipped_quality, strict=True)
        )
    ]
    return pathlet, observations


def _build_class(
    molecules_by_id: dict[str, PairObservation],
    major_sequence: str,
    source: dict,
    left_flank: str,
    right_flank: str,
    block_config: ResidualBlockConfig,
    config: ConditionalPathConfig,
) -> tuple[dict | None, dict]:
    proposal = source["sequence"]
    if len(proposal) != len(major_sequence):
        return None, {
            "proposal_sequence_sha256": hashlib.sha256(proposal.encode()).hexdigest(),
            "reason": "length_change_out_of_scope",
        }
    extended = left_flank + proposal + right_flank
    fragment_constraints = []
    pathlets = []
    observations: dict[int, list[tuple[str, str, str]]] = defaultdict(list)
    missing_pair_ids = []
    used_molecules = set()
    for fragment in source.get("fragment_evidence", []):
        source_pair_id = fragment["pair_id"]
        pair = molecules_by_id.get(source_pair_id)
        if pair is None:
            missing_pair_ids.append(source_pair_id)
            continue
        pair_id = pair.pair_id
        if pair_id in used_molecules:
            continue
        used_molecules.add(pair_id)
        model = _pair_model(pair, extended, block_config)
        if model["geometry"] != "compatible":
            continue
        side_pathlets = []
        for side in ("left", "right"):
            pathlet, projected = _project_side(
                model,
                side,
                pair_id,
                len(left_flank),
                len(proposal),
                config.kmer,
                config.fallback_phred,
            )
            if pathlet is not None:
                side_pathlets.append(pathlet)
                pathlets.append(pathlet)
            for position, base, quality, fragment_id in projected:
                observations[position].append((fragment_id, base, quality))
        left_end = model["left_start"] - len(left_flank) + len(model["left_read"])
        right_start = model["right_start"] - len(left_flank)
        gap_start = max(0, left_end)
        gap_end = min(len(proposal), right_start)
        fragment_constraints.append({
            "pair_id": pair_id,
            "insert_z": model["insert_z"],
            "left_start": model["left_start"] - len(left_flank),
            "right_start": right_start,
            "unsequenced_interval": (
                [gap_start, gap_end] if gap_start < gap_end else None
            ),
            "pathlet_count": len(side_pathlets),
        })
    if len(fragment_constraints) < config.minimum_compatible_fragments:
        return None, {
            "proposal_sequence_sha256": hashlib.sha256(proposal.encode()).hexdigest(),
            "reason": "insufficient_compatible_fragment_geometry",
            "compatible_fragments": len(fragment_constraints),
            "missing_pair_ids": sorted(missing_pair_ids),
        }

    allowed = [DNA for _ in proposal]
    anchor_positions = set(range(config.entrance_anchor_bases)) | set(
        range(len(proposal) - config.exit_anchor_bases, len(proposal))
    )
    for position in anchor_positions:
        allowed[position] = major_sequence[position]
    replicated_positions = []
    for position, values in observations.items():
        if position in anchor_positions:
            continue
        if len({pair_id for pair_id, _, _ in values}) < config.minimum_independent_observations:
            continue
        log_likelihood = {base: 0.0 for base in DNA}
        for _, observed, quality in values:
            error = _quality_error(quality, config.fallback_phred)
            for base in DNA:
                log_likelihood[base] += math.log(
                    1.0 - error if base == observed else error / 3.0
                )
        best = max(log_likelihood.values())
        allowed[position] = "".join(
            base for base in DNA
            if best - log_likelihood[base] <= config.maximum_log_likelihood_drop
        )
        replicated_positions.append(position)

    fixed = [len(bases) == 1 for bases in allowed]
    ambiguous = [1 < len(bases) < len(DNA) for bases in allowed]
    unresolved = [len(bases) == len(DNA) for bases in allowed]
    internal = range(
        config.entrance_anchor_bases,
        len(proposal) - config.exit_anchor_bases,
    )
    exact = all(fixed)
    exact_sequence = "".join(allowed) if exact else None
    language_payload = {
        "path_length": len(proposal),
        "allowed_bases": allowed,
        "entrance_anchor_bases": config.entrance_anchor_bases,
        "exit_anchor_bases": config.exit_anchor_bases,
    }
    language_hash = hashlib.sha256(
        json.dumps(language_payload, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    row = {
        "status": "exact" if exact else "conditional",
        "path_length": len(proposal),
        "language_sha256": language_hash,
        "proposal_sequence_sha256": hashlib.sha256(proposal.encode()).hexdigest(),
        "exact_sequence": exact_sequence,
        "exact_sequence_sha256": (
            hashlib.sha256(exact_sequence.encode()).hexdigest() if exact_sequence else None
        ),
        "allowed_bases": allowed,
        "fixed_segments": _fixed_segments(allowed),
        "unresolved_intervals": _intervals(unresolved),
        "ambiguous_intervals": _intervals(ambiguous),
        "fixed_position_count": sum(fixed),
        "fixed_internal_position_count": sum(fixed[position] for position in internal),
        "ambiguous_position_count": sum(ambiguous),
        "unresolved_position_count": sum(unresolved),
        "replicated_observation_positions": sorted(replicated_positions),
        "compatible_fragment_count": len(fragment_constraints),
        "fragment_constraints": sorted(
            fragment_constraints, key=lambda row: row["pair_id"]
        ),
        "observed_pathlets": sorted(
            pathlets, key=lambda row: (row["pair_id"], row["start"], row["mate"])
        ),
        "missing_pair_ids": sorted(missing_pair_ids),
    }
    return row, {
        "proposal_sequence_sha256": row["proposal_sequence_sha256"],
        "reason": "conditional_class_emitted",
        "compatible_fragments": len(fragment_constraints),
    }


def infer_conditional_path_classes(
    pairs: list[PairObservation],
    major_sequence: str,
    artifact_result: dict,
    block_config: ResidualBlockConfig,
    config: ConditionalPathConfig | None = None,
) -> dict:
    """Infer H1 path languages without treating a frontier string as identity."""
    config = config or ConditionalPathConfig()
    _validate_config(config, len(major_sequence))
    if set(major_sequence) - set(DNA):
        raise ValueError("major sequence must contain only A/C/G/T")
    eligible = [
        row for row in artifact_result.get("rows", [])
        if row.get("artifact_eligible")
    ]
    if artifact_result.get("status") != "h1_added" or not eligible:
        return {
            "status": "h0_no_conditional_class",
            "reason": "artifact_aware_presence_did_not_pass_h1",
            "classes": [],
            "diagnostics": [],
            "duplicates": None,
            "reference_candidate_count": 0,
        }
    molecules, duplicate_audit = collapse_exact_duplicate_families(pairs)
    molecules_by_id = {pair.pair_id: pair for pair in molecules}
    molecule_by_key = {exact_duplicate_key(pair): pair for pair in molecules}
    molecules_by_id.update({
        pair.pair_id: molecule_by_key[exact_duplicate_key(pair)] for pair in pairs
    })
    flank_config = FragmentLikelihoodConfig(
        mapping_kmer=config.kmer,
        minimum_mapping_kmers=3,
        scoring_flank_bases=config.scoring_flank_bases,
    )
    left_flank, right_flank = _common_scoring_flanks(
        _unlinked_mates(pairs),
        [major_sequence, *(row["sequence"] for row in eligible)],
        flank_config,
    )
    classes = []
    diagnostics = []
    for source in eligible:
        row, diagnostic = _build_class(
            molecules_by_id,
            major_sequence,
            source,
            left_flank,
            right_flank,
            block_config,
            config,
        )
        diagnostics.append(diagnostic)
        if row is not None:
            classes.append(row)
    unique = {}
    for row in classes:
        unique.setdefault(row["language_sha256"], row)
    classes = sorted(
        unique.values(),
        key=lambda row: (
            row["status"] == "exact",
            row["fixed_position_count"],
            row["language_sha256"],
        ),
        reverse=True,
    )
    if any(row["status"] == "exact" for row in classes):
        status, reason = "exact_identity", "paired_pathlets_converged_to_one_sequence"
    elif classes:
        status, reason = "conditional_identity", "unresolved_intervals_remain_explicit"
    else:
        status, reason = "h1_geometry_unresolved", "no_h1_proposal_has_replicated_pair_geometry"
    return {
        "status": status,
        "reason": reason,
        "classes": classes,
        "diagnostics": diagnostics,
        "left_flank_bases": len(left_flank),
        "right_flank_bases": len(right_flank),
        "duplicates": duplicate_audit,
        "reference_candidate_count": 0,
    }


def sequence_is_compatible(path_class: dict, sequence: str) -> bool:
    """Return whether a sequence belongs to a reported conditional language."""
    allowed = path_class.get("allowed_bases", [])
    return len(sequence) == len(allowed) and all(
        base in choices for base, choices in zip(sequence, allowed, strict=True)
    )
