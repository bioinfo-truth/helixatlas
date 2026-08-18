"""Evidence-equivalent tandem-repeat path classes and depth-band diagnostics."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass


@dataclass(frozen=True)
class RepeatEquivalenceConfig:
    minimum_depth_mad_margin: float = 0.5
    minimum_event_depths: int = 3
    maximum_members: int = 256


def _variable_intervals(sequences: list[str]) -> list[tuple[int, int]]:
    if not sequences:
        return []
    variable = [
        index for index, values in enumerate(zip(*sequences, strict=True))
        if len(set(values)) > 1
    ]
    intervals = []
    for index in variable:
        if not intervals or index > intervals[-1][1]:
            intervals.append([index, index + 1])
        else:
            intervals[-1][1] = index + 1
    return [tuple(row) for row in intervals]


def classify_repeat_equivalence(
    joint: dict, config: RepeatEquivalenceConfig | None = None
) -> dict:
    config = config or RepeatEquivalenceConfig()
    if config.minimum_depth_mad_margin < 0:
        raise ValueError("depth MAD margin must be non-negative")
    if config.maximum_members < 2:
        raise ValueError("maximum members must permit ambiguity detection")
    if joint.get("minimum_component_count") != 1:
        identity_sets = joint.get("optimal_identity_sets_capped", [])
        payload = "||".join(
            "|".join(sorted(member_set)) for member_set in identity_sets
        )
        return {
            "status": "path_set_equivalence",
            "reason": "minimum_explanation_requires_multiple_paths",
            "class_id": (
                hashlib.sha256(payload.encode("ascii")).hexdigest()
                if payload else None
            ),
            "member_count": len({
                digest for member_set in identity_sets for digest in member_set
            }),
            "optimal_identity_set_count_capped": len(identity_sets),
            "optimal_identity_sets_capped": identity_sets,
            "member_sequence_sha256": sorted({
                digest for member_set in identity_sets for digest in member_set
            }),
            "truth_or_reference_used": False,
        }
    compatible = joint.get("compatible_evidence_mask", 0)
    members = [
        row for row in joint.get("path_coverage", [])
        if row["covered_linkage_mask"] == compatible
    ]
    if not members:
        return {
            "status": "linkage_insufficient_abstention",
            "reason": "no_single_path_covers_compatible_evidence",
            "member_count": 0,
            "truth_or_reference_used": False,
        }
    if len(members) > config.maximum_members:
        return {
            "status": "equivalence_class_bound_exceeded",
            "reason": "too_many_evidence_equivalent_members",
            "member_count": len(members),
            "truth_or_reference_used": False,
        }
    members.sort(key=lambda row: (
        row["multiplicity_adjusted_depth_mad"], row["sequence_sha256"]
    ))
    sequences = [row["sequence"] for row in members]
    best = members[0]
    second_mad = (
        members[1]["multiplicity_adjusted_depth_mad"]
        if len(members) > 1 else float("inf")
    )
    margin = second_mad - best["multiplicity_adjusted_depth_mad"]
    split = bool(
        len(members) > 1
        and best["event_depth_count"] >= config.minimum_event_depths
        and margin >= config.minimum_depth_mad_margin
    )
    class_payload = "|".join(sorted(row["sequence_sha256"] for row in members))
    return {
        "status": "depth_band_unique" if split or len(members) == 1 else "repeat_equivalence_class",
        "reason": (
            "one_member_has_frozen_depth_band_margin" if split
            else "one_evidence_equivalent_member" if len(members) == 1
            else "depth_band_does_not_split_evidence_equivalence"
        ),
        "class_id": hashlib.sha256(class_payload.encode("ascii")).hexdigest(),
        "member_count": len(members),
        "member_sequence_sha256": [row["sequence_sha256"] for row in members],
        "selected_sequence_sha256": best["sequence_sha256"] if split or len(members) == 1 else None,
        "depth_band_split": split,
        "best_depth_mad": best["multiplicity_adjusted_depth_mad"],
        "second_depth_mad": second_mad if second_mad != float("inf") else None,
        "depth_mad_margin": margin if second_mad != float("inf") else None,
        "variable_intervals": _variable_intervals(sequences),
        "invariant_base_fraction": (
            sum(len(set(values)) == 1 for values in zip(*sequences, strict=True))
            / len(sequences[0])
        ),
        "truth_or_reference_used": False,
    }
