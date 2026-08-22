"""Merge joint bubble opinions into presence without changing path membership."""

from __future__ import annotations

from dataclasses import dataclass

from .sphere_bubble_extraction import SphereBubbleExtractionResult
from .sphere_joint_denoise import JointBubbleDenoiseResult


@dataclass(frozen=True)
class BubblePresenceMergeResult:
    input_factor_ids: tuple[str, ...]
    retained_factor_ids: tuple[str, ...]
    suppressed_factor_ids: tuple[str, ...]
    compound_passthrough_factor_ids: tuple[str, ...]
    neutral_passthrough_factor_ids: tuple[str, ...]
    biological_factor_ids: tuple[str, ...]
    unresolved_factor_ids: tuple[str, ...]
    error_factor_ids: tuple[str, ...]
    abstained_factor_ids: tuple[str, ...]
    h1_emitted: bool
    presence_status: str
    output_is_input_subset: bool
    paths_created: bool
    audit: dict


def merge_bubble_presence_opinions(
    compatible_factor_ids: tuple[str, ...],
    extraction: SphereBubbleExtractionResult,
    joint: JointBubbleDenoiseResult,
) -> BubblePresenceMergeResult:
    """Refine presence-supporting factors while preserving the path language."""
    inputs = tuple(sorted(set(compatible_factor_ids)))
    opinion_by_event = {row.event_id: row.opinion for row in joint.event_opinions}
    event_by_factor = {row.factor_id: row for row in extraction.events}
    abstained = {
        row.factor_id for row in extraction.abstained_factors if row.factor_id in inputs
    }
    retained = set()
    compound = set()
    neutral = {
        factor_id
        for factor_id in extraction.neutral_factor_ids
        if factor_id in inputs
    }
    biological = set()
    unresolved = set()
    errors = set()
    for factor_id in inputs:
        if factor_id in neutral:
            retained.add(factor_id)
            continue
        event = event_by_factor.get(factor_id)
        if event is None:
            abstained.add(factor_id)
            continue
        if not event.joint_likelihood_eligible:
            retained.add(factor_id)
            compound.add(factor_id)
            continue
        opinion = opinion_by_event.get(event.event_id)
        if opinion == "biological_path":
            retained.add(factor_id)
            biological.add(factor_id)
        elif opinion == "error":
            errors.add(factor_id)
        else:
            unresolved.add(factor_id)
    suppressed = unresolved | errors
    if abstained:
        emitted = False
        status = "resource_or_extraction_unresolved"
    elif retained:
        emitted = True
        status = "h1_supported_factor_subset"
    elif inputs:
        emitted = False
        status = "ambiguous_no_presence"
    else:
        emitted = False
        status = "h0_no_compatible_factor"
    output_subset = retained <= set(inputs)
    return BubblePresenceMergeResult(
        inputs,
        tuple(sorted(retained)),
        tuple(sorted(suppressed)),
        tuple(sorted(compound)),
        tuple(sorted(neutral)),
        tuple(sorted(biological)),
        tuple(sorted(unresolved)),
        tuple(sorted(errors)),
        tuple(sorted(abstained)),
        emitted,
        status,
        output_subset,
        False,
        {
            "status": status,
            "input_factor_count": len(inputs),
            "retained_factor_count": len(retained),
            "suppressed_factor_count": len(suppressed),
            "compound_passthrough_count": len(compound),
            "neutral_passthrough_count": len(neutral),
            "biological_factor_count": len(biological),
            "unresolved_factor_count": len(unresolved),
            "error_factor_count": len(errors),
            "abstained_factor_count": len(abstained),
            "output_is_input_subset": output_subset,
            "path_membership_changed": False,
            "presence_created_by_plugin": False,
            "paths_created": False,
            "reference_candidate_count": 0,
            "rank_pruning_used": False,
        },
    )
