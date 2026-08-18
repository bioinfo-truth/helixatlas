"""Error-aware path-set classes and stable within-class identity resolution."""

from __future__ import annotations

import hashlib
from collections import defaultdict
from dataclasses import dataclass

from .joint_path_cover import _event_linkage_connectivity, _minimum_path_cover
from .repeat_equivalence import RepeatEquivalenceConfig, _variable_intervals


@dataclass(frozen=True)
class FragmentJackknifeConfig:
    """Finite bounds for leave-one-physical-fragment-out hypotheses."""

    maximum_alternative_identity_sets: int = 256
    maximum_cover_states: int = 100_000


def _singleton_fragment_groups(joint: dict) -> dict[str, int]:
    """Return active class-bit masks grouped by their sole physical fragment."""
    compatible = joint.get("compatible_evidence_mask", 0)
    grouped: dict[str, int] = defaultdict(int)
    for index, row in enumerate(joint.get("evidence", {}).get("classes", [])):
        bit = 1 << index
        fragments = row.get("supporting_fragment_ids", [])
        if (
            compatible & bit
            and row.get("kind") == "fragment_linkage"
            and row.get("supporting_fragment_count") == 1
            and len(fragments) == 1
        ):
            grouped[fragments[0]] |= bit
    return dict(sorted(grouped.items()))


def _cover_state(
    joint: dict,
    fragment_id: str | None,
    removed_mask: int,
    config: FragmentJackknifeConfig,
) -> dict:
    compatible = joint.get("compatible_evidence_mask", 0)
    reduced_mask = compatible & ~removed_mask
    evidence_rows = joint.get("evidence", {}).get("classes", [])
    if not reduced_mask:
        cover = {
            "status": "search_incomplete_ambiguous",
            "reason": "no_evidence_remains_after_fragment_removal",
            "minimum_component_count": None,
            "optimal_identity_sets_capped": [],
        }
    else:
        cover = _minimum_path_cover(
            [
                (
                    row["covered_linkage_mask"] & reduced_mask,
                    row["sequence_sha256"],
                )
                for row in joint.get("path_coverage", [])
            ],
            reduced_mask,
            config.maximum_alternative_identity_sets,
            config.maximum_cover_states,
        )
    active_ids = {
        row["class_id"] for index, row in enumerate(evidence_rows)
        if reduced_mask & (1 << index)
    }
    connectivity = _event_linkage_connectivity(
        joint.get("evidence", {"classes": []}), active_ids
    )
    identity_sets = cover.get("optimal_identity_sets_capped", [])
    cover_complete = cover.get("status") != "search_incomplete_ambiguous"
    identity_linked = bool(
        connectivity.get("all_events_linked")
        and connectivity.get("linkage_component_count")
        == cover.get("minimum_component_count")
    )
    return {
        "state_id": "baseline" if fragment_id is None else f"without:{fragment_id}",
        "removed_fragment_id": fragment_id,
        "removed_class_count": removed_mask.bit_count(),
        "removed_class_ids": [
            row["class_id"] for index, row in enumerate(evidence_rows)
            if removed_mask & (1 << index)
        ],
        "active_evidence_class_count": reduced_mask.bit_count(),
        "cover_status": cover.get("status"),
        "cover_reason": cover.get("reason"),
        "minimum_component_count": cover.get("minimum_component_count"),
        "optimal_identity_sets_capped": identity_sets,
        "all_events_linked": connectivity.get("all_events_linked", False),
        "linkage_component_count": connectivity.get("linkage_component_count"),
        "cover_complete": cover_complete,
        "identity_linked": identity_linked,
        "structurally_resolved": cover_complete and identity_linked,
    }


def build_fragment_error_hypothesis_class(
    joint: dict,
    config: FragmentJackknifeConfig | None = None,
) -> dict:
    """Build the path-set class before attempting strain identity selection.

    The class is the union of exact minimum explanations for the full evidence
    and for every admissible error state in which all linkage obligations owned
    exclusively by one physical fragment are removed together.
    """
    config = config or FragmentJackknifeConfig()
    if config.maximum_alternative_identity_sets < 2:
        raise ValueError("at least two alternative identity sets must be retained")
    if config.maximum_cover_states < 1:
        raise ValueError("maximum cover states must be positive")

    groups = _singleton_fragment_groups(joint)
    states = [_cover_state(joint, None, 0, config)]
    states.extend(
        _cover_state(joint, fragment_id, removed_mask, config)
        for fragment_id, removed_mask in groups.items()
    )
    identity_sets = sorted({
        tuple(identity_set)
        for state in states
        for identity_set in state["optimal_identity_sets_capped"]
    })
    members = sorted({digest for identity_set in identity_sets for digest in identity_set})
    incomplete = any(not state["cover_complete"] for state in states)
    payload = "||".join("|".join(identity_set) for identity_set in identity_sets)
    return {
        "status": (
            "fragment_error_hypothesis_class_incomplete"
            if incomplete else "fragment_error_hypothesis_class"
        ),
        "reason": (
            "at_least_one_error_state_is_not_jointly_resolved"
            if incomplete else "minimum_path_sets_unioned_across_single_fragment_error_states"
        ),
        "class_id": hashlib.sha256(payload.encode("ascii")).hexdigest() if payload else None,
        "identity_set_count": len(identity_sets),
        "optimal_identity_sets": [list(row) for row in identity_sets],
        "member_count": len(members),
        "member_sequence_sha256": members,
        "states": states,
        "tested_singleton_fragment_count": len(groups),
        "structurally_complete": not incomplete,
        "truth_or_reference_used": False,
        "reference_candidate_count": 0,
    }


def _score_identity_set(identity_set: list[str], rows: dict[str, dict]) -> tuple[float, int] | None:
    members = [rows.get(digest) for digest in identity_set]
    if any(row is None for row in members):
        return None
    return (
        sum(row["multiplicity_adjusted_depth_mad"] for row in members),
        min(row["event_depth_count"] for row in members),
    )


def resolve_fragment_error_hypothesis_class(
    joint: dict,
    hypothesis_class: dict,
    config: RepeatEquivalenceConfig | None = None,
) -> dict:
    """Resolve a class only when one path set wins in every admissible state."""
    config = config or RepeatEquivalenceConfig()
    if config.minimum_depth_mad_margin < 0:
        raise ValueError("depth MAD margin must be non-negative")
    rows = {
        row["sequence_sha256"]: row for row in joint.get("path_coverage", [])
    }
    state_results = []
    for state in hypothesis_class.get("states", []):
        scored = []
        for identity_set in state["optimal_identity_sets_capped"]:
            score = _score_identity_set(identity_set, rows)
            if score is not None:
                scored.append((score[0], tuple(identity_set), score[1]))
        scored.sort()
        winner = None
        margin = None
        if state["structurally_resolved"] and scored:
            if len(scored) == 1:
                winner = scored[0][1]
            else:
                margin = scored[1][0] - scored[0][0]
                if (
                    scored[0][2] >= config.minimum_event_depths
                    and margin >= config.minimum_depth_mad_margin
                ):
                    winner = scored[0][1]
        state_results.append({
            "state_id": state["state_id"],
            "winner_identity_set": list(winner) if winner else None,
            "best_depth_mad_sum": scored[0][0] if scored else None,
            "second_depth_mad_sum": scored[1][0] if len(scored) > 1 else None,
            "depth_mad_margin": margin,
            "candidate_identity_set_count": len(scored),
        })

    winners = {
        tuple(row["winner_identity_set"])
        for row in state_results if row["winner_identity_set"] is not None
    }
    converged = bool(
        hypothesis_class.get("structurally_complete")
        and state_results
        and all(row["winner_identity_set"] is not None for row in state_results)
        and len(winners) == 1
    )
    if converged:
        selected_set = list(next(iter(winners)))
        return {
            "status": "depth_band_unique" if len(selected_set) == 1 else "depth_band_path_set_unique",
            "reason": (
                "same_strain_wins_in_every_single_fragment_error_state"
                if len(selected_set) == 1
                else "same_strain_combination_wins_in_every_single_fragment_error_state"
            ),
            "class_id": hypothesis_class.get("class_id"),
            "selected_sequence_sha256": selected_set[0] if len(selected_set) == 1 else None,
            "selected_identity_set": selected_set,
            "member_sequence_sha256": selected_set,
            "state_resolution": state_results,
            "fragment_jackknife_unique": True,
            "truth_or_reference_used": False,
            "reference_candidate_count": 0,
        }

    members = hypothesis_class.get("member_sequence_sha256", [])
    sequences = [rows[digest]["sequence"] for digest in members if digest in rows]
    same_length = bool(sequences) and len({len(sequence) for sequence in sequences}) == 1
    path_sets = hypothesis_class.get("optimal_identity_sets", [])
    multi_path = any(len(identity_set) > 1 for identity_set in path_sets)
    status = (
        "fragment_error_hypothesis_incomplete"
        if not hypothesis_class.get("structurally_complete")
        else "fragment_error_path_set_equivalence"
        if multi_path else "fragment_error_equivalence"
    )
    return {
        "status": status,
        "reason": (
            "error_aware_hypothesis_class_is_not_structurally_complete"
            if not hypothesis_class.get("structurally_complete")
            else "no_identity_set_wins_in_every_single_fragment_error_state"
        ),
        "class_id": hypothesis_class.get("class_id"),
        "member_count": len(members),
        "member_sequence_sha256": members,
        "optimal_identity_sets_capped": path_sets,
        "selected_sequence_sha256": None,
        "selected_identity_set": None,
        "state_resolution": state_results,
        "variable_intervals": _variable_intervals(sequences) if same_length else [],
        "invariant_base_fraction": (
            sum(len(set(values)) == 1 for values in zip(*sequences, strict=True))
            / len(sequences[0]) if same_length else None
        ),
        "fragment_jackknife_unique": False,
        "truth_or_reference_used": False,
        "reference_candidate_count": 0,
    }
