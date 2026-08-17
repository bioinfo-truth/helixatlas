"""Truth-blind bounded stability certificates for sphere-path search."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class SearchStabilityConfig:
    """Frozen node-history escalation and terminal stability rule."""

    history_schedule: tuple[int, ...] = (3, 6, 8)
    minimum_stable_terminal_levels: int = 2


def _identity_signature(stage: dict) -> tuple[str, tuple[str, ...]]:
    return (
        stage["artifact_presence_status"],
        tuple(sorted(stage["component_sequence_sha256"])),
    )


def certify_component_search(
    stages: list[dict],
    config: SearchStabilityConfig | None = None,
) -> dict:
    """Certify an unpruned or terminally stable component result.

    Stages must be generated in the frozen history schedule without consulting
    truth.  The certificate is deliberately bounded: it establishes either that
    the frontier did not hit its configured beam/path limits, or that the caller
    identity was unchanged over the final predeclared search levels.  It does not
    claim exhaustive enumeration outside those structural bounds.
    """
    config = config or SearchStabilityConfig()
    if not stages:
        raise ValueError("at least one search stage is required")
    if config.minimum_stable_terminal_levels < 2:
        raise ValueError("at least two terminal levels are required")
    schedule = config.history_schedule
    if len(schedule) < config.minimum_stable_terminal_levels:
        raise ValueError("history schedule is shorter than the stability window")
    if any(value < 0 for value in schedule):
        raise ValueError("history schedule must be non-negative")
    if any(right <= left for left, right in zip(schedule, schedule[1:])):
        raise ValueError("history schedule must be strictly increasing")
    observed = tuple(stage["histories_per_node"] for stage in stages)
    if observed != schedule[: len(stages)]:
        raise ValueError("search stages do not follow the frozen history schedule")

    first = stages[0]
    first_unpruned = (
        not first["final_frontier_saturated"]
        and not first["path_output_truncated"]
    )
    if first_unpruned:
        selected = first
        status = "search_complete_within_bounds"
        reason = "frontier_and_path_output_not_truncated"
        stable_levels = 1
        emission_allowed = True
    elif len(stages) == len(schedule):
        window = stages[-config.minimum_stable_terminal_levels :]
        signatures = [_identity_signature(stage) for stage in window]
        stable = all(signature == signatures[0] for signature in signatures[1:])
        selected = stages[-1]
        stable_levels = len(window) if stable else 0
        if stable:
            status = "search_stable_within_schedule"
            reason = "terminal_component_identity_stable"
            emission_allowed = True
        else:
            status = "search_incomplete_ambiguous"
            reason = "terminal_component_identity_changed"
            emission_allowed = False
    else:
        selected = stages[-1]
        status = "search_incomplete_ambiguous"
        reason = "frozen_history_schedule_not_completed"
        stable_levels = 0
        emission_allowed = False

    selected_components = tuple(sorted(selected["component_sequence_sha256"]))
    return {
        "status": status,
        "reason": reason,
        "bounded_certificate": True,
        "formal_global_completeness_claimed": False,
        "h1_emission_allowed": emission_allowed,
        "reported_artifact_presence_status": (
            selected["artifact_presence_status"]
            if emission_allowed
            else "search_incomplete_ambiguous"
        ),
        "reported_component_sequence_sha256": (
            list(selected_components) if emission_allowed else []
        ),
        "selected_stage_index": len(stages) - 1,
        "selected_histories_per_node": selected["histories_per_node"],
        "stable_terminal_levels": stable_levels,
        "stage_identity_signatures": [
            {
                "histories_per_node": stage["histories_per_node"],
                "artifact_presence_status": _identity_signature(stage)[0],
                "component_sequence_sha256": list(_identity_signature(stage)[1]),
            }
            for stage in stages
        ],
    }
