"""Artifact-aware presence and symmetric path-component reporting."""

from __future__ import annotations

import hashlib
from collections import defaultdict
from dataclasses import dataclass


@dataclass(frozen=True)
class ArtifactPresenceConfig:
    minimum_multi_event_fragments: int = 2
    minimum_single_event_fragments: int = 3
    minimum_cycle_delta: int = 5
    systematic_cycle_window: int = 3
    maximum_systematic_cycle_gain_fraction: float = 0.5


def _cycle_gain_concentration(
    fragments: list[dict], window: int
) -> tuple[float | None, tuple[int, int] | None, float]:
    by_cycle: dict[int, float] = defaultdict(float)
    profile_available = False
    for fragment in fragments:
        profile = fragment.get("positive_cycle_log_gain")
        if profile is None:
            continue
        profile_available = True
        for raw_cycle, value in profile.items():
            by_cycle[int(raw_cycle)] += float(value)
    total = sum(by_cycle.values())
    if not profile_available or total <= 0.0:
        return None, None, total
    starts = range(min(by_cycle), max(by_cycle) + 1)
    best_start, best_mass = max(
        (
            (start, sum(
                value for cycle, value in by_cycle.items()
                if start <= cycle < start + window
            ))
            for start in starts
        ),
        key=lambda row: (row[1], -row[0]),
    )
    return best_mass / total, (best_start, best_start + window), total


def score_artifact_aware_presence(
    block_result: dict,
    config: ArtifactPresenceConfig | None = None,
) -> dict:
    """Require replicated genome coordinates and read-cycle diversity for H1."""
    config = config or ArtifactPresenceConfig()
    if config.systematic_cycle_window < 1:
        raise ValueError("systematic cycle window must be positive")
    if not 0.0 < config.maximum_systematic_cycle_gain_fraction <= 1.0:
        raise ValueError("systematic cycle gain fraction must be in (0, 1]")
    audited = []
    for source in block_result.get("rows", []):
        row = dict(source)
        by_position: dict[int, list[dict]] = defaultdict(list)
        for fragment in row.get("fragment_evidence", []):
            for event in fragment.get("event_observations", []):
                by_position[event["path_position"]].append({
                    **event,
                    "pair_id": fragment["pair_id"],
                })
        replicated = []
        diverse = []
        for position, observations in sorted(by_position.items()):
            by_fragment = {item["pair_id"]: item for item in observations}
            if len(by_fragment) < 2:
                continue
            cycles = [item["read_cycle"] for item in by_fragment.values()]
            replicated.append(position)
            if max(cycles) - min(cycles) >= config.minimum_cycle_delta:
                diverse.append(position)
        required = (
            config.minimum_single_event_fragments
            if row.get("specific_event_count", 0) == 1
            else config.minimum_multi_event_fragments
        )
        maximum_position_fragments = max(
            (len({item["pair_id"] for item in values}) for values in by_position.values()),
            default=0,
        )
        concentration, cycle_window, positive_gain = _cycle_gain_concentration(
            row.get("fragment_evidence", []), config.systematic_cycle_window
        )
        correlated_cycle_error_compatible = bool(
            concentration is not None
            and concentration >= config.maximum_systematic_cycle_gain_fraction
        )
        artifact_eligible = bool(
            row.get("eligible")
            and maximum_position_fragments >= required
            and diverse
            and not correlated_cycle_error_compatible
        )
        row.update({
            "artifact_eligible": artifact_eligible,
            "required_coordinate_fragments": required,
            "maximum_coordinate_fragments": maximum_position_fragments,
            "replicated_event_positions": replicated,
            "cycle_diverse_event_positions": diverse,
            "positive_cycle_log_gain": positive_gain,
            "maximum_cycle_window": cycle_window,
            "maximum_cycle_gain_fraction": concentration,
            "correlated_cycle_error_compatible": correlated_cycle_error_compatible,
        })
        audited.append(row)
    audited.sort(
        key=lambda row: (
            row["artifact_eligible"], row.get("net_gain", float("-inf")), row["sequence"]
        ),
        reverse=True,
    )
    eligible = [row for row in audited if row["artifact_eligible"]]
    old_eligible = [row for row in audited if row.get("eligible")]
    correlated_error = [
        row for row in old_eligible if row["correlated_cycle_error_compatible"]
    ]
    if eligible:
        status = "h1_added"
        reason = "cross_fragment_coordinate_and_cycle_support_h1"
    elif correlated_error:
        status = "molecule_or_cycle_ambiguous"
        reason = "candidate_gain_is_explained_by_correlated_read_cycles"
    elif old_eligible:
        status = "molecule_or_cycle_ambiguous"
        reason = "coherent_path_lacks_diverse_coordinate_replication"
    else:
        status = block_result.get("status", "h0_sufficient")
        reason = block_result.get("reason", "path_blocks_do_not_support_h1")
    return {
        "status": status,
        "reason": reason,
        "best_path": eligible[0]["sequence"] if eligible else None,
        "rows": audited,
        "eligible_paths": len(eligible),
        "ambiguous_old_eligible_paths": len(old_eligible) - len(eligible),
        "correlated_cycle_error_paths": len(correlated_error),
        "reference_candidate_count": 0,
    }


def assemble_component_path_set(major_path: str | None, ranked_classes: dict | None) -> dict:
    """Return H0 and supported residual strings without major/minor label loss."""
    components = []
    if major_path:
        components.append({
            "sequence": major_path,
            "sequence_sha256": hashlib.sha256(major_path.encode("ascii")).hexdigest(),
            "role": "h0_component",
        })
    if ranked_classes and ranked_classes.get("top_evidence_set"):
        selected = set(ranked_classes["top_evidence_set"]["member_sequence_sha256"])
        for group in ranked_classes["classes"]:
            if not group.get("in_top_evidence_set"):
                continue
            for member in group["members"]:
                if member["sequence_sha256"] in selected:
                    components.append({
                        "sequence": member["sequence"],
                        "sequence_sha256": member["sequence_sha256"],
                        "role": "h1_supported_component",
                    })
    unique = {}
    for row in components:
        existing = unique.get(row["sequence_sha256"])
        if existing is None:
            unique[row["sequence_sha256"]] = row
        elif existing["role"] != row["role"]:
            existing["role"] = "h0_and_h1_component"
    rows = sorted(unique.values(), key=lambda row: (row["role"], row["sequence_sha256"]))
    return {
        "status": "resolved" if len(rows) == 1 else "multi_component",
        "component_count": len(rows),
        "component_sequence_sha256": [row["sequence_sha256"] for row in rows],
        "components": rows,
        "reference_candidate_count": 0,
    }
