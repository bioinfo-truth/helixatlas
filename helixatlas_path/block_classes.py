"""Rank denoised path classes with physical-fragment block evidence."""

from __future__ import annotations

import hashlib
import math


def _sequence_hash(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def rank_block_aware_classes(
    block_rows: list[dict],
    denoised: dict,
    *,
    likelihood_ratio_floor: float = 0.05,
) -> dict:
    """Return a likelihood-equivalent top set over existing denoised classes.

    Each class receives the maximum fragment-block net gain among its observed
    raw members.  Using a maximum prevents beam multiplicity from becoming
    evidence.  Classes within the fixed likelihood-ratio floor of the leader are
    retained as one honest top evidence set.
    """
    if not 0 < likelihood_ratio_floor <= 1:
        raise ValueError("likelihood_ratio_floor must be in (0, 1]")
    if not denoised.get("classes"):
        return {
            "status": "non_identifiable",
            "reason": "empty_denoised_classes",
            "classes": [],
            "top_evidence_set": None,
            "reference_candidate_count": 0,
        }
    evidence = {
        _sequence_hash(row["sequence"]): row
        for row in block_rows
        if math.isfinite(row.get("net_gain", -math.inf))
    }
    classes = []
    for old_class in denoised["classes"]:
        members = []
        for member in old_class["members"]:
            sequence_hash = member["raw_sequence_sha256"]
            row = evidence.get(sequence_hash)
            if row is None:
                continue
            members.append({
                "sequence": member["raw_sequence"],
                "sequence_sha256": sequence_hash,
                "block_net_gain": row["net_gain"],
                "block_eligible": row.get("eligible", False),
                "supporting_fragments": row.get("supporting_fragments", 0),
                "maximum_fragment_events": row.get("maximum_fragment_events", 0),
            })
        if not members:
            continue
        representative = max(
            members,
            key=lambda row: (row["block_net_gain"], row["sequence_sha256"]),
        )
        classes.append({
            "class_id": old_class["class_id"],
            "old_denoised_rank": old_class["rank"],
            "old_denoised_representative_sha256": old_class["representative_sequence_sha256"],
            "member_count": len(members),
            "member_sequence_sha256": sorted(row["sequence_sha256"] for row in members),
            "class_block_score": representative["block_net_gain"],
            "representative_sequence": representative["sequence"],
            "representative_sequence_sha256": representative["sequence_sha256"],
            "representative_is_block_eligible": representative["block_eligible"],
            "members": members,
        })
    if not classes:
        return {
            "status": "non_identifiable",
            "reason": "no_block_scored_class_members",
            "classes": [],
            "top_evidence_set": None,
            "reference_candidate_count": 0,
        }
    classes.sort(
        key=lambda row: (row["class_block_score"], row["class_id"]),
        reverse=True,
    )
    top_score = classes[0]["class_block_score"]
    minimum_score = top_score + math.log(likelihood_ratio_floor)
    selected = [row for row in classes if row["class_block_score"] >= minimum_score]
    selected_ids = {row["class_id"] for row in selected}
    for rank, row in enumerate(classes, 1):
        row["rank"] = rank
        row["relative_log_evidence"] = row["class_block_score"] - top_score
        row["in_top_evidence_set"] = row["class_id"] in selected_ids
    member_hashes = sorted({
        sequence_hash
        for row in selected
        for sequence_hash in row["member_sequence_sha256"]
    })
    representative = classes[0]
    status = "resolved" if len(selected) == 1 and len(member_hashes) == 1 else "multi_explanation"
    return {
        "status": status,
        "reason": None,
        "likelihood_ratio_floor": likelihood_ratio_floor,
        "maximum_log_evidence_gap": -math.log(likelihood_ratio_floor),
        "class_score_aggregation": "maximum_member_block_net_gain",
        "class_count": len(classes),
        "top_evidence_set": {
            "class_count": len(selected),
            "class_ids": sorted(selected_ids),
            "member_count": len(member_hashes),
            "member_sequence_sha256": member_hashes,
            "representative_sequence": representative["representative_sequence"],
            "representative_sequence_sha256": representative["representative_sequence_sha256"],
            "top_class_block_score": top_score,
            "minimum_included_class_score": minimum_score,
        },
        "classes": classes,
        "reference_candidate_count": 0,
    }
