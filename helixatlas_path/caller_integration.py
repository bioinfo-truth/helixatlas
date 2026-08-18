"""Conservative integration of alternate presence and path identity evidence."""

from __future__ import annotations


_AMBIGUOUS_PRESENCE = {
    "molecule_or_cycle_ambiguous",
    "search_incomplete_ambiguous",
}
_H0_PRESENCE = {
    "h0_sufficient",
    "no_linked_event_evidence",
    "no_replicated_event_evidence",
}


def integrate_presence_and_identity(presence: dict, identity: dict) -> dict:
    """Emit identity only after the independent artifact-aware H1 gate passes."""
    presence_status = presence.get("status", "non_identifiable")
    identity_status = identity.get("status", "linkage_insufficient_abstention")
    output = {
        "presence_status": presence_status,
        "structural_identity_status": identity_status,
        "presence_passed": presence_status == "h1_added",
        "h1_emitted": False,
        "unique_identity_emitted": False,
        "unique_identity_set_emitted": False,
        "call_status": "insufficient_evidence",
        "reason": "presence_or_identity_evidence_is_incomplete",
        "uncertainty_type": "none",
        "reported_sequence_sha256": None,
        "reported_member_sequence_sha256": [],
        "reported_identity_sets_capped": [],
        "class_id": None,
        "variable_intervals": [],
        "invariant_base_fraction": None,
        "reference_candidate_count": (
            presence.get("reference_candidate_count", 0)
            + identity.get("reference_candidate_count", 0)
        ),
        "truth_or_reference_used": False,
    }
    if presence_status != "h1_added":
        if presence_status in _AMBIGUOUS_PRESENCE:
            output.update({
                "call_status": "presence_ambiguous",
                "reason": "artifact_aware_presence_is_ambiguous",
                "uncertainty_type": "presence",
            })
        elif presence_status in _H0_PRESENCE:
            output.update({
                "call_status": "h0_no_supported_alternate",
                "reason": "artifact_aware_presence_did_not_support_h1",
            })
        return output

    output["h1_emitted"] = True
    if identity_status == "depth_band_unique" and identity.get(
        "selected_sequence_sha256"
    ):
        selected = identity["selected_sequence_sha256"]
        output.update({
            "call_status": "h1_unique_path",
            "reason": "presence_passed_and_one_identity_is_supported",
            "uncertainty_type": "unique",
            "unique_identity_emitted": True,
            "reported_sequence_sha256": selected,
            "reported_member_sequence_sha256": [selected],
            "class_id": identity.get("class_id"),
            "variable_intervals": identity.get("variable_intervals", []),
            "invariant_base_fraction": identity.get("invariant_base_fraction"),
        })
    elif identity_status == "repeat_equivalence_class" and identity.get(
        "member_sequence_sha256"
    ):
        output.update({
            "call_status": "h1_repeat_equivalence",
            "reason": "presence_passed_but_repeat_copy_or_order_is_not_identifiable",
            "uncertainty_type": "repeat_equivalence",
            "reported_member_sequence_sha256": identity["member_sequence_sha256"],
            "class_id": identity.get("class_id"),
            "variable_intervals": identity.get("variable_intervals", []),
            "invariant_base_fraction": identity.get("invariant_base_fraction"),
        })
    elif identity_status == "fragment_error_equivalence" and identity.get(
        "member_sequence_sha256"
    ):
        output.update({
            "call_status": "h1_fragment_error_equivalence",
            "reason": "presence_passed_but_unique_identity_depends_on_one_fragment",
            "uncertainty_type": "fragment_error_equivalence",
            "reported_member_sequence_sha256": identity["member_sequence_sha256"],
            "class_id": identity.get("class_id"),
            "variable_intervals": identity.get("variable_intervals", []),
            "invariant_base_fraction": identity.get("invariant_base_fraction"),
        })
    elif identity_status == "depth_band_path_set_unique" and identity.get(
        "selected_identity_set"
    ):
        selected_set = identity["selected_identity_set"]
        output.update({
            "call_status": "h1_unique_path_set",
            "reason": "presence_passed_and_one_strain_combination_is_supported",
            "uncertainty_type": "unique_path_set",
            "unique_identity_set_emitted": True,
            "reported_member_sequence_sha256": selected_set,
            "reported_identity_sets_capped": [selected_set],
            "class_id": identity.get("class_id"),
        })
    elif identity_status == "fragment_error_path_set_equivalence" and identity.get(
        "optimal_identity_sets_capped"
    ):
        identity_sets = identity["optimal_identity_sets_capped"]
        output.update({
            "call_status": "h1_fragment_error_path_set_equivalence",
            "reason": "presence_passed_but_no_strain_combination_is_stable_to_one_fragment",
            "uncertainty_type": "fragment_error_path_set_equivalence",
            "reported_member_sequence_sha256": sorted({
                digest for identity_set in identity_sets for digest in identity_set
            }),
            "reported_identity_sets_capped": identity_sets,
            "class_id": identity.get("class_id"),
        })
    elif identity_status == "path_set_equivalence" and identity.get(
        "optimal_identity_sets_capped"
    ):
        identity_sets = identity["optimal_identity_sets_capped"]
        output.update({
            "call_status": "h1_path_set_equivalence",
            "reason": "presence_passed_but_multiple_paths_are_required",
            "uncertainty_type": "path_set_equivalence",
            "reported_member_sequence_sha256": sorted({
                digest for member_set in identity_sets for digest in member_set
            }),
            "reported_identity_sets_capped": identity_sets,
            "class_id": identity.get("class_id"),
        })
    else:
        output.update({
            "call_status": "h1_identity_ambiguous",
            "reason": "presence_passed_but_identity_is_not_reportable",
            "uncertainty_type": "identity",
        })
    return output
