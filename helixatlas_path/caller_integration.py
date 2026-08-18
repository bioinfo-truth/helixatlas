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


def _identity_object(**updates) -> dict:
    row = {
        "schema_version": 1,
        "type": "none",
        "status": "not_reported",
        "source": "none",
        "class_id": None,
        "exact_sequence_sha256": None,
        "member_sequence_sha256": [],
        "identity_sets": [],
        "language_sha256": None,
        "path_length": None,
        "fixed_segments": [],
        "ambiguous_intervals": [],
        "unresolved_intervals": [],
        "fixed_position_count": None,
        "fixed_internal_position_count": None,
        "compatible_fragment_count": None,
        "conditional_classes": [],
    }
    row.update(updates)
    return row


def _conditional_summary(path_class: dict) -> dict:
    return {
        "status": path_class.get("status"),
        "class_id": path_class.get("language_sha256"),
        "language_sha256": path_class.get("language_sha256"),
        "path_length": path_class.get("path_length"),
        "exact_sequence_sha256": path_class.get("exact_sequence_sha256"),
        "fixed_segments": path_class.get("fixed_segments", []),
        "ambiguous_intervals": path_class.get("ambiguous_intervals", []),
        "unresolved_intervals": path_class.get("unresolved_intervals", []),
        "fixed_position_count": path_class.get("fixed_position_count"),
        "fixed_internal_position_count": path_class.get(
            "fixed_internal_position_count"
        ),
        "compatible_fragment_count": path_class.get("compatible_fragment_count"),
    }


def _integrate_conditional_identity(output: dict, identity: dict, conditional: dict) -> bool:
    """Populate a caller output when a conditional identity contract is supplied."""
    status = conditional.get("status", "h1_geometry_unresolved")
    classes = conditional.get("classes", [])
    summaries = [_conditional_summary(row) for row in classes]
    if status == "exact_identity" and len(classes) == 1:
        path_class = classes[0]
        digest = path_class.get("exact_sequence_sha256")
        if path_class.get("status") != "exact" or not digest:
            status = "h1_geometry_unresolved"
        else:
            structural_members = set(identity.get("member_sequence_sha256", []))
            selected = identity.get("selected_sequence_sha256")
            if selected:
                structural_members.add(selected)
            if structural_members and digest not in structural_members:
                output.update({
                    "call_status": "h1_identity_conflict",
                    "reason": "exact_conditional_path_conflicts_with_structural_identity",
                    "uncertainty_type": "identity_conflict",
                    "identity_object": _identity_object(
                        type="identity_conflict",
                        status="unresolved",
                        source="structural_and_paired_fragment",
                        member_sequence_sha256=sorted(structural_members | {digest}),
                        conditional_classes=summaries,
                    ),
                })
                return True
            summary = summaries[0]
            output.update({
                "call_status": "h1_unique_path",
                "reason": "paired_fragment_language_converged_to_one_sequence",
                "uncertainty_type": "unique",
                "unique_identity_emitted": True,
                "reported_sequence_sha256": digest,
                "reported_member_sequence_sha256": [digest],
                "class_id": summary["class_id"],
                "identity_object": _identity_object(
                    type="exact_path",
                    status="resolved",
                    source="paired_fragment_conditional",
                    class_id=summary["class_id"],
                    exact_sequence_sha256=digest,
                    member_sequence_sha256=[digest],
                    language_sha256=summary["language_sha256"],
                    path_length=summary["path_length"],
                    fixed_segments=summary["fixed_segments"],
                    fixed_position_count=summary["fixed_position_count"],
                    fixed_internal_position_count=summary[
                        "fixed_internal_position_count"
                    ],
                    compatible_fragment_count=summary["compatible_fragment_count"],
                    conditional_classes=summaries,
                ),
            })
            return True
    if status == "conditional_identity" and classes:
        first = summaries[0]
        one_class = len(summaries) == 1
        output.update({
            "call_status": "h1_conditional_path",
            "reason": "paired_fragment_language_retains_unresolved_intervals",
            "uncertainty_type": "conditional_path",
            "class_id": first["class_id"] if one_class else None,
            "variable_intervals": (
                sorted(
                    [*first["ambiguous_intervals"], *first["unresolved_intervals"]],
                    key=lambda interval: (interval[0], interval[1]),
                )
                if one_class else []
            ),
            "identity_object": _identity_object(
                type="conditional_path",
                status="unresolved",
                source="paired_fragment_conditional",
                class_id=first["class_id"] if one_class else None,
                language_sha256=first["language_sha256"] if one_class else None,
                path_length=first["path_length"] if one_class else None,
                fixed_segments=first["fixed_segments"] if one_class else [],
                ambiguous_intervals=(
                    first["ambiguous_intervals"] if one_class else []
                ),
                unresolved_intervals=(
                    first["unresolved_intervals"] if one_class else []
                ),
                fixed_position_count=(
                    first["fixed_position_count"] if one_class else None
                ),
                fixed_internal_position_count=(
                    first["fixed_internal_position_count"] if one_class else None
                ),
                compatible_fragment_count=(
                    first["compatible_fragment_count"] if one_class else None
                ),
                conditional_classes=summaries,
            ),
        })
        return True
    output.update({
        "call_status": "h1_identity_ambiguous",
        "reason": "conditional_path_geometry_did_not_yield_a_reportable_language",
        "uncertainty_type": "identity",
        "identity_object": _identity_object(
            type="abstention",
            status="unresolved",
            source="paired_fragment_conditional",
            conditional_classes=summaries,
        ),
    })
    return True


def integrate_presence_and_identity(
    presence: dict,
    identity: dict,
    conditional_identity: dict | None = None,
) -> dict:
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
        "identity_object": _identity_object(),
        "reference_candidate_count": (
            presence.get("reference_candidate_count", 0)
            + identity.get("reference_candidate_count", 0)
            + (
                conditional_identity.get("reference_candidate_count", 0)
                if conditional_identity is not None else 0
            )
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
    if conditional_identity is not None:
        _integrate_conditional_identity(output, identity, conditional_identity)
        return output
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
            "identity_object": _identity_object(
                type="exact_path",
                status="resolved",
                source="structural_identity",
                class_id=identity.get("class_id"),
                exact_sequence_sha256=selected,
                member_sequence_sha256=[selected],
            ),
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
            "identity_object": _identity_object(
                type="enumerated_equivalence",
                status="unresolved",
                source="structural_identity",
                class_id=identity.get("class_id"),
                member_sequence_sha256=identity["member_sequence_sha256"],
                ambiguous_intervals=identity.get("variable_intervals", []),
            ),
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
            "identity_object": _identity_object(
                type="enumerated_equivalence",
                status="unresolved",
                source="fragment_error_hypothesis",
                class_id=identity.get("class_id"),
                member_sequence_sha256=identity["member_sequence_sha256"],
                ambiguous_intervals=identity.get("variable_intervals", []),
            ),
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
            "identity_object": _identity_object(
                type="path_set",
                status="resolved",
                source="structural_identity",
                class_id=identity.get("class_id"),
                member_sequence_sha256=selected_set,
                identity_sets=[selected_set],
            ),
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
            "identity_object": _identity_object(
                type="path_set",
                status="unresolved",
                source="fragment_error_hypothesis",
                class_id=identity.get("class_id"),
                member_sequence_sha256=sorted({
                    digest for identity_set in identity_sets for digest in identity_set
                }),
                identity_sets=identity_sets,
            ),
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
            "identity_object": _identity_object(
                type="path_set",
                status="unresolved",
                source="structural_identity",
                class_id=identity.get("class_id"),
                member_sequence_sha256=sorted({
                    digest for member_set in identity_sets for digest in member_set
                }),
                identity_sets=identity_sets,
            ),
        })
    else:
        output.update({
            "call_status": "h1_identity_ambiguous",
            "reason": "presence_passed_but_identity_is_not_reportable",
            "uncertainty_type": "identity",
            "identity_object": _identity_object(
                type="abstention",
                status="unresolved",
                source="structural_identity",
            ),
        })
    return output
