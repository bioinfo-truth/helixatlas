"""Certify the V21f5f PathLanguage constraint-plugin kernel."""

from __future__ import annotations

import json
from pathlib import Path

from helixatlas_path import (
    BaseConstraintPlugin,
    FragmentIntervalConstraint,
    LongReadConstraintPlugin,
    OrderedPathletConstraint,
    PairedPathletConstraintPlugin,
    PathLanguage,
    ReferencePathPlugin,
    SoftEvidencePlugin,
    apply_constraint_plugins,
    certify_plugin_order_invariance,
    integrate_presence_and_identity,
    plugins_from_conditional_class,
)
from kmer_sphere_v21f4n_repeat_generalization import PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f5d_conditional_path_classes as d


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/90"
RESULT = Path("results/kmer_sphere_v21f5f_path_language_plugins.json")


def _synthetic_audit() -> dict:
    initial = PathLanguage.unconstrained(8)
    allowed = ("A", "C", "GT", "ACGT", "A", "C", "G", "T")
    base = BaseConstraintPlugin("synthetic:bases", allowed)
    paired = PairedPathletConstraintPlugin(
        "synthetic:paired",
        (OrderedPathletConstraint(
            "synthetic:pathlet", "fragment:1", 1, "CGTA", hard_bases=False
        ),),
        (FragmentIntervalConstraint(
            "synthetic:fragment", "fragment:1", -10, 4, 2, 4, 0.5
        ),),
    )
    soft = SoftEvidencePlugin(
        "synthetic:quality", "phred_likelihood", 2.0, "payload"
    )
    certificate = certify_plugin_order_invariance(initial, (base, paired, soft))
    once, _ = apply_constraint_plugins(initial, (base, paired, soft))
    twice, repeat_results = apply_constraint_plugins(once, (base, paired, soft))

    first = BaseConstraintPlugin(
        "conflict:first", ("A", *(["ACGT"] * 7))
    )
    second = BaseConstraintPlugin(
        "conflict:second", ("C", *(["ACGT"] * 7))
    )
    conflict, _ = apply_constraint_plugins(initial, (first, second))
    conflict_call = integrate_presence_and_identity(
        {"status": "h1_added"},
        {"status": "linkage_insufficient_abstention"},
        conflict.to_conditional_identity(),
    )
    content_drift_rejected = False
    try:
        apply_constraint_plugins(
            once,
            (BaseConstraintPlugin(
                "synthetic:bases",
                ("C", "C", "GT", "ACGT", "A", "C", "G", "T"),
            ),),
        )
    except ValueError:
        content_drift_rejected = True

    open_reference = ReferencePathPlugin(
        "reference:open", ("ACGTACGT",), mode="open_world"
    )
    open_language, _ = apply_constraint_plugins(initial, (open_reference,))
    closed_reference = ReferencePathPlugin(
        "reference:closed", ("ACGTACGT", "ACGTTCGT"), mode="closed_world"
    )
    position = BaseConstraintPlugin(
        "reference:position4",
        ("ACGT", "ACGT", "ACGT", "ACGT", "A", "ACGT", "ACGT", "ACGT"),
    )
    closed_language, _ = apply_constraint_plugins(
        initial, (closed_reference, position)
    )
    compatible_long = LongReadConstraintPlugin(
        "long:compatible", "read:compatible", 0, "ACGTACGT"
    )
    converged, _ = apply_constraint_plugins(
        initial,
        (
            ReferencePathPlugin(
                "long:reference", ("ACGTACGT",), mode="closed_world"
            ),
            compatible_long,
        ),
    )
    incompatible_long = LongReadConstraintPlugin(
        "long:incompatible", "read:incompatible", 0, "TCGTACGT"
    )
    long_conflict, _ = apply_constraint_plugins(
        initial,
        (
            ReferencePathPlugin(
                "long:reference", ("ACGTACGT",), mode="closed_world"
            ),
            incompatible_long,
        ),
    )
    return {
        "order_certificate": certificate,
        "idempotent_membership": once.membership_sha256 == twice.membership_sha256,
        "idempotent_state": once.state_sha256 == twice.state_sha256,
        "repeat_plugin_changes": sum(
            result.membership_changed or result.state_changed
            for result in repeat_results
        ),
        "conflict_empty": conflict.is_empty,
        "conflict_constraint_ids": list(conflict.conflict_constraint_ids),
        "conflict_call_status": conflict_call["call_status"],
        "constraint_id_content_drift_rejected": content_drift_rejected,
        "open_reference_membership_unchanged": (
            initial.membership_sha256 == open_language.membership_sha256
        ),
        "open_reference_state_changed": (
            initial.state_sha256 != open_language.state_sha256
        ),
        "closed_reference_exact_sequence": closed_language.exact_sequence,
        "long_read_exact_sequence": converged.exact_sequence,
        "long_read_reference_conflict": long_conflict.is_empty,
        "long_read_conflict_ids": list(long_conflict.conflict_constraint_ids),
    }


def _biological_replay() -> list[dict]:
    prior = json.loads(d.RESULT.read_text())
    prior_by_label = {
        row["label"]: row for row in prior["rows"]
        if row["sample_type"] == "two_strain"
    }
    rows = []
    for module, source, label, _, contract_path in d._select_cases():
        if source["sample_type"] != "two_strain":
            continue
        contract = json.loads(Path(contract_path).read_text())
        loci = q._load_loci(contract)
        local, motif_bases = loci[source["locus_id"]]
        _, alternate = module._materialize(source, local, motif_bases)
        truth = alternate[PATH_START:PATH_END]
        prior_row = prior_by_label[label]
        path_class = prior_row["classes"][0]
        initial = PathLanguage.unconstrained(
            path_class["path_length"],
            entrance_anchor_bases=20,
            exit_anchor_bases=20,
        )
        plugins = plugins_from_conditional_class(path_class, f"{label}:replay")
        certificate = certify_plugin_order_invariance(initial, plugins)
        language, results = apply_constraint_plugins(initial, plugins)
        repeated, repeated_results = apply_constraint_plugins(language, plugins)
        identity = language.to_conditional_identity()
        call = integrate_presence_and_identity(
            {"status": "h1_added", "reference_candidate_count": 0},
            {
                "status": "linkage_insufficient_abstention",
                "reference_candidate_count": 0,
            },
            identity,
        )
        replay_class = identity["classes"][0]
        rows.append({
            "label": label,
            "cell_id": source["cell_id"],
            "plugin_ids": [plugin.plugin_id for plugin in plugins],
            "plugin_results": [result.__dict__ for result in results],
            "order_count": certificate["order_count"],
            "membership_order_invariant": certificate[
                "membership_order_invariant"
            ],
            "state_order_invariant": certificate["state_order_invariant"],
            "membership_sha256": language.membership_sha256,
            "state_sha256": language.state_sha256,
            "status": language.status,
            "truth_compatible": language.accepts(truth),
            "exact_truth": language.exact_sequence == truth,
            "idempotent_membership": (
                language.membership_sha256 == repeated.membership_sha256
            ),
            "idempotent_state": language.state_sha256 == repeated.state_sha256,
            "repeat_plugin_changes": sum(
                result.membership_changed or result.state_changed
                for result in repeated_results
            ),
            "allowed_bases_preserved": (
                replay_class["allowed_bases"] == path_class["allowed_bases"]
            ),
            "fixed_internal_positions": replay_class[
                "fixed_internal_position_count"
            ],
            "prior_fixed_internal_positions": path_class[
                "fixed_internal_position_count"
            ],
            "conditional_identity_status": identity["status"],
            "call_status": call["call_status"],
            "identity_object_type": call["identity_object"]["type"],
            "reference_candidate_count": (
                language.reference_candidate_count
                + identity["reference_candidate_count"]
                + call["reference_candidate_count"]
            ),
        })
    return rows


def _payload(*, deterministic_check: bool = True) -> dict:
    synthetic = _synthetic_audit()
    biological = _biological_replay()
    by_label = {row["label"]: row for row in biological}
    wide = by_label["wide_positive"]
    overlap = by_label["overlap_positive"]
    checks = {
        "synthetic_membership_order_invariant": synthetic[
            "order_certificate"
        ]["membership_order_invariant"],
        "synthetic_state_order_invariant": synthetic[
            "order_certificate"
        ]["state_order_invariant"],
        "plugin_idempotent": (
            synthetic["idempotent_membership"]
            and synthetic["idempotent_state"]
            and synthetic["repeat_plugin_changes"] == 0
        ),
        "hard_conflict_explicit": (
            synthetic["conflict_empty"]
            and set(synthetic["conflict_constraint_ids"])
            == {"conflict:first", "conflict:second"}
            and synthetic["conflict_call_status"] == "h1_identity_ambiguous"
        ),
        "constraint_id_content_stable": synthetic[
            "constraint_id_content_drift_rejected"
        ],
        "open_reference_does_not_filter": (
            synthetic["open_reference_membership_unchanged"]
            and synthetic["open_reference_state_changed"]
        ),
        "closed_reference_intersects": (
            synthetic["closed_reference_exact_sequence"] == "ACGTACGT"
        ),
        "long_read_converges_and_conflicts_safely": (
            synthetic["long_read_exact_sequence"] == "ACGTACGT"
            and synthetic["long_read_reference_conflict"]
            and {"long:incompatible", "long:reference"}.issubset(
                synthetic["long_read_conflict_ids"]
            )
        ),
        "biological_order_invariant": all(
            row["membership_order_invariant"] and row["state_order_invariant"]
            for row in biological
        ),
        "biological_idempotent": all(
            row["idempotent_membership"]
            and row["idempotent_state"]
            and row["repeat_plugin_changes"] == 0
            for row in biological
        ),
        "biological_allowed_bases_preserved": all(
            row["allowed_bases_preserved"] for row in biological
        ),
        "wide_truth_compatible_conditional": (
            wide["status"] == "conditional"
            and wide["truth_compatible"]
            and wide["call_status"] == "h1_conditional_path"
            and wide["identity_object_type"] == "conditional_path"
        ),
        "overlap_exact_truth": (
            overlap["status"] == "exact"
            and overlap["exact_truth"]
            and overlap["call_status"] == "h1_unique_path"
            and overlap["identity_object_type"] == "exact_path"
        ),
        "zero_biological_reference_candidates": sum(
            row["reference_candidate_count"] for row in biological
        ) == 0,
    }
    payload = {
        "experiment": "v21f5f_path_language_constraint_plugin_kernel",
        "issue": ISSUE,
        "scope": "behavior_preserving_architecture_and_extension_contract",
        "checks": checks,
        "synthetic_audit": synthetic,
        "biological_rows": biological,
        "summary": {
            "synthetic_plugin_orders": synthetic["order_certificate"]["order_count"],
            "biological_units": len(biological),
            "biological_plugin_orders": sum(
                row["order_count"] for row in biological
            ),
            "biological_truth_compatible": sum(
                row["truth_compatible"] for row in biological
            ),
            "biological_exact_truth": sum(
                row["exact_truth"] for row in biological
            ),
            "biological_reference_candidate_count": sum(
                row["reference_candidate_count"] for row in biological
            ),
        },
        "v21g_authorized": False,
        "reserved_heldout_opened": False,
    }
    if deterministic_check:
        replay = _payload(deterministic_check=False)
        payload["checks"]["deterministic"] = (
            payload["synthetic_audit"] == replay["synthetic_audit"]
            and payload["biological_rows"] == replay["biological_rows"]
        )
    payload["passed"] = all(payload["checks"].values())
    return payload


def run() -> dict:
    payload = _payload()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    print(json.dumps(run()["summary"], indent=2, sort_keys=True))
