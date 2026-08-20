"""Freeze and run the V21s local-merger oracle shadow semantics audit."""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

from helixatlas_path import (
    BoundarySignature,
    LocalEquivalenceComponent,
    LocalEvidenceOpinion,
    LocalInconsistencyEvent,
    LocalPathAlternative,
    merge_local_equivalence_opinions,
)


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/119"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21s-local-equivalence-merger-preregistration.md"
)
CONTRACT = Path("results/kmer_sphere_v21s_local_equivalence_merger_contract.json")
RESULT = Path("results/kmer_sphere_v21s_local_equivalence_merger.json")
V21Q = Path("results/kmer_sphere_v21q_genome_disjoint_qualification.json")
V21R = Path("results/kmer_sphere_v21r_matched_seed_e0_observability.json")
IMPLEMENTATION = Path("helixatlas_path/local_equivalence_merger.py")
TESTS = Path("tests/test_local_equivalence_merger.py")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare_contract() -> dict:
    payload = {
        "schema_version": 1,
        "experiment": "v21s_local_equivalence_merger_oracle",
        "issue": ISSUE,
        "status": "frozen_before_real_artifact_shadow_audit",
        "inference_class": (
            "revealed_development_architecture_audit_not_biological_qualification"
        ),
        "scope": {
            "production_caller_changed": False,
            "biological_recovery_claimed": False,
            "candidate_discovery_from_raw_reads_evaluated": False,
            "derived_artifact_semantics_only": True,
        },
        "oracle_contract": {
            "biological_hard_thresholds": 0,
            "global_cartesian_product": False,
            "rank_pruning": False,
            "noninformative_plugin_semantics": "neutral_or_unresolved_passthrough",
            "candidate_elimination_semantics": "explicit_logical_conflict_only",
            "calculation_scope": "evidence_connected_local_factor_component",
        },
        "synthetic_software_checks": [
            "singleton_alternate_retained",
            "overlapping_reads_form_local_component",
            "repeat_coordinates_remain_weighted",
            "paired_relation_is_sparse_and_neutral_when_absent",
            "error_to_minor_strain_state_transition_is_continuous",
            "unexplained_residual_can_refine_local_path_class",
            "opinion_order_is_invariant",
            "physical_observation_channels_are_not_double_counted",
        ],
        "revealed_artifact_shadow_cases": {
            "v21r_upstream_information_loss": [
                "no_replicated_specific_factor",
                "missing_path_start_anchor",
                "incomplete_truth_edge_observation",
                "resolution_language_mismatch",
            ],
            "v21q_downstream_semantics": [
                "compatible_factor_with_fewer_than_two_pair_opinions",
                "extraction_abstention",
                "compound_passthrough",
            ],
        },
        "required_checks": [
            "source_artifacts_unchanged",
            "oracle_has_no_biological_hard_threshold",
            "no_global_cartesian_product_materialized",
            "neutral_pair_preserves_local_factor",
            "extraction_unresolved_preserves_local_factor",
            "compound_unresolved_preserves_ambiguity_without_auto_biological_label",
            "upstream_deleted_hypotheses_are_reported_not_claimed_recovered",
        ],
        "source_artifact_sha256": {
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(V21Q): sha256(V21Q),
            str(V21R): sha256(V21R),
            str(IMPLEMENTATION): sha256(IMPLEMENTATION),
            str(TESTS): sha256(TESTS),
        },
        "stopping_rule": (
            "run once; retain all shadow rows; do not tune weights, reinterpret "
            "biological recovery, or switch the production caller"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _opaque_component(cell_id: str) -> LocalEquivalenceComponent:
    return LocalEquivalenceComponent(
        component_id=cell_id,
        boundary=BoundarySignature(cell_id, 0, 2, "ENTRANCE", "EXIT"),
        alternatives=(
            LocalPathAlternative("baseline", ("ENTRANCE", "BASE", "EXIT")),
            LocalPathAlternative("local_factor", ("ENTRANCE", "FACTOR", "EXIT")),
        ),
    )


def _shadow_passthrough(cell_id: str, plugin: str, applicability: str) -> dict:
    component = _opaque_component(cell_id)
    opinion = LocalEvidenceOpinion(
        opinion_id=f"{cell_id}:{plugin}",
        plugin_id=plugin,
        applicability=applicability,
    )
    result = merge_local_equivalence_opinions((component,), opinions=(opinion,))
    posterior = result.component_posterior(cell_id)
    return {
        "cell_id": cell_id,
        "plugin": plugin,
        "applicability": applicability,
        "input_alternatives": ["baseline", "local_factor"],
        "output_alternatives": sorted(posterior),
        "local_factor_retained": "local_factor" in posterior,
        "local_factor_posterior_mass": posterior["local_factor"],
        "state_sha256": result.state_sha256,
        "audit": result.audit,
    }


def _compound_shadow(cell_id: str) -> dict:
    component = _opaque_component(cell_id)
    event = LocalInconsistencyEvent("compound-event", cell_id)
    opinion = LocalEvidenceOpinion(
        opinion_id=f"{cell_id}:compound",
        plugin_id="joint-denoise",
        applicability="unresolved",
    )
    result = merge_local_equivalence_opinions(
        (component,), (event,), (opinion,)
    )
    posterior = result.component_posterior(cell_id)
    state = result.event_posterior("compound-event")
    return {
        "cell_id": cell_id,
        "plugin": "joint-denoise",
        "applicability": "unresolved",
        "output_alternatives": sorted(posterior),
        "local_factor_retained": "local_factor" in posterior,
        "state_posterior": state,
        "biological_state_selected": False,
        "state_sha256": result.state_sha256,
        "audit": result.audit,
    }


def run(contract: dict) -> dict:
    q = json.loads(V21Q.read_text())
    r = json.loads(V21R.read_text())
    source_hashes = contract["source_artifact_sha256"]
    source_artifacts_unchanged = all(
        sha256(Path(path)) == digest for path, digest in source_hashes.items()
    )

    absence_counts = Counter(
        row["absence_reason"] for row in r["rows"] if row["absence_reason"]
    )
    upstream_rows = [
        {
            "cell_id": row["cell_id"],
            "absence_reason": row["absence_reason"],
            "truth_edge_observable_fraction": row["truth_edge_observable_fraction"],
            "replicated_specific_edge_count": row["replicated_specific_edge_count"],
            "disposition": "upstream_information_loss_not_recoverable_from_derived_artifact",
            "biological_recovery_claimed": False,
        }
        for row in r["rows"] if row["absence_reason"]
    ]

    low_pair = [
        row for row in q["rows"]
        if row["compatible_factor_count"] > 0 and row["pair_opinion_count"] < 2
    ]
    extraction = [
        row for row in q["rows"] if row["extraction_abstained_factor_count"] > 0
    ]
    compound = [
        row for row in q["rows"] if row["compound_passthrough_factor_count"] > 0
    ]
    pair_shadows = [
        _shadow_passthrough(row["cell_id"] + ":" + row["arm"], "paired-link", "neutral")
        for row in low_pair
    ]
    extraction_shadows = [
        _shadow_passthrough(row["cell_id"] + ":" + row["arm"], "extraction", "unresolved")
        for row in extraction
    ]
    compound_shadows = [
        _compound_shadow(row["cell_id"] + ":" + row["arm"]) for row in compound
    ]

    representative_audits = pair_shadows + extraction_shadows + compound_shadows
    checks = {
        "source_artifacts_unchanged": source_artifacts_unchanged,
        "oracle_has_no_biological_hard_threshold": all(
            not row["audit"]["biological_hard_thresholds_used"]
            for row in representative_audits
        ),
        "no_global_cartesian_product_materialized": all(
            not row["audit"]["global_cartesian_product_materialized"]
            for row in representative_audits
        ),
        "neutral_pair_preserves_local_factor": bool(pair_shadows) and all(
            row["local_factor_retained"] for row in pair_shadows
        ),
        "extraction_unresolved_preserves_local_factor": bool(extraction_shadows) and all(
            row["local_factor_retained"] for row in extraction_shadows
        ),
        "compound_unresolved_preserves_ambiguity_without_auto_biological_label": (
            bool(compound_shadows)
            and all(
                row["local_factor_retained"]
                and not row["biological_state_selected"]
                and len(row["state_posterior"]) == 6
                for row in compound_shadows
            )
        ),
        "upstream_deleted_hypotheses_are_reported_not_claimed_recovered": (
            bool(upstream_rows)
            and all(not row["biological_recovery_claimed"] for row in upstream_rows)
        ),
    }
    passed = all(checks.values())
    return {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "issue": ISSUE,
        "contract_sha256": sha256(CONTRACT),
        "status": "passed_architecture_oracle" if passed else "failed_architecture_oracle",
        "passed": passed,
        "inference_class": contract["inference_class"],
        "production_caller_changed": False,
        "biological_qualification_claimed": False,
        "checks": checks,
        "summary": {
            "synthetic_software_checks": len(contract["synthetic_software_checks"]),
            "v21r_upstream_information_loss_rows": len(upstream_rows),
            "v21r_absence_reason_counts": dict(sorted(absence_counts.items())),
            "v21q_compatible_factor_low_pair_rows": len(low_pair),
            "v21q_extraction_abstention_rows": len(extraction),
            "v21q_compound_passthrough_rows": len(compound),
            "v21q_compound_passthrough_factors": sum(
                row["compound_passthrough_factor_count"] for row in compound
            ),
            "v21q_biological_factor_count": sum(
                row["biological_factor_count"] for row in q["rows"]
            ),
            "shadow_local_factors_retained": sum(
                row["local_factor_retained"] for row in representative_audits
            ),
            "shadow_cases": len(representative_audits),
        },
        "upstream_information_loss_rows": upstream_rows,
        "paired_neutral_shadows": pair_shadows,
        "extraction_unresolved_shadows": extraction_shadows,
        "compound_unresolved_shadows": compound_shadows,
        "decision": (
            "retain the local merger oracle; next build a raw-read soft-factor "
            "adapter because already-deleted E0 hypotheses cannot be recovered "
            "by any downstream merger"
            if passed else
            "stop before plugin integration and inspect the failed architecture check"
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--run", action="store_true")
    args = parser.parse_args()
    if args.prepare_contract:
        prepare_contract()
    if args.run:
        contract = json.loads(CONTRACT.read_text())
        payload = run(contract)
        RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
        print(json.dumps(payload["summary"], indent=2, sort_keys=True))
    if not args.prepare_contract and not args.run:
        parser.error("select --prepare-contract and/or --run")


if __name__ == "__main__":
    main()
