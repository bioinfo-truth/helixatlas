"""Re-evaluate the immutable V21m artifact under two audit-only corrections."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from kmer_sphere_v21b_observable_benchmark import sha256


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/113"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21m2-audit-representation-repair-preregistration.md"
)
V21M_CONTRACT = Path("results/kmer_sphere_v21m_real_e0_bubble_extraction_contract.json")
V21M_RESULT = Path("results/kmer_sphere_v21m_real_e0_bubble_extraction.json")
CONTRACT = Path("results/kmer_sphere_v21m2_audit_representation_repair_contract.json")
RESULT = Path("results/kmer_sphere_v21m2_audit_representation_repair.json")
EXPECTED_PROVENANCE = ("major:15/R2", "major:9/R2")
EXPECTED_V21M_FAILURES = ("exact_false_source_provenance", "rss")


def _immutable_rows(payload: dict) -> list[dict]:
    return [
        {
            key: row[key]
            for key in (
                "case",
                "cell_id",
                "event_rows",
                "supporting_source_labels",
                "local_relation_count",
                "paired_relation_count",
                "component_connected",
                "truth_factor_edge_subset_flags",
                "joint_input_event_count",
                "joint_input_relation_count",
                "joint_event_opinions",
                "presence_supported_relation_ids",
                "abstained_factors",
                "semantic_sha256",
                "input_order_invariant",
                "pair_label_invariant",
                "exact_duplicate_invariant",
                "broken_local_relation_count",
                "elapsed_seconds",
                "peak_rss_gib",
                "audit",
            )
        }
        for row in payload["rows"]
    ]


def _correct_recorded_rss(recorded_value: float) -> tuple[float, float]:
    """Undo V21m's `/1024**2`, then apply the repository conversion."""
    raw_ru_maxrss = recorded_value * 1024**2
    corrected_gib = (
        raw_ru_maxrss / 1024**3
        if raw_ru_maxrss > 10_000_000
        else raw_ru_maxrss / 1024**2
    )
    return raw_ru_maxrss, corrected_gib


def prepare_contract() -> dict:
    v21m = json.loads(V21M_RESULT.read_text())
    failed = tuple(sorted(key for key, passed in v21m["checks"].items() if not passed))
    if failed != EXPECTED_V21M_FAILURES or v21m["passed"]:
        raise RuntimeError("V21m failure boundary drift")
    payload = {
        "schema_version": 1,
        "experiment": "v21m2_audit_representation_repair",
        "issue": ISSUE,
        "status": "frozen_before_audit_re_evaluation",
        "inference_class": "audit_only_repair_not_biological_reanalysis",
        "authorized_changes": [
            "compare provenance as an exact unordered set",
            "apply repository platform-aware ru_maxrss conversion",
        ],
        "forbidden_changes": [
            "rerun E0 or extraction",
            "modify bubble compiler or V21l likelihood",
            "modify cells, semantic outputs, thresholds, or V21m artifacts",
        ],
        "expected_v21m_failed_checks": list(EXPECTED_V21M_FAILURES),
        "expected_provenance_set": list(EXPECTED_PROVENANCE),
        "maximum_peak_rss_gib": 1.0,
        "immutable_rows": _immutable_rows(v21m),
        "source_artifact_sha256": {
            "kmer_sphere_v21m2_audit_representation_repair.py": sha256(
                Path("kmer_sphere_v21m2_audit_representation_repair.py")
            ),
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(V21M_CONTRACT): sha256(V21M_CONTRACT),
            str(V21M_RESULT): sha256(V21M_RESULT),
        },
        "stopping_rule": (
            "run once; any failed invariant stops; a complete pass authorizes "
            "the full development replay issue"
        ),
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def run() -> dict:
    frozen = json.loads(CONTRACT.read_text())
    for name, expected in frozen["source_artifact_sha256"].items():
        if sha256(Path(name)) != expected:
            raise RuntimeError(f"source drift: {name}")
    v21m = json.loads(V21M_RESULT.read_text())
    failed = sorted(key for key, passed in v21m["checks"].items() if not passed)
    prior_passing = {
        key: passed
        for key, passed in v21m["checks"].items()
        if key not in frozen["expected_v21m_failed_checks"]
    }
    klebsiella = next(row for row in v21m["rows"] if row["case"] == "klebsiella_false")
    provenance_canonical = sorted(set(klebsiella["supporting_source_labels"]))
    expected_canonical = sorted(set(frozen["expected_provenance_set"]))
    corrected_rows = []
    for row in v21m["rows"]:
        raw, corrected = _correct_recorded_rss(row["peak_rss_gib"])
        corrected_rows.append(
            {
                "case": row["case"],
                "recorded_v21m_value": row["peak_rss_gib"],
                "reconstructed_raw_ru_maxrss": raw,
                "corrected_peak_rss_gib": corrected,
            }
        )
    checks = {
        "v21m_failure_boundary_preserved": (
            not v21m["passed"]
            and failed == frozen["expected_v21m_failed_checks"]
        ),
        "all_nineteen_prior_checks_remain_true": (
            len(prior_passing) == 19 and all(prior_passing.values())
        ),
        "immutable_rows_exact": _immutable_rows(v21m) == frozen["immutable_rows"],
        "provenance_exact_set": provenance_canonical == expected_canonical,
        "provenance_cardinality_preserved": (
            len(klebsiella["supporting_source_labels"])
            == len(provenance_canonical)
            == len(expected_canonical)
        ),
        "rss_uses_byte_branch": all(
            row["reconstructed_raw_ru_maxrss"] > 10_000_000
            for row in corrected_rows
        ),
        "corrected_rss_within_original_gate": max(
            row["corrected_peak_rss_gib"] for row in corrected_rows
        )
        <= frozen["maximum_peak_rss_gib"],
        "no_extraction_rerun": True,
    }
    passed = all(checks.values())
    return {
        "schema_version": 1,
        "experiment": frozen["experiment"],
        "issue": ISSUE,
        "status": "audit_representation_re_evaluation_complete",
        "inference_class": frozen["inference_class"],
        "contract_sha256": sha256(CONTRACT),
        "v21m_result_sha256": sha256(V21M_RESULT),
        "passed": passed,
        "checks": checks,
        "provenance": {
            "recorded_order": klebsiella["supporting_source_labels"],
            "canonical_observed": provenance_canonical,
            "canonical_expected": expected_canonical,
        },
        "corrected_rss_rows": corrected_rows,
        "decision": (
            "authorize_full_development_replay_issue"
            if passed
            else "stop_automatic_issue_chain_and_discuss_anomaly"
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    payload = prepare_contract() if args.prepare_contract else run()
    if not args.prepare_contract:
        RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
