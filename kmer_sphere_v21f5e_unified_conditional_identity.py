"""Run the V21f5e paired scaffold and caller-integration challenge."""

from __future__ import annotations

import copy
import hashlib
import json
from collections import Counter
from pathlib import Path

from helixatlas_path import (
    infer_conditional_path_classes,
    integrate_presence_and_identity,
    sequence_is_compatible,
)
from kmer_sphere_v21f4n_repeat_generalization import PATH_END, PATH_START
import kmer_sphere_v21f4q_fresh_validation as q
import kmer_sphere_v21f4v_adaptive_history_certificate as v
import kmer_sphere_v21f5d_conditional_path_classes as d


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/88"
RESULT = Path("results/kmer_sphere_v21f5e_unified_conditional_identity.json")
SCAFFOLD_CONDITIONS = ("original", "sparse", "block_swap", "internal_reverse")


def _change_base(base: str) -> str:
    return next(value for value in "ACGT" if value != base)


def _perturb_scaffold(sequence: str, condition: str) -> str:
    if condition == "original":
        return sequence
    values = list(sequence)
    if condition == "sparse":
        for position in range(25, len(values) - 20, 13):
            values[position] = _change_base(values[position])
    elif condition == "block_swap":
        values[30:60], values[100:130] = values[100:130], values[30:60]
    elif condition == "internal_reverse":
        values[20:140] = reversed(values[20:140])
    else:
        raise ValueError(f"unknown scaffold condition: {condition}")
    return "".join(values)


def _artifact_with_scaffold(artifact: dict, condition: str) -> dict:
    output = copy.deepcopy(artifact)
    for row in output.get("rows", []):
        if row.get("artifact_eligible"):
            row["sequence"] = _perturb_scaffold(row["sequence"], condition)
    return output


def _force_h1(artifact: dict) -> dict:
    output = copy.deepcopy(artifact)
    output["status"] = "h1_added"
    candidates = [
        row for row in output.get("rows", []) if row.get("fragment_evidence")
    ]
    for row in output.get("rows", []):
        row["artifact_eligible"] = False
    if candidates:
        selected = max(
            candidates,
            key=lambda row: (
                row.get("eligible", False),
                row.get("net_gain", float("-inf")),
                len(row.get("fragment_evidence", [])),
                row["sequence"],
            ),
        )
        selected["artifact_eligible"] = True
    return output


def _caller(conditional: dict, presence_status: str = "h1_added") -> dict:
    return integrate_presence_and_identity(
        {"status": presence_status, "reference_candidate_count": 0},
        {
            "status": "linkage_insufficient_abstention",
            "reference_candidate_count": 0,
        },
        conditional,
    )


def _positive_rows() -> list[dict]:
    rows = []
    for module, source, label, _, contract_path in d._select_cases():
        if source["sample_type"] != "two_strain":
            continue
        contract = json.loads(Path(contract_path).read_text())
        loci = q._load_loci(contract)
        local, motif_bases = loci[source["locus_id"]]
        pairs, alternate = module._materialize(source, local, motif_bases)
        truth = alternate[PATH_START:PATH_END]
        truth_hash = hashlib.sha256(truth.encode()).hexdigest()
        major, artifact = d._artifact_stage(pairs, local, source["insert_mean"])
        for condition in SCAFFOLD_CONDITIONS:
            challenged = _artifact_with_scaffold(artifact, condition)
            conditional = infer_conditional_path_classes(
                pairs,
                major,
                challenged,
                v._block_config(source["insert_mean"]),
                d.CONFIG,
            )
            call = _caller(conditional)
            compatible = [
                path_class for path_class in conditional.get("classes", [])
                if sequence_is_compatible(path_class, truth)
            ]
            wrong_exact = [
                path_class for path_class in conditional.get("classes", [])
                if path_class.get("status") == "exact"
                and path_class.get("exact_sequence_sha256") != truth_hash
            ]
            rows.append({
                "label": label,
                "cell_id": source["cell_id"],
                "scaffold_condition": condition,
                "conditional_status": conditional["status"],
                "class_count": len(conditional.get("classes", [])),
                "language_sha256": [
                    row["language_sha256"] for row in conditional.get("classes", [])
                ],
                "truth_compatible": bool(compatible),
                "exact_truth": any(
                    row.get("exact_sequence_sha256") == truth_hash
                    for row in conditional.get("classes", [])
                ),
                "wrong_exact_count": len(wrong_exact),
                "call_status": call["call_status"],
                "unique_identity_emitted": call["unique_identity_emitted"],
                "identity_object_type": call["identity_object"]["type"],
                "h0_suppressed": not _caller(
                    conditional, "h0_sufficient"
                )["unique_identity_emitted"],
                "reference_candidate_count": (
                    conditional.get("reference_candidate_count", 0)
                    + call["reference_candidate_count"]
                ),
            })
    return rows


def _control_rows() -> list[dict]:
    rows = []
    for module, source, label, _, contract_path in d._select_cases():
        if source["sample_type"] == "two_strain":
            continue
        contract = json.loads(Path(contract_path).read_text())
        loci = q._load_loci(contract)
        local, motif_bases = loci[source["locus_id"]]
        pairs, _ = module._materialize(source, local, motif_bases)
        major, artifact = d._artifact_stage(pairs, local, source["insert_mean"])
        if major:
            conditional = infer_conditional_path_classes(
                pairs,
                major,
                _force_h1(artifact),
                v._block_config(source["insert_mean"]),
                d.CONFIG,
            )
        else:
            conditional = {
                "status": "h1_geometry_unresolved",
                "classes": [],
                "reference_candidate_count": 0,
            }
        call = _caller(conditional)
        rows.append({
            "label": label,
            "cell_id": source["cell_id"],
            "sample_type": source["sample_type"],
            "original_artifact_status": artifact["status"],
            "forced_conditional_status": conditional["status"],
            "class_count": len(conditional.get("classes", [])),
            "exact_identity_count": sum(
                row.get("status") == "exact"
                for row in conditional.get("classes", [])
            ),
            "call_status": call["call_status"],
            "unique_identity_emitted": call["unique_identity_emitted"],
            "identity_object_type": call["identity_object"]["type"],
            "reference_candidate_count": (
                conditional.get("reference_candidate_count", 0)
                + call["reference_candidate_count"]
            ),
        })
    return rows


def _run_payload(*, deterministic_check: bool = True) -> dict:
    positives = _positive_rows()
    controls = _control_rows()
    by_key = {
        (row["label"], row["scaffold_condition"]): row for row in positives
    }
    wide_original = by_key[("wide_positive", "original")]
    overlap_original = by_key[("overlap_positive", "original")]
    checks = {
        "original_wide_truth_compatible": wide_original["truth_compatible"],
        "original_overlap_exact_truth": overlap_original["exact_truth"],
        "sparse_language_invariant": all(
            by_key[(label, "original")]["language_sha256"]
            == by_key[(label, "sparse")]["language_sha256"]
            for label in ("wide_positive", "overlap_positive")
        ),
        "severe_scaffolds_no_wrong_exact": all(
            row["wrong_exact_count"] == 0
            for row in positives
            if row["scaffold_condition"] in {"block_swap", "internal_reverse"}
        ),
        "forced_h1_controls_no_exact": all(
            row["exact_identity_count"] == 0 for row in controls
        ),
        "forced_h1_controls_no_unique": all(
            not row["unique_identity_emitted"] for row in controls
        ),
        "wide_caller_is_conditional": (
            wide_original["call_status"] == "h1_conditional_path"
            and wide_original["identity_object_type"] == "conditional_path"
        ),
        "overlap_caller_is_unique": (
            overlap_original["call_status"] == "h1_unique_path"
            and overlap_original["identity_object_type"] == "exact_path"
            and overlap_original["unique_identity_emitted"]
        ),
        "presence_h0_suppresses_identity": all(
            row["h0_suppressed"] for row in positives
        ),
        "zero_reference_candidates": sum(
            row["reference_candidate_count"] for row in [*positives, *controls]
        ) == 0,
    }
    payload = {
        "experiment": "v21f5e_revealed_label_scaffold_robust_caller_integration",
        "issue": ISSUE,
        "scope": "paired_revealed_label_mechanism_and_safety_test",
        "scaffold_conditions": list(SCAFFOLD_CONDITIONS),
        "checks": checks,
        "summary": {
            "positive_read_sets": len({row["cell_id"] for row in positives}),
            "paired_scaffold_runs": len(positives),
            "matched_forced_h1_controls": len(controls),
            "positive_status_counts": dict(sorted(Counter(
                row["conditional_status"] for row in positives
            ).items())),
            "positive_call_status_counts": dict(sorted(Counter(
                row["call_status"] for row in positives
            ).items())),
            "severe_wrong_exact": sum(
                row["wrong_exact_count"] for row in positives
                if row["scaffold_condition"] in {"block_swap", "internal_reverse"}
            ),
            "forced_h1_control_exact": sum(
                row["exact_identity_count"] for row in controls
            ),
            "forced_h1_control_unique": sum(
                row["unique_identity_emitted"] for row in controls
            ),
            "reference_candidate_count": sum(
                row["reference_candidate_count"] for row in [*positives, *controls]
            ),
        },
        "positive_rows": positives,
        "control_rows": controls,
        "v21g_authorized": False,
        "reserved_heldout_opened": False,
    }
    if deterministic_check:
        replay = _run_payload(deterministic_check=False)
        payload["checks"]["deterministic"] = (
            payload["positive_rows"] == replay["positive_rows"]
            and payload["control_rows"] == replay["control_rows"]
        )
    payload["passed"] = all(payload["checks"].values())
    return payload


def run() -> dict:
    payload = _run_payload()
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


if __name__ == "__main__":
    print(json.dumps(run()["summary"], indent=2, sort_keys=True))
