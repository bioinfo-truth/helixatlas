"""Freeze and verify the V19 versioned production release."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path


VERSION = "1.0.0"
TAG = "strain-caller-v1.0.0"
ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/7"
V8_PANEL = Path("results/kmer_sphere_v8_read_panel.json")
V8B_SELECTION = Path("results/kmer_sphere_v8b_selection.json")
V17_SUMMARY = Path("results/kmer_sphere_v17_robustness_summary.json")
V18_RESULT = Path("results/kmer_sphere_v18_blind_validation.json")
PACKAGE_DATA = Path("helixatlas_caller/data")
RELEASE_DIR = Path(f"release/helixatlas-strain-caller-v{VERSION}")
FIXTURE_DIR = Path("tests/fixtures/v19")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def write_json_gz(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    encoded = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode()
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9) as handle:
            handle.write(encoded)


def _fastq_record(name: str, mate: int, sequence: str) -> str:
    return f"@{name}/{mate}\n{sequence}\n+\n{'I' * len(sequence)}\n"


def _write_fixtures(panel: dict) -> None:
    FIXTURE_DIR.mkdir(parents=True, exist_ok=True)
    positive_r1, positive_r2 = [], []
    for index, anchor in enumerate(panel["signatures"]["HDE04"][:8]):
        sequence = anchor["sequence"][:150].ljust(150, "A")
        positive_r1.append(_fastq_record(f"positive:{index}", 1, sequence))
        positive_r2.append(_fastq_record(f"positive:{index}", 2, "A" * 150))
    negative_r1 = [_fastq_record(f"negative:{index}", 1, "A" * 150) for index in range(8)]
    negative_r2 = [_fastq_record(f"negative:{index}", 2, "T" * 150) for index in range(8)]
    (FIXTURE_DIR / "positive_HDE04_R1.fastq").write_text("".join(positive_r1))
    (FIXTURE_DIR / "positive_HDE04_R2.fastq").write_text("".join(positive_r2))
    (FIXTURE_DIR / "negative_R1.fastq").write_text("".join(negative_r1))
    (FIXTURE_DIR / "negative_R2.fastq").write_text("".join(negative_r2))


def freeze_release() -> dict:
    v8 = json.loads(V8_PANEL.read_text())
    selection = json.loads(V8B_SELECTION.read_text())
    v17 = json.loads(V17_SUMMARY.read_text())
    v18 = json.loads(V18_RESULT.read_text())
    caller = selection["selected_candidate"]
    if caller["candidate_id"] != "sparse_o8_t8_c050":
        raise RuntimeError("V19 requires the frozen V8b sparse_o8_t8_c050 caller")
    if not v17["envelope_confirmed"] or not v18["all_pass"]:
        raise RuntimeError("V19 requires passing V17 and V18 results")
    if v17["production_contract"]["caller_id"] != caller["candidate_id"]:
        raise RuntimeError("V17 and V8b caller identities differ")

    signatures = {
        label: [
            {
                "anchor_id": anchor["anchor_id"],
                "marker_codes_sha256": anchor["marker_codes_sha256"],
                "markers": [
                    {"code": marker["code"], "island_index": marker["island_index"]}
                    for marker in anchor["markers"]
                ],
            }
            for anchor in anchors
        ]
        for label, anchors in v8["signatures"].items()
    }
    database = {
        "schema_version": 1,
        "release_version": VERSION,
        "status": "frozen",
        "marker_k": 31,
        "source_v8_panel_sha256": sha256(V8_PANEL),
        "signature_counts": v8["signature_counts"],
        "signatures": signatures,
    }
    marker_path = PACKAGE_DATA / "marker_database.json.gz"
    write_json_gz(marker_path, database)

    output_schema = {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": "https://github.com/bioinfo-truth/helixatlas/releases/strain-caller-v1.0.0/output-schema.json",
        "title": "HelixAtlas strain caller result",
        "type": "object",
        "additionalProperties": False,
        "required": [
            "schema_version", "release_version", "caller_id", "status", "calls",
            "raw_candidate_calls", "evidence", "nonzero_anchor_counts", "qc"
        ],
        "properties": {
            "schema_version": {"const": "1.0"},
            "release_version": {"const": VERSION},
            "caller_id": {"const": caller["candidate_id"]},
            "status": {"enum": ["complete", "abstain_unsupported"]},
            "calls": {"type": "array", "items": {"enum": ["HDE04", "HDE06"]}, "uniqueItems": True},
            "raw_candidate_calls": {"type": "array", "items": {"enum": ["HDE04", "HDE06"]}, "uniqueItems": True},
            "evidence": {"type": "object"},
            "nonzero_anchor_counts": {"type": "object"},
            "qc": {"type": "object"}
        }
    }
    schema_path = PACKAGE_DATA / "output_schema.json"
    write_json(schema_path, output_schema)

    monitoring = {
        "schema_version": 1,
        "release_version": VERSION,
        "maximum_unsupported_fraction": 0.10,
        "maximum_absolute_call_rate_shift": 0.20,
        "required_dimensions": [
            "status", "unsupported_reason", "release_version", "caller_id", "context",
            "insert_size", "substitution_error", "target_depth", "read_length"
        ],
        "baseline_policy": "site-specific baseline required; V18 enriched validation rates are not a deployment baseline",
        "alert_response": "quarantine affected batch, verify metadata and checksums, then follow rollback runbook",
    }
    monitoring_path = PACKAGE_DATA / "monitoring_spec.json"
    write_json(monitoring_path, monitoring)

    spec = {
        "schema_version": 1,
        "output_schema_version": "1.0",
        "release_version": VERSION,
        "release_tag": TAG,
        "status": "frozen_before_release_regression_and_benchmark",
        "issue": ISSUE,
        "caller": caller,
        "operating_envelope": v17["production_contract"],
        "outside_envelope_semantics": "calls suppressed; status abstain_unsupported; not a negative",
        "source_artifacts": {
            "v8_panel_sha256": sha256(V8_PANEL),
            "v8b_selection_sha256": sha256(V8B_SELECTION),
            "v17_summary_sha256": sha256(V17_SUMMARY),
            "v18_result_sha256": sha256(V18_RESULT),
        },
        "validation_evidence": {
            "v18_independent_positive_genomes": v18["primary"]["positive_units"],
            "v18_independent_negative_genomes": v18["primary"]["negative_units"],
            "v18_real_positive_controls": v18["real_modality"]["positive_units"],
            "v18_real_negative_controls": v18["real_modality"]["negative_units"],
            "v18_all_pass": v18["all_pass"],
        },
        "artifacts": {
            "marker_database_sha256": sha256(marker_path),
            "output_schema_sha256": sha256(schema_path),
            "monitoring_spec_sha256": sha256(monitoring_path),
        },
    }
    spec_path = PACKAGE_DATA / "release_spec.json"
    write_json(spec_path, spec)
    _write_fixtures(v8)

    release_manifest = {
        "schema_version": 1,
        "release_version": VERSION,
        "release_tag": TAG,
        "issue": ISSUE,
        "artifacts": {
            str(path): {"sha256": sha256(path), "bytes": path.stat().st_size}
            for path in (
                marker_path, spec_path, schema_path, monitoring_path,
                FIXTURE_DIR / "positive_HDE04_R1.fastq",
                FIXTURE_DIR / "positive_HDE04_R2.fastq",
                FIXTURE_DIR / "negative_R1.fastq",
                FIXTURE_DIR / "negative_R2.fastq",
            )
        },
    }
    manifest_path = RELEASE_DIR / "release_manifest.json"
    write_json(manifest_path, release_manifest)
    (RELEASE_DIR / "checksums.sha256").write_text(
        "".join(f"{row['sha256']}  {path}\n" for path, row in sorted(release_manifest["artifacts"].items()))
    )
    return release_manifest


def verify_frozen_release() -> dict:
    manifest_path = RELEASE_DIR / "release_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    changed = [path for path, row in manifest["artifacts"].items() if sha256(Path(path)) != row["sha256"]]
    if changed:
        raise RuntimeError(f"release artifacts changed: {changed}")
    return {"valid": True, "artifacts": len(manifest["artifacts"]), "manifest_sha256": sha256(manifest_path)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-release", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.freeze_release == args.verify:
        parser.error("choose exactly one of --freeze-release or --verify")
    payload = freeze_release() if args.freeze_release else verify_frozen_release()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
