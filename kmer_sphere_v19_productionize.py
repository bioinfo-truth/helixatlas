"""Freeze and verify the V19 versioned production release."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import resource
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

import matplotlib.pyplot as plt

from helixatlas_caller import InputValidationError, analyze_fastq, validate_release


VERSION = "1.0.0"
TAG = "strain-caller-v1.0.0"
ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/7"
V8_PANEL = Path("results/kmer_sphere_v8_read_panel.json")
V8B_SELECTION = Path("results/kmer_sphere_v8b_selection.json")
V17_SUMMARY = Path("results/kmer_sphere_v17_robustness_summary.json")
V18_RESULT = Path("results/kmer_sphere_v18_blind_validation.json")
V18_SCAN_CONTRACT = Path("results/kmer_sphere_v18_blind_scan_contract.json")
V18_BLIND_CALLS = Path("results/kmer_sphere_v18_blind_calls.json")
PACKAGE_DATA = Path("helixatlas_caller/data")
RELEASE_DIR = Path(f"release/helixatlas-strain-caller-v{VERSION}")
FIXTURE_DIR = Path("tests/fixtures/v19")
AUDIT_PATH = Path("results/kmer_sphere_v19_production_release.json")
FIGURE_PATH = Path("results/kmer_sphere_v19_production_release_summary.png")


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
            "insert_size", "substitution_error", "reporting_target_depth", "read_length"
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
            "caller_source_sha256": sha256(Path("helixatlas_caller/caller.py")),
            "cli_source_sha256": sha256(Path("helixatlas_caller/cli.py")),
            "monitoring_source_sha256": sha256(Path("helixatlas_caller/monitoring.py")),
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
                Path("helixatlas_caller/__init__.py"),
                Path("helixatlas_caller/caller.py"),
                Path("helixatlas_caller/cli.py"),
                Path("helixatlas_caller/monitoring.py"),
                Path("pyproject.toml"), Path("uv.lock"),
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


def peak_rss_gb() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _supported_call(r1: Path, r2: Path, **overrides) -> dict:
    parameters = {
        "reporting_target_depth": 0.5,
        "estimated_substitution_error": 0.002,
        "estimated_insert_size": 350,
        "context": "outside_background",
    }
    parameters.update(overrides)
    return analyze_fastq(r1, r2, **parameters)


def _fixture_audit() -> dict:
    positive = _supported_call(
        FIXTURE_DIR / "positive_HDE04_R1.fastq",
        FIXTURE_DIR / "positive_HDE04_R2.fastq",
    )
    repeated = _supported_call(
        FIXTURE_DIR / "positive_HDE04_R1.fastq",
        FIXTURE_DIR / "positive_HDE04_R2.fastq",
    )
    negative = _supported_call(
        FIXTURE_DIR / "negative_R1.fastq", FIXTURE_DIR / "negative_R2.fastq"
    )
    unsupported = _supported_call(
        FIXTURE_DIR / "positive_HDE04_R1.fastq",
        FIXTURE_DIR / "positive_HDE04_R2.fastq",
        reporting_target_depth=0.25,
    )
    malformed_rejected = False
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        (root / "r1.fastq").write_text("@x/1\nACGT\n+\nIIII\n")
        (root / "r2.fastq").write_text("@different/2\nACGT\n+\nIIII\n")
        try:
            _supported_call(root / "r1.fastq", root / "r2.fastq")
        except InputValidationError:
            malformed_rejected = True
    return {
        "positive_calls": positive["calls"],
        "negative_calls": negative["calls"],
        "deterministic": positive == repeated,
        "unsupported_status": unsupported["status"],
        "unsupported_calls": unsupported["calls"],
        "unsupported_raw_candidate_calls": unsupported["raw_candidate_calls"],
        "malformed_pair_rejected": malformed_rejected,
    }


def _v18_equivalence() -> dict:
    contract = json.loads(V18_SCAN_CONTRACT.read_text())
    frozen = json.loads(V18_BLIND_CALLS.read_text())
    expected = {row["library_id"]: row for row in frozen["libraries"]}
    rows = []
    started = time.perf_counter()
    ordered = sorted(contract["libraries"], key=lambda row: row["run_order"])
    for index, row in enumerate(ordered, start=1):
        result = _supported_call(Path(row["r1"]), Path(row["r2"]))
        reference = expected[row["library_id"]]
        rows.append(
            {
                "library_id": row["library_id"],
                "pairs": result["qc"]["paired_records"],
                "expected_pairs": row["pairs"],
                "production_calls": result["calls"],
                "v18_blind_calls": reference["calls"],
                "calls_exact": result["calls"] == reference["calls"],
                "pairs_exact": result["qc"]["paired_records"] == row["pairs"],
            }
        )
        print(f"[V19 production parity {index:02d}/{len(ordered)}] {row['library_id']}", flush=True)
    elapsed = time.perf_counter() - started
    pairs = sum(row["pairs"] for row in rows)
    return {
        "libraries": len(rows),
        "pairs": pairs,
        "elapsed_seconds": elapsed,
        "pairs_per_second": pairs / elapsed,
        "call_disagreements": sum(not row["calls_exact"] for row in rows),
        "pair_count_disagreements": sum(not row["pairs_exact"] for row in rows),
        "rows": rows,
    }


def _reproducible_wheel() -> dict:
    hashes, sizes, entries = [], [], []
    wheel_smoke_valid = False
    environment = os.environ.copy()
    environment["SOURCE_DATE_EPOCH"] = "1786159468"
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for index in range(2):
            outdir = root / str(index)
            subprocess.run(
                ["uv", "build", "--wheel", "--out-dir", str(outdir)],
                check=True,
                env=environment,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
            wheel = next(outdir.glob("*.whl"))
            hashes.append(sha256(wheel))
            sizes.append(wheel.stat().st_size)
            with zipfile.ZipFile(wheel) as archive:
                entries.append(sorted(archive.namelist()))
                if index == 0:
                    extracted = root / "extracted"
                    archive.extractall(extracted)
                    smoke_environment = environment.copy()
                    smoke_environment["PYTHONPATH"] = str(extracted)
                    smoke = subprocess.run(
                        [sys.executable, "-m", "helixatlas_caller.cli", "validate-release"],
                        cwd=root,
                        env=smoke_environment,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.PIPE,
                        text=True,
                    )
                    wheel_smoke_valid = smoke.returncode == 0 and json.loads(smoke.stdout)["valid"] is True
    required = {
        "helixatlas_caller/data/marker_database.json.gz",
        "helixatlas_caller/data/release_spec.json",
        "helixatlas_caller/data/output_schema.json",
        "helixatlas_caller/data/monitoring_spec.json",
    }
    return {
        "sha256": hashes,
        "bytes": sizes,
        "identical": len(set(hashes)) == 1 and entries[0] == entries[1],
        "required_package_data_present": required.issubset(entries[0]),
        "installed_wheel_smoke_valid": wheel_smoke_valid,
        "entry_count": len(entries[0]),
    }


def _plot_audit(payload: dict) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    fixture = payload["fixture_audit"]
    axes[0].bar(
        ["positive", "negative", "unsupported\nsuppressed", "malformed\nrejected"],
        [fixture["positive_calls"] == ["HDE04"], fixture["negative_calls"] == [], fixture["unsupported_calls"] == [], fixture["malformed_pair_rejected"]],
        color="#4c956c",
    )
    axes[0].set(ylim=(0, 1.15), yticks=[0, 1], yticklabels=["fail", "pass"], title="Boundary regression")
    v18 = payload["v18_equivalence"]
    disagreements = [v18["call_disagreements"], v18["pair_count_disagreements"]]
    axes[1].bar(["call", "pair count"], disagreements, color="#4c78a8")
    for index, value in enumerate(disagreements):
        axes[1].text(index, 0.08, f"{value} / {v18['libraries']}", ha="center", fontweight="bold")
    axes[1].set(ylim=(0, 1), yticks=[0, 1], title="V18 production parity", ylabel="disagreeing libraries")
    axes[2].bar(["observed", "minimum"], [v18["pairs_per_second"], 10_000], color=["#f28e2b", "#999999"])
    axes[2].set(title="Single-process throughput", ylabel="read pairs / second")
    figure.suptitle("V19 production release audit")
    figure.tight_layout()
    FIGURE_PATH.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(FIGURE_PATH, dpi=180)
    plt.close(figure)


def audit_release() -> dict:
    started = time.perf_counter()
    integrity = validate_release()
    fixture = _fixture_audit()
    v18 = _v18_equivalence()
    wheel = _reproducible_wheel()
    rss = peak_rss_gb()
    gate_values = {
        "release_integrity": integrity["valid"],
        "positive_fixture_calls": fixture["positive_calls"] == ["HDE04"],
        "negative_fixture_silent": fixture["negative_calls"] == [],
        "unsupported_suppresses_calls": fixture["unsupported_status"] == "abstain_unsupported" and fixture["unsupported_calls"] == [] and fixture["unsupported_raw_candidate_calls"] == ["HDE04"],
        "malformed_pair_rejected": fixture["malformed_pair_rejected"],
        "deterministic_api_output": fixture["deterministic"],
        "v18_calls_exact": v18["call_disagreements"] == 0 and v18["libraries"] == 67,
        "v18_pair_counts_exact": v18["pair_count_disagreements"] == 0 and v18["pairs"] == 7_887_540,
        "throughput_at_least_10000_pairs_per_second": v18["pairs_per_second"] >= 10_000,
        "peak_rss_below_2gb": rss < 2.0,
        "reproducible_wheel": wheel["identical"],
        "wheel_contains_frozen_artifacts": wheel["required_package_data_present"],
        "installed_wheel_smoke_valid": wheel["installed_wheel_smoke_valid"],
    }
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v19_production_release",
        "status": "complete",
        "issue": ISSUE,
        "release_version": VERSION,
        "release_tag": TAG,
        "release_manifest_sha256": sha256(RELEASE_DIR / "release_manifest.json"),
        "source_artifacts": {
            "v18_scan_contract_sha256": sha256(V18_SCAN_CONTRACT),
            "v18_blind_calls_sha256": sha256(V18_BLIND_CALLS),
        },
        "integrity": integrity,
        "fixture_audit": fixture,
        "v18_equivalence": v18,
        "wheel_reproducibility": wheel,
        "resource": {
            "total_elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": rss,
        },
        "gates": {key: {"pass": bool(value)} for key, value in gate_values.items()},
        "all_pass": all(gate_values.values()),
        "decision": {
            "release_authorized": all(gate_values.values()),
            "caller_or_envelope_changed": False,
        },
        "limitations": [
            "V18 parity uses the global production marker database after truth reveal; it is an implementation audit, not a new independent validation panel.",
            "Declared depth, error, insert, and context metadata are validated but not inferred from FASTQ.",
            "Throughput and peak RSS are host-specific single-process measurements.",
            "No independent HDE06 genome beyond previously evaluated real-read controls was available in V18.",
        ],
    }
    write_json(AUDIT_PATH, payload)
    _plot_audit(payload)
    print(json.dumps({"all_pass": payload["all_pass"], "pairs_per_second": v18["pairs_per_second"], "peak_rss_gb": rss, "call_disagreements": v18["call_disagreements"]}, indent=2))
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-release", action="store_true")
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if sum((args.freeze_release, args.verify, args.audit)) != 1:
        parser.error("choose exactly one of --freeze-release, --verify, or --audit")
    if args.audit:
        audit_release()
    else:
        payload = freeze_release() if args.freeze_release else verify_frozen_release()
        print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
