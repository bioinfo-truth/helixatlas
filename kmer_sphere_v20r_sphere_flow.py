"""Freeze and audit V20R's lossless oriented sphere-flow representation."""

from __future__ import annotations

import argparse
import hashlib
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from helixatlas_sphere.fastq import iter_pairs
from helixatlas_sphere.flow import build_flow, validate_flow
from helixatlas_sphere.store import (
    _update_semantic_digest,
    decode_store,
    encode_fastq,
    validate_store,
)


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/9"
PREREGISTRATION = Path("docs/kmer-sphere-v20r-sphere-flow-preregistration.md")
CONTRACT = Path("results/kmer_sphere_v20r_sphere_flow_contract.json")
V12A3_PANEL = Path("results/kmer_sphere_v12a3_panel.json")
V12A3_IDENTITY = Path("results/kmer_sphere_v12a3_identity.json")
V19_MANIFEST = Path("release/helixatlas-strain-caller-v1.0.0/release_manifest.json")
AUDIT = Path("results/kmer_sphere_v20r_sphere_flow_audit.json")
FIGURE = Path("results/kmer_sphere_v20r_sphere_flow_audit.png")
REMEDIATION_CONTRACT = Path("results/kmer_sphere_v20r_decode_remediation_contract.json")
REMEDIATION = Path("results/kmer_sphere_v20r_decode_remediation.json")
REMEDIATION_FIGURE = Path("results/kmer_sphere_v20r_decode_remediation.png")
WORK = Path("data/v20r")
FROZEN_CONTRACT_SHA256 = "cae6b0343f99f73c376336c2120f6161ac216f8af7b303c1d5e165a83639d75e"
FROZEN_REMEDIATION_CONTRACT_SHA256 = "4ab78506ca59fa12e5cd038452140a4bdf48bd15a37f90e23480054e047c235f"

REAL_BLOCKS = (
    ("SRR9729124", "strain_alias", 400_000),
    ("SRR9729120", "strain_alias", 400_000),
    ("SRR22121293", "exact_biosample_outside_both", 400_000),
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def md5(path: Path) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def prepare_contract() -> dict:
    panel = json.loads(V12A3_PANEL.read_text())
    panel_runs = {row["run_accession"]: row for row in panel["runs"]}
    blocks = []
    for accession, provenance, prefix_pairs in REAL_BLOCKS:
        row = panel_runs[accession]
        if row["provenance"] != provenance:
            raise RuntimeError(f"V12a3 provenance drift for {accession}")
        blocks.append(
            {
                "run_accession": accession,
                "provenance": provenance,
                "selection": {"method": "prefix", "pairs": prefix_pairs},
                "source_total_pairs": row["ena_read_count"],
                "files": [
                    {
                        "path": f"data/v12a3/reads/{source['name']}",
                        "bytes": source["size"],
                        "md5": source["md5"],
                    }
                    for source in row["files"]
                ],
            }
        )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v20r_lossless_oriented_sphere_flow",
        "status": "frozen_before_implementation_benchmark_and_real_read_outcomes",
        "issue": ISSUE,
        "preregistration": str(PREREGISTRATION),
        "representation": {
            "baseline_k": 31,
            "allowed_k": {"minimum": 1, "maximum": 31},
            "alphabet_code": {"A": 0, "C": 1, "G": 2, "T": 3},
            "node": "oriented unsigned two-bit k-mer code",
            "edge": "oriented unsigned two-bit (k+1)-mer code",
            "reverse_complement_canonicalization": False,
            "universal_graph_materialized": False,
            "ambiguity_policy": "exact exception retained; graph walk split",
            "canonical_observation": "ordered lossless paired record",
            "derived_indexes": ["oriented_node_flow", "directed_edge_flow", "ordered_pair_links"],
        },
        "random_seeds": [2026081401, 2026081402, 2026081403, 2026081404],
        "real_read_blocks": blocks,
        "real_pair_total": sum(row[2] for row in REAL_BLOCKS),
        "gates": {
            "real_pairs_exact": 1_200_000,
            "semantic_roundtrip_exact": True,
            "fixture_byte_determinism": True,
            "batch_invariant_flow": True,
            "direct_oracles_exact": True,
            "invalid_inputs_fail_closed": True,
            "peak_rss_gib_max": 4.0,
            "encode_pairs_per_second_min": 1500.0,
            "decode_pairs_per_second_min": 4000.0,
            "flow_pairs_per_second_min": 1000.0,
            "store_to_decoded_gzip_ratio_max": 4.0,
            "v19_release_unchanged": True,
            "full_regression_pass": True,
        },
        "claim_boundary": {
            "supported": "representation fidelity and bounded engineering cost",
            "excluded": [
                "strain detection",
                "abundance estimation",
                "assembly accuracy",
                "error correction",
                "superiority to published tools",
            ],
        },
        "source_artifacts": {
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(V12A3_PANEL): sha256(V12A3_PANEL),
            str(V12A3_IDENTITY): sha256(V12A3_IDENTITY),
            str(V19_MANIFEST): sha256(V19_MANIFEST),
        },
    }
    write_json(CONTRACT, payload)
    return payload


def peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _decoded_semantic_digest(r1: Path, r2: Path) -> tuple[int, str]:
    digest = hashlib.sha256()
    count = 0
    for ordinal, pair_id, first, second in iter_pairs(r1, r2):
        _update_semantic_digest(digest, ordinal, pair_id, (first, second))
        count += 1
    return count, digest.hexdigest()


def _run_checked(command: list[str]) -> dict:
    started = time.perf_counter()
    completed = subprocess.run(command, text=True, capture_output=True)
    return {
        "command": command,
        "returncode": completed.returncode,
        "elapsed_seconds": time.perf_counter() - started,
        "stdout_tail": completed.stdout[-4000:],
        "stderr_tail": completed.stderr[-4000:],
    }


def _plot_audit(payload: dict) -> None:
    blocks = payload["blocks"]
    labels = [row["run_accession"] for row in blocks]
    figure, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    operations = (
        ("encode_pairs_per_second", "encode", 1500.0),
        ("decode_pairs_per_second", "decode", 4000.0),
        ("flow_pairs_per_second", "flow", 1000.0),
    )
    width = 0.25
    x = list(range(len(blocks)))
    for offset, (key, label, minimum) in enumerate(operations):
        axes[0].bar([value + (offset - 1) * width for value in x], [row["resource"][key] / minimum for row in blocks], width, label=label)
    axes[0].axhline(1.0, color="black", linestyle="--", linewidth=1)
    axes[0].set(xticks=x, xticklabels=labels, ylabel="observed / frozen minimum", title="Throughput gates")
    axes[0].legend()
    axes[1].bar(labels, [row["resource"]["store_to_decoded_gzip_ratio"] for row in blocks], color="#4c78a8")
    axes[1].axhline(4.0, color="black", linestyle="--", linewidth=1)
    axes[1].set(ylabel="store / decoded gzip bytes", title="Storage amplification")
    axes[2].bar(labels, [row["flow"]["counts"]["unique_nodes"] / 1_000_000 for row in blocks], label="nodes", color="#59a14f")
    axes[2].bar(labels, [row["flow"]["counts"]["unique_edges"] / 1_000_000 for row in blocks], bottom=[row["flow"]["counts"]["unique_nodes"] / 1_000_000 for row in blocks], label="edges", color="#f28e2b")
    axes[2].set(ylabel="unique coordinates (millions)", title="Observed sparse index")
    axes[2].legend()
    for axis in axes:
        axis.tick_params(axis="x", rotation=20)
    figure.suptitle("V20R lossless oriented sphere-flow audit")
    figure.tight_layout()
    FIGURE.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(FIGURE, dpi=180)
    plt.close(figure)


def audit_real() -> dict:
    if sha256(CONTRACT) != FROZEN_CONTRACT_SHA256:
        raise RuntimeError("V20R frozen contract changed after preregistration")
    contract = json.loads(CONTRACT.read_text())
    if WORK.exists():
        raise RuntimeError(f"audit work directory already exists: {WORK}")
    WORK.mkdir(parents=True)
    blocks = []
    source_integrity = True
    for specification in contract["real_read_blocks"]:
        accession = specification["run_accession"]
        prefix_pairs = specification["selection"]["pairs"]
        sources = [Path(row["path"]) for row in specification["files"]]
        observed_sources = []
        for path, expected in zip(sources, specification["files"], strict=True):
            observed = {"path": str(path), "bytes": path.stat().st_size, "md5": md5(path)}
            observed["pass"] = observed["bytes"] == expected["bytes"] and observed["md5"] == expected["md5"]
            source_integrity &= observed["pass"]
            observed_sources.append(observed)
        if not all(row["pass"] for row in observed_sources):
            raise RuntimeError(f"frozen source integrity failed for {accession}")
        directory = WORK / accession
        directory.mkdir()
        store, flow = directory / "observations.store", directory / "flow.index"
        decoded1, decoded2 = directory / "decoded_R1.fastq.gz", directory / "decoded_R2.fastq.gz"

        started = time.perf_counter()
        store_manifest = encode_fastq(sources[0], sources[1], store, k=31, max_pairs=prefix_pairs)
        encode_seconds = time.perf_counter() - started
        started = time.perf_counter()
        store_validation = validate_store(store)
        validate_seconds = time.perf_counter() - started
        started = time.perf_counter()
        decode_result = decode_store(store, decoded1, decoded2)
        decode_seconds = time.perf_counter() - started
        decoded_count, decoded_digest = _decoded_semantic_digest(decoded1, decoded2)
        started = time.perf_counter()
        flow_manifest = build_flow(store, flow, batch_pairs=8192)
        flow_seconds = time.perf_counter() - started
        flow_validation = validate_flow(flow, store)
        store_bytes = sum(path.stat().st_size for path in store.iterdir() if path.is_file())
        decoded_gzip_bytes = decoded1.stat().st_size + decoded2.stat().st_size
        flow_bytes = sum(path.stat().st_size for path in flow.iterdir() if path.is_file())
        resource_row = {
            "encode_seconds": encode_seconds,
            "validate_seconds": validate_seconds,
            "decode_seconds": decode_seconds,
            "flow_seconds": flow_seconds,
            "encode_pairs_per_second": prefix_pairs / encode_seconds,
            "decode_pairs_per_second": prefix_pairs / decode_seconds,
            "flow_pairs_per_second": prefix_pairs / flow_seconds,
            "store_bytes": store_bytes,
            "decoded_gzip_bytes": decoded_gzip_bytes,
            "flow_bytes": flow_bytes,
            "store_to_decoded_gzip_ratio": store_bytes / decoded_gzip_bytes,
            "peak_rss_gib_after_block": peak_rss_gib(),
        }
        gates = {
            "pair_count_exact": store_manifest["pair_count"] == prefix_pairs == decoded_count,
            "store_valid": store_validation["valid"],
            "semantic_roundtrip_exact": decoded_digest == store_manifest["semantic_sha256"],
            "flow_valid": flow_validation["valid"],
            "encode_throughput": resource_row["encode_pairs_per_second"] >= contract["gates"]["encode_pairs_per_second_min"],
            "decode_throughput": resource_row["decode_pairs_per_second"] >= contract["gates"]["decode_pairs_per_second_min"],
            "flow_throughput": resource_row["flow_pairs_per_second"] >= contract["gates"]["flow_pairs_per_second_min"],
            "storage_amplification": resource_row["store_to_decoded_gzip_ratio"] <= contract["gates"]["store_to_decoded_gzip_ratio_max"],
            "peak_rss": resource_row["peak_rss_gib_after_block"] < contract["gates"]["peak_rss_gib_max"],
        }
        blocks.append(
            {
                "run_accession": accession,
                "provenance": specification["provenance"],
                "sources": observed_sources,
                "store": store_manifest,
                "store_validation": store_validation,
                "decode": {**decode_result, "semantic_sha256": decoded_digest},
                "flow": flow_manifest,
                "flow_validation": flow_validation,
                "resource": resource_row,
                "gates": {key: {"pass": bool(value)} for key, value in gates.items()},
                "all_pass": all(gates.values()),
            }
        )
        print(json.dumps({"run": accession, "all_pass": blocks[-1]["all_pass"], "resource": resource_row}, sort_keys=True), flush=True)

    regression = _run_checked([sys.executable, "-m", "unittest", "discover", "-v"])
    v19 = _run_checked([sys.executable, "kmer_sphere_v19_productionize.py", "--verify"])
    total_pairs = sum(row["store"]["pair_count"] for row in blocks)
    gates = {
        "frozen_contract_exact": sha256(CONTRACT) == FROZEN_CONTRACT_SHA256,
        "source_integrity": source_integrity,
        "real_pairs_exact": total_pairs == contract["gates"]["real_pairs_exact"],
        "all_block_gates": all(row["all_pass"] for row in blocks),
        "full_regression_pass": regression["returncode"] == 0,
        "v19_release_unchanged": v19["returncode"] == 0,
    }
    payload = {
        "schema_version": 1,
        "experiment": contract["experiment"],
        "status": "complete",
        "issue": ISSUE,
        "contract_sha256": sha256(CONTRACT),
        "representation_claim_only": True,
        "real_pairs": total_pairs,
        "source_blocks": len(blocks),
        "blocks": blocks,
        "regression": regression,
        "v19_release_verification": v19,
        "peak_rss_gib": peak_rss_gib(),
        "gates": {key: {"pass": bool(value)} for key, value in gates.items()},
        "all_pass": all(gates.values()),
        "decision": {
            "observation_layer_qualified": all(gates.values()),
            "strain_performance_claimed": False,
            "v19_changed": False,
        },
        "limitations": [
            "The three run blocks are engineering validation sources, not independent biological performance replicates.",
            "Prefix sampling validates streaming scale but does not exhaust each complete run.",
            "Resource measurements are host-specific and single-process.",
            "Sparse flow counts do not by themselves distinguish shared from strain-specific branches.",
        ],
    }
    write_json(AUDIT, payload)
    _plot_audit(payload)
    print(json.dumps({"all_pass": payload["all_pass"], "real_pairs": total_pairs, "peak_rss_gib": payload["peak_rss_gib"]}, sort_keys=True))
    return payload


def confirm_decode_remediation() -> dict:
    if sha256(REMEDIATION_CONTRACT) != FROZEN_REMEDIATION_CONTRACT_SHA256:
        raise RuntimeError("V20R-D1 frozen remediation contract changed")
    contract = json.loads(REMEDIATION_CONTRACT.read_text())
    if sha256(AUDIT) != contract["initial_audit"]["sha256"]:
        raise RuntimeError("initial failed V20R audit changed")
    initial = json.loads(AUDIT.read_text())
    initial_by_run = {row["run_accession"]: row for row in initial["blocks"]}
    blocks = []
    for specification in contract["stores"]:
        accession = specification["run_accession"]
        store = WORK / accession / "observations.store"
        if sha256(store / "manifest.json") != specification["manifest_sha256"] or sha256(
            store / "observations.jsonl.gz"
        ) != specification["observations_sha256"]:
            raise RuntimeError(f"frozen remediation store changed for {accession}")
        out1 = WORK / accession / "remediated_R1.fastq.gz"
        out2 = WORK / accession / "remediated_R2.fastq.gz"
        started = time.perf_counter()
        decoded = decode_store(store, out1, out2)
        elapsed = time.perf_counter() - started
        count, digest = _decoded_semantic_digest(out1, out2)
        store_manifest = json.loads((store / "manifest.json").read_text())
        throughput = count / elapsed
        rss = peak_rss_gib()
        gates = {
            "pair_count_exact": count == decoded["pair_count"] == specification["pairs"],
            "semantic_roundtrip_exact": digest == store_manifest["semantic_sha256"],
            "decode_throughput": throughput >= contract["gates"]["decode_pairs_per_second_min"],
            "peak_rss": rss < contract["gates"]["peak_rss_gib_max"],
        }
        blocks.append(
            {
                "run_accession": accession,
                "pairs": count,
                "semantic_sha256": digest,
                "elapsed_seconds": elapsed,
                "decode_pairs_per_second": throughput,
                "initial_decode_pairs_per_second": initial_by_run[accession]["resource"]["decode_pairs_per_second"],
                "speedup": throughput / initial_by_run[accession]["resource"]["decode_pairs_per_second"],
                "peak_rss_gib_after_block": rss,
                "decoded_gzip_bytes": out1.stat().st_size + out2.stat().st_size,
                "gates": {key: {"pass": bool(value)} for key, value in gates.items()},
                "all_pass": all(gates.values()),
            }
        )
        print(json.dumps({"run": accession, "pairs_per_second": throughput, "all_pass": blocks[-1]["all_pass"]}, sort_keys=True), flush=True)
    regression = _run_checked([sys.executable, "-m", "unittest", "discover", "-v"])
    v19 = _run_checked([sys.executable, "kmer_sphere_v19_productionize.py", "--verify"])
    gates = {
        "contract_exact": sha256(REMEDIATION_CONTRACT) == FROZEN_REMEDIATION_CONTRACT_SHA256,
        "initial_failure_preserved": not initial["all_pass"] and sha256(AUDIT) == contract["initial_audit"]["sha256"],
        "all_block_gates": all(row["all_pass"] for row in blocks),
        "full_regression_pass": regression["returncode"] == 0,
        "v19_release_unchanged": v19["returncode"] == 0,
    }
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v20r_d1_single_pass_verified_decode",
        "status": "complete",
        "issue": ISSUE,
        "contract_sha256": sha256(REMEDIATION_CONTRACT),
        "initial_audit_sha256": sha256(AUDIT),
        "initial_audit_pass": False,
        "confirmation_is_independent": False,
        "blocks": blocks,
        "regression": regression,
        "v19_release_verification": v19,
        "gates": {key: {"pass": bool(value)} for key, value in gates.items()},
        "all_pass": all(gates.values()),
        "decision": {
            "corrected_observation_layer_qualified": all(gates.values()),
            "initial_failure_overwritten": False,
            "biological_claim_added": False,
        },
    }
    write_json(REMEDIATION, payload)
    labels = [row["run_accession"] for row in blocks]
    x = np.arange(len(blocks))
    width = 0.36
    figure, axis = plt.subplots(figsize=(8, 4.5))
    axis.bar(x - width / 2, [row["initial_decode_pairs_per_second"] for row in blocks], width, label="initial double pass", color="#9c755f")
    axis.bar(x + width / 2, [row["decode_pairs_per_second"] for row in blocks], width, label="D1 validating single pass", color="#59a14f")
    axis.axhline(contract["gates"]["decode_pairs_per_second_min"], color="black", linestyle="--", label="frozen minimum")
    axis.set(xticks=x, xticklabels=labels, ylabel="read pairs / second", title="V20R-D1 decoder remediation")
    axis.legend()
    figure.tight_layout()
    figure.savefig(REMEDIATION_FIGURE, dpi=180)
    plt.close(figure)
    print(json.dumps({"all_pass": payload["all_pass"], "blocks": len(blocks)}, sort_keys=True))
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--audit-real", action="store_true")
    parser.add_argument("--confirm-decode-remediation", action="store_true")
    args = parser.parse_args()
    if sum((args.prepare_contract, args.audit_real, args.confirm_decode_remediation)) != 1:
        parser.error("choose exactly one audit action")
    if args.prepare_contract:
        payload = prepare_contract()
        print(json.dumps({"contract": str(CONTRACT), "status": payload["status"]}, sort_keys=True))
    elif args.audit_real:
        audit_real()
    else:
        confirm_decode_remediation()


if __name__ == "__main__":
    main()
