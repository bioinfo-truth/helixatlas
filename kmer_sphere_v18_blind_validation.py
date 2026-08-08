"""V18 concealed-truth validation of the frozen V17 production caller."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kmer_sphere_v6_identity_audit import _write_json, file_sha256
from kmer_sphere_v7_neighborhood_audit import TARGETS, _peak_rss_gb
from kmer_sphere_v8_read_validation import BACKGROUND_ACCESSION, _marker_index
from kmer_sphere_v8b_aggregation import candidate_calls, evidence_metrics
from kmer_sphere_v9_fastq_audit import _iter_fastq_pairs
from kmer_sphere_v14_genome_holdout import (
    V7_TABLES_PATH,
    _candidate_matrix,
    _fold_signatures,
    _read_json_gz as _read_v14_json_gz,
)
from kmer_sphere_v15a_materialized_holdout import _component, _materialize_one
from kmer_sphere_v17_robustness_envelope import SUMMARY_PATH as V17_SUMMARY_PATH


SEED = 20260808
V7_PANEL_PATH = Path("results/kmer_sphere_v7_neighborhood_panel.json")
V14_CONTRACT_PATH = Path("results/kmer_sphere_v14_genome_holdout_contract.json")
V14_SIGNATURES_PATH = Path("results/kmer_sphere_v14_genome_holdout_signatures.json.gz")
V12A3_IDENTITY_PATH = Path("results/kmer_sphere_v12a3_identity.json")
PANEL_PATH = Path("results/kmer_sphere_v18_blind_panel.json")
COMMITMENT_PATH = Path("results/kmer_sphere_v18_truth_commitment.json")
SIGNATURES_PATH = Path("results/kmer_sphere_v18_blind_signatures.json.gz")
SCAN_CONTRACT_PATH = Path("results/kmer_sphere_v18_blind_scan_contract.json")
BLIND_CALLS_PATH = Path("results/kmer_sphere_v18_blind_calls.json")
REVEALED_TRUTH_PATH = Path("results/kmer_sphere_v18_revealed_truth.json")
RESULT_PATH = Path("results/kmer_sphere_v18_blind_validation.json")
FIGURE_PATH = Path("results/kmer_sphere_v18_blind_validation_summary.png")
DATA_DIR = Path("data/v18")
TRUTH_PATH = DATA_DIR / "sealed_truth.json"
PREREGISTRATION = "docs/kmer-sphere-v18-blind-validation-preregistration.md"
MAX_RSS_GB = 16.0
READ_LENGTH = 150

REAL_RUNS = {
    "SRR9729124": {"assembly": "GCF_016803185.1", "truth_label": "HDE06", "coverage": 0.5, "total_pairs": 11_590_873},
    "SRR9729120": {"assembly": "GCF_016803255.1", "truth_label": "HDE06", "coverage": 0.5, "total_pairs": 11_973_188},
    "SRR22121293": {"assembly": "GCF_026015505.1", "truth_label": None, "coverage": 10.0, "total_pairs": 717_294},
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-panel", action="store_true")
    parser.add_argument("--refresh-panel", action="store_true")
    parser.add_argument("--materialize-blind", action="store_true")
    parser.add_argument("--scan-blind", action="store_true")
    parser.add_argument("--reveal", action="store_true")
    parser.add_argument("--shard-count", type=int, default=1)
    parser.add_argument("--shard-index", type=int)
    parser.add_argument("--combine-materialized", action="store_true")
    return parser.parse_args()


def _write_json_gz(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", compresslevel=9) as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def _read_json_gz(path: Path) -> dict:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def _blind_id(kind: str, index: int, accession: str) -> str:
    digest = hashlib.sha256(f"{SEED}:{kind}:{index}:{accession}".encode()).hexdigest()[:12]
    return f"B{index + 1:03d}_{digest}"


def _source_paths() -> dict[str, Path]:
    return {
        "v7_panel_sha256": V7_PANEL_PATH,
        "v7_tables_sha256": V7_TABLES_PATH,
        "v14_contract_sha256": V14_CONTRACT_PATH,
        "v14_signatures_sha256": V14_SIGNATURES_PATH,
        "v12a3_identity_sha256": V12A3_IDENTITY_PATH,
        "v17_summary_sha256": V17_SUMMARY_PATH,
    }


def _select_synthetic(panel: dict) -> list[dict]:
    v14 = json.loads(V14_CONTRACT_PATH.read_text())
    used = {row["test_accession"] for row in v14["folds"]}
    rows = {row["accession"]: row for row in panel["assemblies"]}
    hde04 = set(panel["neighborhoods"]["HDE04"]["members"]) - used - set(TARGETS)
    by_submitter: dict[str, list[str]] = defaultdict(list)
    for accession in hde04:
        by_submitter[rows[accession]["submitter"]].append(accession)
    representatives = []
    for submitter, accessions in by_submitter.items():
        accession = min(accessions, key=lambda value: (_stable_seed(f"positive:{value}"), value))
        representatives.append((submitter, accession))
    representatives.sort(key=lambda item: (_stable_seed(f"submitter:{item[0]}"), item[0]))
    positives = [accession for _, accession in representatives[:8]]
    if len(positives) != 8:
        raise RuntimeError("V18 requires eight unused HDE04 submitter representatives")

    neighborhoods = set(panel["neighborhoods"]["HDE04"]["members"]) | set(panel["neighborhoods"]["HDE06"]["members"])
    distance = {
        label: {row["accession"]: float(row["sketch_distance"]) for row in panel["neighborhoods"][label]["ranking"]}
        for label in ("HDE04", "HDE06")
    }
    negatives = [accession for accession in rows if accession not in neighborhoods and accession not in used and accession != BACKGROUND_ACCESSION]
    negatives.sort(key=lambda accession: (min(distance[label][accession] for label in distance), accession))
    negatives = negatives[:16]
    if len(negatives) != 16:
        raise RuntimeError("V18 requires sixteen unused outside-neighborhood genomes")

    output = []
    for accession in positives:
        output.append({"source_type": "synthetic_independent", "accession": accession, "truth_label": "HDE04", "category": "independent_positive", "technical_libraries": 4})
    for accession in negatives:
        output.append({"source_type": "synthetic_independent", "accession": accession, "truth_label": None, "category": "independent_negative", "technical_libraries": 2})
    return output


def _real_truth(identity: dict) -> list[dict]:
    by_run = {row["run_accession"]: row for row in identity["runs"]}
    output = []
    for run, frozen in REAL_RUNS.items():
        row = by_run[run]
        if not row["all_pass"] or row["target_assembly"] != frozen["assembly"]:
            raise RuntimeError(f"Real-run identity gate changed: {run}")
        output.append(
            {
                "source_type": "real_modality_control",
                "run_accession": run,
                "accession": frozen["assembly"],
                "truth_label": frozen["truth_label"],
                "category": "real_positive" if frozen["truth_label"] else "real_negative",
                "coverage": frozen["coverage"],
                "total_pairs": frozen["total_pairs"],
                "r1": f"data/v12a3/reads/{run}_1.fastq.gz",
                "r2": f"data/v12a3/reads/{run}_2.fastq.gz",
                "technical_libraries": 1,
            }
        )
    return output


def prepare_panel(refresh: bool = False) -> dict:
    if PANEL_PATH.exists() and not refresh:
        return json.loads(PANEL_PATH.read_text())
    panel = json.loads(V7_PANEL_PATH.read_text())
    tables = _read_v14_json_gz(V7_TABLES_PATH)
    v14_signatures = _read_json_gz(V14_SIGNATURES_PATH)
    identity = json.loads(V12A3_IDENTITY_PATH.read_text())
    v17 = json.loads(V17_SUMMARY_PATH.read_text())
    if not v17["envelope_confirmed"] or v17["production_contract"]["caller_id"] != "sparse_o8_t8_c050":
        raise RuntimeError("V18 requires confirmed V17 production contract")
    truth_rows = _select_synthetic(panel) + _real_truth(identity)
    truth_rows.sort(key=lambda row: (_stable_seed(f"blind:{row.get('accession')}:{row.get('run_accession', '')}"), row.get("run_accession", row["accession"])))
    for index, row in enumerate(truth_rows):
        row["blind_id"] = _blind_id(row["source_type"], index, row.get("run_accession", row["accession"]))
        row["blind_fold_id"] = f"blind_fold_{row['blind_id']}"

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    truth = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v18_sealed_truth",
        "status": "sealed_before_blind_library_generation",
        "seed": SEED,
        "rows": truth_rows,
    }
    _write_json(TRUTH_PATH, truth)
    commitment = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v18_truth_commitment",
        "status": "committed_before_blind_library_generation",
        "truth_sha256": file_sha256(TRUTH_PATH),
        "blind_units": len(truth_rows),
        "primary_positive_units": sum(row["category"] == "independent_positive" for row in truth_rows),
        "primary_negative_units": sum(row["category"] == "independent_negative" for row in truth_rows),
        "real_modality_units": sum(row["source_type"] == "real_modality_control" for row in truth_rows),
    }
    _write_json(COMMITMENT_PATH, commitment)

    anchors, combined, matrix = _candidate_matrix(panel, tables)
    signatures = {"schema_version": 1, "experiment": "kmer_sphere_v18_blind_fold_signatures", "folds": {}}
    v14_folds = {key: value for key, value in v14_signatures["folds"].items()}
    v14_contract = json.loads(V14_CONTRACT_PATH.read_text())
    v14_fold_by_accession = {row["test_accession"]: row["fold_id"] for row in v14_contract["folds"]}
    for number, row in enumerate(truth_rows, start=1):
        if row["source_type"] == "synthetic_independent":
            fold = _fold_signatures(panel, anchors, combined, matrix, {row["accession"]})
            signatures["folds"][row["blind_fold_id"]] = {"excluded_accessions": [row["accession"]], "signatures": fold}
        else:
            source_fold = v14_fold_by_accession[row["accession"]]
            signatures["folds"][row["blind_fold_id"]] = v14_folds[source_fold]
        print(f"[V18 blind signature {number:02d}/{len(truth_rows)}] {row['blind_id']}", flush=True)
    _write_json_gz(SIGNATURES_PATH, signatures)

    public_rows = [
        {
            "blind_id": row["blind_id"],
            "blind_fold_id": row["blind_fold_id"],
            "source_type": row["source_type"],
            "technical_libraries": row["technical_libraries"],
        }
        for row in truth_rows
    ]
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v18_blind_panel",
        "status": "frozen_before_blind_library_generation",
        "issue": "https://github.com/bioinfo-truth/helixatlas/issues/6",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {key: file_sha256(value) for key, value in _source_paths().items()},
        "truth_commitment_sha256": file_sha256(COMMITMENT_PATH),
        "blind_signatures_sha256": file_sha256(SIGNATURES_PATH),
        "caller": v17["production_contract"],
        "blind_units": public_rows,
        "gates": {
            "independent_positive_successes": 8,
            "independent_positive_wilson_lower": 0.65,
            "independent_negative_successes": 16,
            "independent_negative_wilson_lower": 0.80,
            "real_positive_successes": 2,
            "real_negative_false_calls": 0,
            "maximum_peak_rss_gb": MAX_RSS_GB,
        },
    }
    _write_json(PANEL_PATH, payload)
    return payload


def _verify_panel(panel: dict) -> None:
    if panel["status"] != "frozen_before_blind_library_generation":
        raise RuntimeError("V18 panel is not frozen")
    for key, path in _source_paths().items():
        if panel["source_artifacts"][key] != file_sha256(path):
            raise RuntimeError(f"V18 source changed: {path}")
    if panel["truth_commitment_sha256"] != file_sha256(COMMITMENT_PATH) or panel["blind_signatures_sha256"] != file_sha256(SIGNATURES_PATH):
        raise RuntimeError("V18 commitment or signatures changed")


def _subsample_real(row: dict, library_id: str, needed: int) -> dict:
    rng = np.random.default_rng(_stable_seed(f"real-subsample:{library_id}"))
    selected = set(int(value) for value in rng.choice(int(row["total_pairs"]), size=needed, replace=False))
    r1_out = DATA_DIR / f"{library_id}_R1.fastq.gz"
    r2_out = DATA_DIR / f"{library_id}_R2.fastq.gz"
    written = 0
    observed_lengths = set()
    with gzip.open(row["r1"], "rt") as h1, gzip.open(row["r2"], "rt") as h2, gzip.open(r1_out, "wt", compresslevel=6) as o1, gzip.open(r2_out, "wt", compresslevel=6) as o2:
        pair_index = 0
        while True:
            first = [h1.readline() for _ in range(4)]
            second = [h2.readline() for _ in range(4)]
            if not first[0] and not second[0]:
                break
            if not all(first) or not all(second):
                raise RuntimeError(f"Truncated real FASTQ: {row['run_accession']}")
            if pair_index in selected:
                seq1, seq2 = first[1].strip(), second[1].strip()
                qual1, qual2 = first[3].strip(), second[3].strip()
                observed_lengths.update((len(seq1), len(seq2)))
                if min(len(seq1), len(seq2)) < READ_LENGTH:
                    raise RuntimeError(f"Real reads shorter than PE150: {row['run_accession']}")
                o1.write(first[0] + seq1[:READ_LENGTH] + "\n" + first[2] + qual1[:READ_LENGTH] + "\n")
                o2.write(second[0] + seq2[:READ_LENGTH] + "\n" + second[2] + qual2[:READ_LENGTH] + "\n")
                written += 1
            pair_index += 1
    if written != needed or pair_index != row["total_pairs"]:
        raise RuntimeError(f"Real FASTQ pair reconciliation failed: {row['run_accession']}")
    return {
        "library_id": library_id,
        "r1": str(r1_out),
        "r2": str(r2_out),
        "r1_sha256": file_sha256(r1_out),
        "r2_sha256": file_sha256(r2_out),
        "pairs": written,
        "original_read_lengths": sorted(observed_lengths),
        "right_trimmed_to": READ_LENGTH,
    }


def materialize_blind(shard_count: int = 1, shard_index: int | None = None, combine: bool = False) -> dict:
    started = time.perf_counter()
    panel = json.loads(PANEL_PATH.read_text())
    _verify_panel(panel)
    if combine:
        libraries = []
        resources = []
        for index in range(shard_count):
            part_path = DATA_DIR / f"blind_materialization_part{index}.json"
            part = json.loads(part_path.read_text())
            if part["panel_sha256"] != file_sha256(PANEL_PATH) or part["commitment_sha256"] != file_sha256(COMMITMENT_PATH):
                raise RuntimeError(f"V18 materialization shard {index} changed")
            libraries.extend(part["libraries"])
            resources.append(part["resource"])
        if len({row["library_id"] for row in libraries}) != len(libraries):
            raise RuntimeError("Duplicate V18 blind libraries across shards")
        libraries.sort(key=lambda item: (_stable_seed(f"blind-run:{item['library_id']}"), item["library_id"]))
        for order, row in enumerate(libraries):
            row["run_order"] = order
        payload = {
            "schema_version": 1,
            "experiment": "kmer_sphere_v18_blind_scan_contract",
            "status": "frozen_before_blind_scan",
            "panel_sha256": file_sha256(PANEL_PATH),
            "commitment_sha256": file_sha256(COMMITMENT_PATH),
            "signatures_sha256": file_sha256(SIGNATURES_PATH),
            "caller": BASELINE_CALLER,
            "libraries": libraries,
            "resource": {
                "parallel_materialization_seconds": max(row["elapsed_seconds"] for row in resources),
                "shard_elapsed_seconds": [row["elapsed_seconds"] for row in resources],
                "peak_rss_gb": max(row["peak_rss_gb"] for row in resources),
            },
        }
        _write_json(SCAN_CONTRACT_PATH, payload)
        return payload
    if shard_index is not None and not 0 <= shard_index < shard_count:
        raise ValueError("shard-index must be within shard-count")
    commitment = json.loads(COMMITMENT_PATH.read_text())
    if file_sha256(TRUTH_PATH) != commitment["truth_sha256"]:
        raise RuntimeError("V18 sealed truth does not match commitment")
    truth = json.loads(TRUTH_PATH.read_text())
    catalog = json.loads(V7_PANEL_PATH.read_text())
    rows_by_accession = {row["accession"]: row for row in catalog["assemblies"]}
    signatures = _read_json_gz(SIGNATURES_PATH)
    sizes = {accession: int(row.get("observed_genome_bp") or row["genome_size"]) for accession, row in rows_by_accession.items()}
    libraries = []
    truth_rows = list(enumerate(truth["rows"]))
    if shard_index is not None:
        truth_rows = [(index, row) for index, row in truth_rows if index % shard_count == shard_index]
    for number, (_, row) in enumerate(truth_rows, start=1):
        fold_signatures = signatures["folds"][row["blind_fold_id"]]["signatures"]
        if row["source_type"] == "synthetic_independent":
            replicates = row["technical_libraries"]
            for replicate in range(replicates):
                library_id = f"{row['blind_id']}__L{replicate}"
                if row["truth_label"]:
                    components = [_component(row["accession"], 0.5, sizes), _component(BACKGROUND_ACCESSION, 9.5, sizes)]
                    category = "blind_synthetic"
                else:
                    components = [_component(row["accession"], 10.0, sizes)]
                    category = "blind_synthetic"
                design = {
                    "library_id": library_id,
                    "fold_id": row["blind_fold_id"],
                    "category": category,
                    "test_accession": row["accession"],
                    "truth_label": row["truth_label"],
                    "target_depth": 0.5 if row["truth_label"] else 0.0,
                    "context": "outside_background" if row["truth_label"] else "strict_negative_10x",
                    "technical_replicate": replicate,
                    "seed": _stable_seed(f"blind-library:{library_id}"),
                    "error_rate": 0.002,
                    "components": components,
                    "uniform_pairs": sum(round(item["coverage"] * sizes[item["accession"]] / (2 * READ_LENGTH)) for item in components),
                    "expected_labels": [],
                    "control": None,
                    "v14_target_reference": None,
                    "run_order": len(libraries),
                }
                materialized = _materialize_one(design, rows_by_accession, fold_signatures, BASELINE_CALLER, DATA_DIR)
                artifact = materialized["artifacts"]
                libraries.append({"library_id": library_id, "blind_id": row["blind_id"], "blind_fold_id": row["blind_fold_id"], "source_type": row["source_type"], "r1": artifact["r1"], "r2": artifact["r2"], "r1_sha256": artifact["r1_sha256"], "r2_sha256": artifact["r2_sha256"], "pairs": materialized["parsed_pairs"]})
        else:
            needed = round(float(row["coverage"]) * sizes[row["accession"]] / (2 * READ_LENGTH))
            library_id = f"{row['blind_id']}__REAL"
            artifact = _subsample_real(row, library_id, needed)
            libraries.append({**artifact, "blind_id": row["blind_id"], "blind_fold_id": row["blind_fold_id"], "source_type": row["source_type"]})
        print(f"[V18 blind shard {shard_index if shard_index is not None else 0} materialize {number:02d}/{len(truth_rows)}] {row['blind_id']}", flush=True)
    if shard_index is not None:
        payload = {
            "schema_version": 1,
            "experiment": "kmer_sphere_v18_blind_materialization_shard",
            "status": "complete_shard",
            "shard_count": shard_count,
            "shard_index": shard_index,
            "panel_sha256": file_sha256(PANEL_PATH),
            "commitment_sha256": file_sha256(COMMITMENT_PATH),
            "libraries": libraries,
            "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": _peak_rss_gb()},
        }
        _write_json(DATA_DIR / f"blind_materialization_part{shard_index}.json", payload)
        return payload
    libraries.sort(key=lambda item: (_stable_seed(f"blind-run:{item['library_id']}"), item["library_id"]))
    for order, row in enumerate(libraries):
        row["run_order"] = order
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v18_blind_scan_contract",
        "status": "frozen_before_blind_scan",
        "panel_sha256": file_sha256(PANEL_PATH),
        "commitment_sha256": file_sha256(COMMITMENT_PATH),
        "signatures_sha256": file_sha256(SIGNATURES_PATH),
        "caller": BASELINE_CALLER,
        "libraries": libraries,
        "resource": {"materialization_elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": _peak_rss_gb()},
    }
    _write_json(SCAN_CONTRACT_PATH, payload)
    return payload


BASELINE_CALLER = {
    "candidate_id": "sparse_o8_t8_c050",
    "mode": "sparse_cross_anchor",
    "minimum_occupied_anchors": 8,
    "minimum_total_phased_fragments": 8,
    "maximum_single_anchor_fraction": 0.5,
}


def scan_blind() -> dict:
    started = time.perf_counter()
    panel = json.loads(PANEL_PATH.read_text())
    _verify_panel(panel)
    contract = json.loads(SCAN_CONTRACT_PATH.read_text())
    if contract["status"] != "frozen_before_blind_scan" or contract["panel_sha256"] != file_sha256(PANEL_PATH) or contract["signatures_sha256"] != file_sha256(SIGNATURES_PATH):
        raise RuntimeError("V18 blind scan contract is not frozen")
    signatures = _read_json_gz(SIGNATURES_PATH)
    rows = []
    for number, design in enumerate(sorted(contract["libraries"], key=lambda row: row["run_order"]), start=1):
        if file_sha256(Path(design["r1"])) != design["r1_sha256"] or file_sha256(Path(design["r2"])) != design["r2_sha256"]:
            raise RuntimeError(f"Blind FASTQ changed: {design['library_id']}")
        fold = signatures["folds"][design["blind_fold_id"]]["signatures"]
        branch_index = _marker_index({"signatures": fold})
        counts = np.zeros(len(branch_index[3]), dtype=np.int64)
        parsed = 0
        for batch in _iter_fastq_pairs(Path(design["r1"]), Path(design["r2"])):
            sequence = "".join(r1 + "N" + r2 + "N" for r1, r2 in batch)
            from kmer_sphere_v9_fastq_audit import scan_pairs
            counts += scan_pairs(batch, branch_index)
            parsed += len(batch)
        indexes = {label: [i for i, key in enumerate(branch_index[3]) if key[0] == label] for label in ("HDE04", "HDE06")}
        metrics = {label: evidence_metrics(counts[value]) for label, value in indexes.items()}
        rows.append({"library_id": design["library_id"], "blind_id": design["blind_id"], "blind_fold_id": design["blind_fold_id"], "source_type": design["source_type"], "run_order": design["run_order"], "parsed_pairs": parsed, "expected_pairs": design["pairs"], "calls": candidate_calls(metrics, BASELINE_CALLER), "metrics": metrics})
        print(f"[V18 blind scan {number:02d}/{len(contract['libraries'])}] {design['library_id']}", flush=True)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v18_blind_calls",
        "status": "complete_before_truth_reveal",
        "panel_sha256": file_sha256(PANEL_PATH),
        "scan_contract_sha256": file_sha256(SCAN_CONTRACT_PATH),
        "truth_commitment_sha256": file_sha256(COMMITMENT_PATH),
        "libraries": rows,
        "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": _peak_rss_gb()},
    }
    _write_json(BLIND_CALLS_PATH, payload)
    return payload


def _wilson(successes: int, total: int, z: float = 1.96) -> list[float]:
    p = successes / total
    denominator = 1 + z * z / total
    center = (p + z * z / (2 * total)) / denominator
    half = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total)) / denominator
    return [max(0.0, center - half), min(1.0, center + half)]


def _plot(payload: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(14.8, 4.5))
    primary = payload["primary"]
    axes[0].bar(["positive\nsensitivity", "negative\nspecificity"], [primary["positive_successes"] / primary["positive_units"], primary["negative_successes"] / primary["negative_units"]], color=["#4c78a8", "#4c956c"])
    axes[0].errorbar([0, 1], [1, 1], yerr=[[1-primary["positive_wilson95"][0], 1-primary["negative_wilson95"][0]], [0, 0]], fmt="none", color="#333333", capsize=4)
    axes[0].set(ylim=(0, 1.08), ylabel="genome-level fraction", title="Independent synthetic blind panel")
    modality = payload["real_modality"]
    axes[1].bar(["HDE06\npositive", "outside\nnegative"], [modality["positive_successes"], modality["negative_successes"]], color=["#c45230", "#6c757d"])
    axes[1].set(ylabel="successful real-read units", title="Public real-read controls")
    gates = payload["gates"]
    axes[2].bar(range(len(gates)), [int(row["pass"]) for row in gates.values()], color=["#4c956c" if row["pass"] else "#c45230" for row in gates.values()])
    axes[2].set_xticks(range(len(gates)), [str(i + 1) for i in range(len(gates))])
    axes[2].set(ylim=(0, 1.15), yticks=[0, 1], yticklabels=["fail", "pass"], title="Frozen blind-validation gates")
    figure.suptitle("V18 concealed-truth validation")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def reveal() -> dict:
    panel = json.loads(PANEL_PATH.read_text())
    _verify_panel(panel)
    commitment = json.loads(COMMITMENT_PATH.read_text())
    if file_sha256(TRUTH_PATH) != commitment["truth_sha256"]:
        raise RuntimeError("V18 truth reveal does not match commitment")
    truth = json.loads(TRUTH_PATH.read_text())
    blind = json.loads(BLIND_CALLS_PATH.read_text())
    if blind["status"] != "complete_before_truth_reveal" or blind["truth_commitment_sha256"] != file_sha256(COMMITMENT_PATH):
        raise RuntimeError("V18 blind calls are not frozen before reveal")
    truth_by_id = {row["blind_id"]: row for row in truth["rows"]}
    calls_by_id: dict[str, list[dict]] = defaultdict(list)
    for row in blind["libraries"]:
        calls_by_id[row["blind_id"]].append(row)
    units = []
    for blind_id, truth_row in truth_by_id.items():
        rows = calls_by_id[blind_id]
        if truth_row["category"] == "independent_positive":
            call_count = sum(truth_row["truth_label"] in row["calls"] for row in rows)
            success = call_count >= 3
        elif truth_row["category"] == "independent_negative":
            call_count = sum(len(row["calls"]) for row in rows)
            success = call_count == 0
        elif truth_row["category"] == "real_positive":
            call_count = sum(truth_row["truth_label"] in row["calls"] for row in rows)
            success = call_count == 1
        else:
            call_count = sum(len(row["calls"]) for row in rows)
            success = call_count == 0
        units.append({"blind_id": blind_id, "source_type": truth_row["source_type"], "accession": truth_row["accession"], "run_accession": truth_row.get("run_accession"), "category": truth_row["category"], "truth_label": truth_row["truth_label"], "libraries": len(rows), "call_count": call_count, "calls": [row["calls"] for row in rows], "success": success})
    positives = [row for row in units if row["category"] == "independent_positive"]
    negatives = [row for row in units if row["category"] == "independent_negative"]
    real_pos = [row for row in units if row["category"] == "real_positive"]
    real_neg = [row for row in units if row["category"] == "real_negative"]
    pos_success = sum(row["success"] for row in positives)
    neg_success = sum(row["success"] for row in negatives)
    pos_wilson = _wilson(pos_success, len(positives))
    neg_wilson = _wilson(neg_success, len(negatives))
    real_pos_success = sum(row["success"] for row in real_pos)
    real_neg_false = sum(not row["success"] for row in real_neg)
    peak = max(blind["resource"]["peak_rss_gb"], json.loads(SCAN_CONTRACT_PATH.read_text())["resource"]["peak_rss_gb"])
    gate_values = {
        "independent_positive_successes": (pos_success, 8, pos_success == 8),
        "independent_positive_wilson_lower": (pos_wilson[0], 0.65, pos_wilson[0] >= 0.65),
        "independent_negative_successes": (neg_success, 16, neg_success == 16),
        "independent_negative_wilson_lower": (neg_wilson[0], 0.80, neg_wilson[0] >= 0.80),
        "real_positive_successes": (real_pos_success, 2, real_pos_success == 2),
        "real_negative_false_calls": (real_neg_false, 0, real_neg_false == 0),
        "fastq_pair_mismatches": (sum(row["parsed_pairs"] != row["expected_pairs"] for row in blind["libraries"]), 0, all(row["parsed_pairs"] == row["expected_pairs"] for row in blind["libraries"])),
        "peak_rss_gb": (peak, MAX_RSS_GB, peak < MAX_RSS_GB),
    }
    gates = {key: {"value": value, "threshold": threshold, "pass": passed} for key, (value, threshold, passed) in gate_values.items()}
    passed = all(row["pass"] for row in gates.values())
    revealed = {"schema_version": 1, "experiment": "kmer_sphere_v18_revealed_truth", "status": "revealed_after_blind_calls_frozen", "truth_sha256": commitment["truth_sha256"], "blind_calls_sha256": file_sha256(BLIND_CALLS_PATH), "units": units}
    _write_json(REVEALED_TRUTH_PATH, revealed)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v18_blind_validation",
        "status": "complete",
        "issue": panel["issue"],
        "panel_sha256": file_sha256(PANEL_PATH),
        "commitment_sha256": file_sha256(COMMITMENT_PATH),
        "scan_contract_sha256": file_sha256(SCAN_CONTRACT_PATH),
        "blind_calls_sha256": file_sha256(BLIND_CALLS_PATH),
        "revealed_truth_sha256": file_sha256(REVEALED_TRUTH_PATH),
        "primary": {"positive_units": len(positives), "positive_successes": pos_success, "positive_wilson95": pos_wilson, "negative_units": len(negatives), "negative_successes": neg_success, "negative_wilson95": neg_wilson},
        "real_modality": {"positive_units": len(real_pos), "positive_successes": real_pos_success, "negative_units": len(real_neg), "negative_successes": sum(row["success"] for row in real_neg), "insert_size_verified": False},
        "gates": gates,
        "all_pass": passed,
        "decision": {"blind_validation_pass": passed, "advance_to_productionization": passed, "caller_or_envelope_changed": False},
        "units": units,
        "limitations": ["No new independent HDE06 genome exists in the frozen public catalog; HDE06 evidence uses real-read modality controls from previously evaluated genomes.", "Real-read insert size is unverified and is reported separately from the V17 primary envelope.", "Eight positives and sixteen negatives yield wide Wilson intervals despite perfect point estimates if all pass."],
    }
    _write_json(RESULT_PATH, payload)
    _plot(payload, FIGURE_PATH)
    print(json.dumps({"all_pass": passed, "primary_positive": f"{pos_success}/{len(positives)}", "primary_negative": f"{neg_success}/{len(negatives)}", "real_positive": f"{real_pos_success}/{len(real_pos)}", "real_negative_false": real_neg_false}, indent=2))
    return payload


def main() -> None:
    args = parse_args()
    if args.prepare_panel:
        prepare_panel(args.refresh_panel)
    elif args.materialize_blind:
        materialize_blind(args.shard_count, args.shard_index, args.combine_materialized)
    elif args.scan_blind:
        scan_blind()
    elif args.reveal:
        reveal()
    else:
        raise SystemExit("Choose one V18 stage")


if __name__ == "__main__":
    main()
