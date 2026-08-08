"""V15b development/heldout test of branch-to-flank read-pair continuity."""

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

from kmer_sphere_v6_identity_audit import (
    MARKER_K,
    _write_json,
    canonical_codes_with_positions,
    file_sha256,
    load_fasta,
)
from kmer_sphere_v7_neighborhood_audit import (
    MIN_CORE_PREVALENCE,
    MIN_SUBMITTER_SUPPORT,
    TARGETS,
    _peak_rss_gb,
    marker_copy_counts,
)
from kmer_sphere_v8_read_validation import READ_LENGTH, _marker_index
from kmer_sphere_v8b_aggregation import candidate_calls, evidence_metrics
from kmer_sphere_v9_fastq_audit import _iter_fastq_pairs


SEED = 20260806
V7_PANEL_PATH = Path("results/kmer_sphere_v7_neighborhood_panel.json")
V14_CONTRACT_PATH = Path("results/kmer_sphere_v14_genome_holdout_contract.json")
V14_SIGNATURES_PATH = Path("results/kmer_sphere_v14_genome_holdout_signatures.json.gz")
V15A_CONTRACT_PATH = Path("results/kmer_sphere_v15a_materialized_holdout_contract.json")
V15A_RESULT_PATH = Path("results/kmer_sphere_v15a_materialized_holdout_validation.json")
CONTRACT_PATH = Path("results/kmer_sphere_v15b_flank_contract.json")
MARKERS_PATH = Path("results/kmer_sphere_v15b_flank_markers.json.gz")
DEVELOPMENT_PATH = Path("results/kmer_sphere_v15b_development.json")
SELECTION_PATH = Path("results/kmer_sphere_v15b_selection.json")
HELDOUT_PATH = Path("results/kmer_sphere_v15b_heldout.json")
FIGURE_PATH = Path("results/kmer_sphere_v15b_flank_summary.png")
PREREGISTRATION = "docs/kmer-sphere-v15b-flank-continuity-preregistration.md"
FLANK_BP = 150
MIN_FLANK_MARKERS = 5
MAX_RSS_GB = 16.0

DEVELOPMENT_POSITIVES = {
    "HDE04": ("GCF_026095235.1", "GCF_902399905.1"),
    "HDE06": ("GCF_019127575.1", "GCF_016803185.1"),
}
HELDOUT_POSITIVES = {
    "HDE04": ("GCF_002224675.1", "GCF_054890165.1"),
    "HDE06": ("GCF_016803255.1", "GCF_051861805.1"),
}
DEVELOPMENT_NEGATIVES = ("GCF_003459305.1", "GCF_003467935.1")
HELDOUT_NEGATIVES = ("GCF_003463005.1", "GCF_009494395.1")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--refresh-contract", action="store_true")
    parser.add_argument("--build-markers", action="store_true")
    parser.add_argument("--development-only", action="store_true")
    parser.add_argument("--summarize-existing", action="store_true")
    parser.add_argument("--contract", type=Path, default=CONTRACT_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    return parser.parse_args()


def _read_json_gz(path: Path) -> dict:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def _write_json_gz(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", compresslevel=9) as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def candidate_grid() -> list[dict]:
    candidates = []
    for occupied in (4, 5, 6):
        for total in (5, 6, 8):
            for per_side in (1, 2):
                for union in (3, 4):
                    candidates.append(
                        {
                            "candidate_id": f"flank_o{occupied}_t{total}_s{per_side}_u{union}",
                            "mode": "baseline_or_flank_rescue",
                            "minimum_occupied_anchors": occupied,
                            "minimum_total_phased_fragments": total,
                            "maximum_single_anchor_fraction": 0.5,
                            "minimum_left_linked_anchors": per_side,
                            "minimum_right_linked_anchors": per_side,
                            "minimum_linked_union_anchors": union,
                        }
                    )
    return candidates


def _partition_map() -> dict[str, str]:
    output = {}
    for partition, groups, negatives in (
        ("development", DEVELOPMENT_POSITIVES, DEVELOPMENT_NEGATIVES),
        ("heldout", HELDOUT_POSITIVES, HELDOUT_NEGATIVES),
    ):
        for accessions in groups.values():
            output.update({accession: partition for accession in accessions})
        output.update({accession: partition for accession in negatives})
    return output


def _verify_sources(contract: dict) -> None:
    sources = {
        "v7_panel_sha256": V7_PANEL_PATH,
        "v14_contract_sha256": V14_CONTRACT_PATH,
        "v14_signatures_sha256": V14_SIGNATURES_PATH,
        "v15a_contract_sha256": V15A_CONTRACT_PATH,
        "v15a_result_sha256": V15A_RESULT_PATH,
    }
    if contract["status"] != "frozen_before_v15b_flank_outcomes":
        raise RuntimeError("V15b contract is not frozen")
    for key, path in sources.items():
        if contract["source_artifacts"][key] != file_sha256(path):
            raise RuntimeError(f"Frozen V15b source changed: {path}")


def prepare_contract(path: Path = CONTRACT_PATH, refresh: bool = False) -> dict:
    if path.exists() and not refresh:
        return json.loads(path.read_text())
    v15a = json.loads(V15A_RESULT_PATH.read_text())
    partitions = _partition_map()
    libraries = []
    for row in v15a["libraries"]:
        accession = row["test_accession"]
        if accession not in partitions:
            continue
        libraries.append(
            {
                "library_id": row["library_id"],
                "fold_id": row["fold_id"],
                "partition": partitions[accession],
                "category": row["category"],
                "test_accession": accession,
                "truth_label": row["truth_label"],
                "target_depth": row["target_depth"],
                "context": row["context"],
                "technical_replicate": row["technical_replicate"],
                "r1": row["artifacts"]["r1"],
                "r2": row["artifacts"]["r2"],
                "r1_sha256": row["artifacts"]["r1_sha256"],
                "r2_sha256": row["artifacts"]["r2_sha256"],
            }
        )
    libraries.sort(key=lambda row: row["library_id"])
    baseline = v15a["caller"]
    if baseline["candidate_id"] != "sparse_o8_t8_c050":
        raise RuntimeError("V15b requires sparse_o8_t8_c050")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15b_flank_continuity",
        "status": "frozen_before_v15b_flank_outcomes",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {
            "v7_panel_sha256": file_sha256(V7_PANEL_PATH),
            "v14_contract_sha256": file_sha256(V14_CONTRACT_PATH),
            "v14_signatures_sha256": file_sha256(V14_SIGNATURES_PATH),
            "v15a_contract_sha256": file_sha256(V15A_CONTRACT_PATH),
            "v15a_result_sha256": file_sha256(V15A_RESULT_PATH),
        },
        "experimental_unit": "genome; FASTQ seeds and contexts are nested repeated measurements",
        "split": {
            "development_positives": {k: list(v) for k, v in DEVELOPMENT_POSITIVES.items()},
            "heldout_positives": {k: list(v) for k, v in HELDOUT_POSITIVES.items()},
            "development_negatives": list(DEVELOPMENT_NEGATIVES),
            "heldout_negatives": list(HELDOUT_NEGATIVES),
            "mode": "label- and known-difficulty-stratified freeze",
        },
        "feature": {
            "marker_k": MARKER_K,
            "flank_bp_per_side": FLANK_BP,
            "minimum_core_prevalence": MIN_CORE_PREVALENCE,
            "minimum_submitter_support": MIN_SUBMITTER_SUPPORT,
            "source_copy_number": 1,
            "minimum_markers_per_side": MIN_FLANK_MARKERS,
            "outside_neighborhood_absence_required": False,
            "link_definition": "same read pair and anchor contains >=1 branch marker and >=1 side-specific flank marker",
        },
        "baseline": baseline,
        "selection": {
            "primary": "maximize development correct target-label calls at 0.25x",
            "eligibility": [
                "zero development target calls at 0x",
                "zero calls in development strict negatives",
                "retain every baseline development target call at 0.5x",
            ],
            "tie_break": ["occupied", "total", "per_side", "union", "candidate_id"],
        },
        "heldout_gates": {
            "minimum_added_correct_0.25x_seed_calls": 1,
            "zero_target_calls_at_0x": 0,
            "strict_negative_false_calls": 0,
            "half_x_target_misses": 0,
            "branch_count_mismatches": 0,
            "maximum_peak_rss_gb": MAX_RSS_GB,
        },
        "candidates": candidate_grid(),
        "libraries": libraries,
    }
    _write_json(path, payload)
    return payload


def _candidate_flanks(panel: dict, signatures_payload: dict, fold_ids: list[str]):
    rows_by_accession = {row["accession"]: row for row in panel["assemblies"]}
    source_by_label = {label: accession for accession, label in TARGETS.items()}
    source_fastas = {}
    for label, accession in source_by_label.items():
        ids, sequences = load_fasta(Path(rows_by_accession[accession]["fasta_path"]))
        source_fastas[label] = (ids, sequences)
    mapping: dict[int, list[tuple[str, str, str]]] = defaultdict(list)
    candidate_rows = {}
    seen_anchors = set()
    for fold_id in fold_ids:
        for label, anchors in signatures_payload["folds"][fold_id]["signatures"].items():
            _, sequences = source_fastas[label]
            for anchor in anchors:
                key = (label, anchor["anchor_id"])
                if key in seen_anchors:
                    continue
                seen_anchors.add(key)
                sequence = sequences[anchor["contig_index"]]
                if anchor["start"] < FLANK_BP or anchor["end"] + FLANK_BP > len(sequence):
                    continue
                sides = {
                    "left": sequence[anchor["start"] - FLANK_BP : anchor["start"]],
                    "right": sequence[anchor["end"] : anchor["end"] + FLANK_BP],
                }
                candidate_rows[key] = {}
                for side, flank in sides.items():
                    codes, positions = canonical_codes_with_positions(flank, MARKER_K)
                    codes = np.unique(codes)
                    candidate_rows[key][side] = codes
                    for code in codes:
                        mapping[int(code)].append((label, anchor["anchor_id"], side))
    unique_codes = np.asarray(sorted(mapping), dtype=np.uint64)
    return candidate_rows, mapping, unique_codes


def build_markers(contract_path: Path = CONTRACT_PATH, path: Path = MARKERS_PATH) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    _verify_sources(contract)
    panel = json.loads(V7_PANEL_PATH.read_text())
    signatures_payload = _read_json_gz(V14_SIGNATURES_PATH)
    fold_ids = sorted({row["fold_id"] for row in contract["libraries"]})
    candidates, mapping, combined = _candidate_flanks(panel, signatures_payload, fold_ids)
    matrix = np.empty((len(panel["assemblies"]), len(combined)), dtype=np.uint8)
    for index, row in enumerate(panel["assemblies"]):
        _, sequences = load_fasta(Path(row["fasta_path"]))
        matrix[index] = np.minimum(marker_copy_counts(combined, sequences), 255)
        if (index + 1) % 50 == 0:
            print(f"[V15b flank candidate scan {index + 1:03d}/{len(matrix)}]", flush=True)
    row_index = {row["accession"]: i for i, row in enumerate(panel["assemblies"])}
    rows_by_accession = {row["accession"]: row for row in panel["assemblies"]}
    neighborhoods = {
        label: set(panel["neighborhoods"][label]["members"])
        for label in ("HDE04", "HDE06")
    }
    source_by_label = {label: accession for accession, label in TARGETS.items()}
    folds = {}
    audits = []
    for fold_id in fold_ids:
        signature_fold = signatures_payload["folds"][fold_id]
        excluded = set(signature_fold["excluded_accessions"])
        branch_codes = {
            int(marker["code"])
            for anchors in signature_fold["signatures"].values()
            for anchor in anchors
            for marker in anchor["markers"]
        }
        fold_signatures = {}
        for label, branch_anchors in signature_fold["signatures"].items():
            core = [
                accession for accession in neighborhoods[label] - excluded
                if rows_by_accession[accession]["quality_class"] == "core_reference_quality"
            ]
            member_indexes = np.asarray([row_index[a] for a in core], dtype=int)
            prevalence = (matrix[member_indexes] > 0).sum(axis=0)
            minimum = math.ceil(MIN_CORE_PREVALENCE * len(core))
            submitter_support = np.zeros(len(combined), dtype=np.uint16)
            for submitter in sorted({rows_by_accession[a]["submitter"] for a in core}):
                indexes = [row_index[a] for a in core if rows_by_accession[a]["submitter"] == submitter]
                submitter_support += np.any(matrix[indexes] > 0, axis=0)
            source_single = matrix[row_index[source_by_label[label]]] == 1
            robust = set(
                int(x) for x in combined[
                    source_single
                    & (prevalence >= minimum)
                    & (submitter_support >= MIN_SUBMITTER_SUPPORT)
                ]
            )
            output = []
            for anchor in branch_anchors:
                key = (label, anchor["anchor_id"])
                if key not in candidates:
                    continue
                retained = {}
                for side in ("left", "right"):
                    retained[side] = sorted(
                        int(code) for code in candidates[key][side]
                        if int(code) in robust
                        and int(code) not in branch_codes
                        and len(mapping[int(code)]) == 1
                    )
                if min(map(len, retained.values())) < MIN_FLANK_MARKERS:
                    continue
                output.append(
                    {
                        "anchor_id": anchor["anchor_id"],
                        "left_markers": retained["left"],
                        "right_markers": retained["right"],
                        "left_marker_count": len(retained["left"]),
                        "right_marker_count": len(retained["right"]),
                    }
                )
            fold_signatures[label] = output
            audits.append(
                {
                    "fold_id": fold_id,
                    "label": label,
                    "excluded_accessions": sorted(excluded),
                    "core_training_members": len(core),
                    "minimum_member_support": minimum,
                    "flank_callable_anchors": len(output),
                    "minimum_left_markers": min((x["left_marker_count"] for x in output), default=0),
                    "minimum_right_markers": min((x["right_marker_count"] for x in output), default=0),
                }
            )
        folds[fold_id] = {
            "excluded_accessions": sorted(excluded),
            "signatures": fold_signatures,
        }
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15b_training_only_flank_markers",
        "status": "complete_before_fastq_flank_scan",
        "contract_sha256": file_sha256(contract_path),
        "candidate_marker_count": len(combined),
        "folds": folds,
        "audit": audits,
        "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": _peak_rss_gb()},
    }
    _write_json_gz(path, payload)
    print(json.dumps({"candidate_markers": len(combined), "folds": len(folds), "path": str(path)}, indent=2))
    return payload


def _flank_index(signatures: dict, anchor_keys: list[tuple[str, str]]):
    anchor_index = {key: index for index, key in enumerate(anchor_keys)}
    rows = []
    for label, anchors in signatures.items():
        for anchor in anchors:
            index = anchor_index[(label, anchor["anchor_id"])]
            rows.extend((code, index, 0) for code in anchor["left_markers"])
            rows.extend((code, index, 1) for code in anchor["right_markers"])
    rows.sort()
    codes = np.asarray([x[0] for x in rows], dtype=np.uint64)
    if len(codes) != len(np.unique(codes)):
        raise RuntimeError("Flank codes are not uniquely assigned")
    return (
        codes,
        np.asarray([x[1] for x in rows], dtype=np.int32),
        np.asarray([x[2] for x in rows], dtype=np.int8),
    )


def scan_pairs_with_flanks(
    pairs: list[tuple[str, str]], branch_index: tuple, flank_index: tuple
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    branch_codes, branch_anchor, branch_island, anchor_keys = branch_index
    flank_codes, flank_anchor, flank_side = flank_index
    anchor_count = len(anchor_keys)
    zeros = np.zeros(anchor_count, dtype=np.int64)
    if not pairs:
        return zeros.copy(), zeros.copy(), zeros.copy()
    segment_length = 2 * READ_LENGTH + 2
    sequence = "".join(r1 + "N" + r2 + "N" for r1, r2 in pairs)
    codes, positions = canonical_codes_with_positions(sequence, MARKER_K)

    indexes = np.searchsorted(branch_codes, codes)
    valid = indexes < len(branch_codes)
    matched = valid.copy()
    matched[valid] = branch_codes[indexes[valid]] == codes[valid]
    if not matched.any():
        return zeros.copy(), zeros.copy(), zeros.copy()
    marker_indexes = indexes[matched]
    pair_indexes = positions[matched] // segment_length
    branch_groups = pair_indexes * anchor_count + branch_anchor[marker_indexes]
    branch_any = np.unique(branch_groups)
    island_base = int(branch_island.max()) + 1
    distinct = np.unique(branch_groups * island_base + branch_island[marker_indexes])
    groups, island_counts = np.unique(distinct // island_base, return_counts=True)
    supported_groups = groups[island_counts >= 2]
    branch_counts = np.bincount(supported_groups % anchor_count, minlength=anchor_count).astype(np.int64)

    findex = np.searchsorted(flank_codes, codes)
    fvalid = findex < len(flank_codes)
    fmatched = fvalid.copy()
    fmatched[fvalid] = flank_codes[findex[fvalid]] == codes[fvalid]
    if not fmatched.any():
        return branch_counts, zeros.copy(), zeros.copy()
    marker_indexes = findex[fmatched]
    pair_indexes = positions[fmatched] // segment_length
    flank_groups = pair_indexes * anchor_count + flank_anchor[marker_indexes]
    left_groups = np.unique(flank_groups[flank_side[marker_indexes] == 0])
    right_groups = np.unique(flank_groups[flank_side[marker_indexes] == 1])
    left_link = np.intersect1d(branch_any, left_groups, assume_unique=True)
    right_link = np.intersect1d(branch_any, right_groups, assume_unique=True)
    left_counts = np.bincount(left_link % anchor_count, minlength=anchor_count).astype(np.int64)
    right_counts = np.bincount(right_link % anchor_count, minlength=anchor_count).astype(np.int64)
    return branch_counts, left_counts, right_counts


def _metrics(counts: np.ndarray, left: np.ndarray, right: np.ndarray) -> dict:
    output = evidence_metrics(counts)
    left_mask = left > 0
    right_mask = right > 0
    output.update(
        {
            "left_linked_anchors": int(left_mask.sum()),
            "right_linked_anchors": int(right_mask.sum()),
            "linked_union_anchors": int((left_mask | right_mask).sum()),
            "bidirectionally_linked_anchors": int((left_mask & right_mask).sum()),
            "left_linked_pairs": int(left.sum()),
            "right_linked_pairs": int(right.sum()),
            "side_balance": float(min(left.sum(), right.sum()) / max(left.sum(), right.sum())) if max(left.sum(), right.sum()) else None,
        }
    )
    return output


def rescue_call(metrics: dict, candidate: dict) -> bool:
    concentration = metrics["maximum_single_anchor_fraction"]
    return (
        metrics["anchors_with_any_phased_fragment"] >= candidate["minimum_occupied_anchors"]
        and metrics["total_phased_fragments"] >= candidate["minimum_total_phased_fragments"]
        and concentration is not None
        and concentration <= candidate["maximum_single_anchor_fraction"]
        and metrics["left_linked_anchors"] >= candidate["minimum_left_linked_anchors"]
        and metrics["right_linked_anchors"] >= candidate["minimum_right_linked_anchors"]
        and metrics["linked_union_anchors"] >= candidate["minimum_linked_union_anchors"]
    )


def branch_relaxed_call(metrics: dict, candidate: dict) -> bool:
    """Matched ablation: apply the selected branch thresholds without flanks."""
    concentration = metrics["maximum_single_anchor_fraction"]
    return (
        metrics["anchors_with_any_phased_fragment"] >= candidate["minimum_occupied_anchors"]
        and metrics["total_phased_fragments"] >= candidate["minimum_total_phased_fragments"]
        and concentration is not None
        and concentration <= candidate["maximum_single_anchor_fraction"]
    )


def _calls(metrics_by_label: dict, baseline: dict, candidate: dict | None) -> tuple[list[str], list[str]]:
    baseline_calls = candidate_calls(metrics_by_label, baseline)
    calls = set(baseline_calls)
    if candidate:
        calls.update(label for label, metrics in metrics_by_label.items() if rescue_call(metrics, candidate))
    return sorted(baseline_calls), sorted(calls)


def _scan_partition(contract: dict, markers: dict, partition: str) -> list[dict]:
    v15a = json.loads(V15A_RESULT_PATH.read_text())
    v15a_index = {row["library_id"]: row for row in v15a["libraries"]}
    signature_payload = _read_json_gz(V14_SIGNATURES_PATH)
    rows = []
    designs = [row for row in contract["libraries"] if row["partition"] == partition]
    for number, design in enumerate(designs, start=1):
        fold_id = design["fold_id"]
        branch_signatures = signature_payload["folds"][fold_id]["signatures"]
        branch_index = _marker_index({"signatures": branch_signatures})
        flank_index = _flank_index(markers["folds"][fold_id]["signatures"], branch_index[3])
        counts = np.zeros(len(branch_index[3]), dtype=np.int64)
        left = np.zeros_like(counts)
        right = np.zeros_like(counts)
        parsed = 0
        for batch in _iter_fastq_pairs(Path(design["r1"]), Path(design["r2"])):
            b, l, r = scan_pairs_with_flanks(batch, branch_index, flank_index)
            counts += b
            left += l
            right += r
            parsed += len(batch)
        target_indexes = {
            label: [i for i, key in enumerate(branch_index[3]) if key[0] == label]
            for label in ("HDE04", "HDE06")
        }
        metrics = {
            label: _metrics(counts[indexes], left[indexes], right[indexes])
            for label, indexes in target_indexes.items()
        }
        baseline_calls, _ = _calls(metrics, contract["baseline"], None)
        old = v15a_index[design["library_id"]]
        rows.append(
            {
                **{k: design[k] for k in ("library_id", "fold_id", "partition", "category", "test_accession", "truth_label", "target_depth", "context", "technical_replicate")},
                "parsed_pairs": parsed,
                "branch_counts_exact": counts.tolist() == old["fastq_anchor_counts"],
                "differing_branch_counts": int(np.sum(counts != np.asarray(old["fastq_anchor_counts"]))),
                "baseline_calls": baseline_calls,
                "v15a_calls": old["fastq_calls"],
                "metrics": metrics,
            }
        )
        print(f"[V15b {partition} {number:02d}/{len(designs)}] {design['library_id']}", flush=True)
    return rows


def _candidate_outcome(rows: list[dict], candidate: dict) -> dict:
    evaluated = []
    for row in rows:
        baseline, calls = _calls(row["metrics"], BASELINE_SENTINEL, candidate)
        evaluated.append((row, baseline, calls))
    zero_false = sum(
        row["truth_label"] in calls
        for row, _, calls in evaluated
        if row["category"] == "positive_holdout" and float(row["target_depth"]) == 0
    )
    negative_false = sum(
        len(calls) for row, _, calls in evaluated if row["category"] == "strict_negative_holdout"
    )
    half_losses = sum(
        row["truth_label"] in baseline and row["truth_label"] not in calls
        for row, baseline, calls in evaluated
        if row["category"] == "positive_holdout" and float(row["target_depth"]) == 0.5
    )
    quarter_calls = sum(
        row["truth_label"] in calls
        for row, _, calls in evaluated
        if row["category"] == "positive_holdout" and float(row["target_depth"]) == 0.25
    )
    baseline_quarter = sum(
        row["truth_label"] in baseline
        for row, baseline, _ in evaluated
        if row["category"] == "positive_holdout" and float(row["target_depth"]) == 0.25
    )
    return {
        "candidate_id": candidate["candidate_id"],
        "quarter_x_target_calls": quarter_calls,
        "baseline_quarter_x_target_calls": baseline_quarter,
        "added_quarter_x_target_calls": quarter_calls - baseline_quarter,
        "zero_x_target_false_calls": zero_false,
        "strict_negative_false_calls": negative_false,
        "half_x_baseline_call_losses": half_losses,
        "eligible": zero_false == 0 and negative_false == 0 and half_losses == 0,
    }


BASELINE_SENTINEL = {
    "candidate_id": "sparse_o8_t8_c050",
    "mode": "sparse_cross_anchor",
    "minimum_occupied_anchors": 8,
    "minimum_total_phased_fragments": 8,
    "maximum_single_anchor_fraction": 0.5,
}


def run_development(contract_path: Path = CONTRACT_PATH) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    _verify_sources(contract)
    if contract["baseline"] != BASELINE_SENTINEL:
        raise RuntimeError("Frozen baseline differs from implementation sentinel")
    markers = _read_json_gz(MARKERS_PATH)
    rows = _scan_partition(contract, markers, "development")
    outcomes = [_candidate_outcome(rows, candidate) for candidate in contract["candidates"]]
    eligible = [row for row in outcomes if row["eligible"]]
    if not eligible:
        raise RuntimeError("No V15b candidate satisfies development safety constraints")
    candidates = {row["candidate_id"]: row for row in contract["candidates"]}
    selected_outcome = max(
        eligible,
        key=lambda row: (
            row["quarter_x_target_calls"],
            candidates[row["candidate_id"]]["minimum_occupied_anchors"],
            candidates[row["candidate_id"]]["minimum_total_phased_fragments"],
            candidates[row["candidate_id"]]["minimum_left_linked_anchors"],
            candidates[row["candidate_id"]]["minimum_linked_union_anchors"],
            row["candidate_id"],
        ),
    )
    development = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15b_development",
        "status": "complete_before_heldout_flank_scan",
        "contract_sha256": file_sha256(contract_path),
        "markers_sha256": file_sha256(MARKERS_PATH),
        "libraries": rows,
        "candidate_outcomes": outcomes,
        "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": _peak_rss_gb()},
    }
    _write_json(DEVELOPMENT_PATH, development)
    selection = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15b_selection",
        "status": "locked_before_heldout_flank_scan",
        "contract_sha256": file_sha256(contract_path),
        "markers_sha256": file_sha256(MARKERS_PATH),
        "development_sha256": file_sha256(DEVELOPMENT_PATH),
        "selected_candidate": candidates[selected_outcome["candidate_id"]],
        "selected_development_outcome": selected_outcome,
    }
    _write_json(SELECTION_PATH, selection)
    print(json.dumps(selection["selected_development_outcome"], indent=2))
    return development


def _sensitivity(rows: list[dict], candidate: dict) -> list[dict]:
    output = []
    for partition in sorted({row["partition"] for row in rows}):
        for label in ("HDE04", "HDE06"):
            for context in ("outside_background", "opposite_neighborhood_10x"):
                for depth in (0.0, 0.1, 0.25, 0.5):
                    chosen = [
                        row for row in rows
                        if row["partition"] == partition and row["truth_label"] == label
                        and row["context"] == context and float(row["target_depth"]) == depth
                    ]
                    baseline = sum(label in row["baseline_calls"] for row in chosen)
                    selected = sum(label in _calls(row["metrics"], BASELINE_SENTINEL, candidate)[1] for row in chosen)
                    output.append({
                        "partition": partition, "label": label, "context": context,
                        "target_depth": depth, "baseline_calls": baseline,
                        "selected_calls": selected, "seeds": len(chosen),
                    })
    return output


def _matched_ablation(rows: list[dict], candidate: dict) -> dict:
    cells = []
    vetoes = []
    for partition in sorted({row["partition"] for row in rows}):
        partition_rows = [row for row in rows if row["partition"] == partition]
        for depth in (0.0, 0.1, 0.25, 0.5):
            selected = [
                row for row in partition_rows
                if row["category"] == "positive_holdout"
                and float(row["target_depth"]) == depth
            ]
            values = {"baseline": 0, "branch_relaxed": 0, "flank_composite": 0}
            for row in selected:
                label = row["truth_label"]
                baseline = label in row["baseline_calls"]
                metrics = row["metrics"][label]
                values["baseline"] += baseline
                values["branch_relaxed"] += baseline or branch_relaxed_call(metrics, candidate)
                values["flank_composite"] += baseline or rescue_call(metrics, candidate)
            cells.append({"partition": partition, "target_depth": depth, "seeds": len(selected), **values})
        for row in partition_rows:
            for label, metrics in row["metrics"].items():
                if (
                    label not in row["baseline_calls"]
                    and branch_relaxed_call(metrics, candidate)
                    and not rescue_call(metrics, candidate)
                ):
                    vetoes.append(
                        {
                            "partition": partition,
                            "library_id": row["library_id"],
                            "label": label,
                            "truth_label": row["truth_label"],
                            "target_depth": row["target_depth"],
                            "context": row["context"],
                            "left_linked_anchors": metrics["left_linked_anchors"],
                            "right_linked_anchors": metrics["right_linked_anchors"],
                            "linked_union_anchors": metrics["linked_union_anchors"],
                        }
                    )
    quarter = {
        row["partition"]: {
            key: row[key] for key in ("baseline", "branch_relaxed", "flank_composite", "seeds")
        }
        for row in cells if row["target_depth"] == 0.25
    }
    return {
        "status": "post-selection descriptive matched-threshold ablation; not a frozen gate",
        "cells": cells,
        "quarter_x": quarter,
        "flank_vetoes": vetoes,
        "interpretation": (
            "At 0.25x, equal branch-relaxed and flank-composite counts mean the observed gain "
            "cannot be attributed specifically to flank continuity."
        ),
    }


def _plot(payload: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(14.8, 4.5))
    colors = {"HDE04": "#2878b5", "HDE06": "#c45230"}
    rows = payload["sensitivity"]
    for label in ("HDE04", "HDE06"):
        chosen = [r for r in rows if r["partition"] == "heldout" and r["label"] == label and r["context"] == "outside_background"]
        axes[0].plot([r["target_depth"] for r in chosen], [r["baseline_calls"] / r["seeds"] for r in chosen], "--o", color=colors[label], label=f"{label} baseline")
        axes[0].plot([r["target_depth"] for r in chosen], [r["selected_calls"] / r["seeds"] for r in chosen], "-s", color=colors[label], label=f"{label} flank")
    axes[0].set(xlabel="target coverage (x)", ylabel="heldout seed sensitivity", ylim=(-0.03, 1.03), title="Clean-background heldout")
    axes[0].legend(frameon=False, fontsize=7)

    quarter = [r for r in rows if r["target_depth"] == 0.25]
    labels = [f"{r['partition'][0].upper()} {r['label'][-2:]}\n{'clean' if r['context']=='outside_background' else 'opp.'}" for r in quarter]
    x = np.arange(len(quarter))
    axes[1].bar(x - 0.18, [r["baseline_calls"] for r in quarter], width=0.36, label="baseline", color="#9aa0a6")
    axes[1].bar(x + 0.18, [r["selected_calls"] for r in quarter], width=0.36, label="flank rescue", color="#4c956c")
    axes[1].set_xticks(x, labels, rotation=25)
    axes[1].set(ylabel="correct calls / 4 seeds", title="0.25x transition", ylim=(0, 4.5))
    axes[1].legend(frameon=False, fontsize=8)

    ablation = payload["matched_ablation"]["quarter_x"]
    names = ["baseline", "branch\nrelaxed", "flank\ncomposite"]
    width = 0.36
    x = np.arange(3)
    for offset, partition, color in ((-width / 2, "development", "#6a9bd4"), (width / 2, "heldout", "#ed7d31")):
        axes[2].bar(
            x + offset,
            [ablation[partition][key] for key in ("baseline", "branch_relaxed", "flank_composite")],
            width=width,
            label=partition,
            color=color,
        )
    axes[2].set_xticks(x, names)
    axes[2].set(ylabel="correct 0.25x calls / 16", ylim=(0, 16.8), title="Matched-threshold attribution")
    axes[2].legend(frameon=False, fontsize=8)
    figure.suptitle("V15b branch-to-flank continuity audit")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def run_heldout(contract_path: Path = CONTRACT_PATH, outdir: Path = Path("results")) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    _verify_sources(contract)
    markers = _read_json_gz(MARKERS_PATH)
    selection = json.loads(SELECTION_PATH.read_text())
    if markers["contract_sha256"] != file_sha256(contract_path):
        raise RuntimeError("Flank markers do not match the frozen contract")
    if selection["contract_sha256"] != file_sha256(contract_path):
        raise RuntimeError("Selection does not match the frozen contract")
    if selection["markers_sha256"] != file_sha256(MARKERS_PATH):
        raise RuntimeError("Flank markers changed after development selection")
    if selection["development_sha256"] != file_sha256(DEVELOPMENT_PATH):
        raise RuntimeError("Development artifact changed after selection lock")
    heldout_rows = _scan_partition(contract, markers, "heldout")
    development = json.loads(DEVELOPMENT_PATH.read_text())
    rows = development["libraries"] + heldout_rows
    candidate = selection["selected_candidate"]
    evaluated = []
    for row in heldout_rows:
        baseline, selected = _calls(row["metrics"], BASELINE_SENTINEL, candidate)
        evaluated.append((row, baseline, selected))
        row["selected_calls"] = selected
    branch_mismatches = sum(not row["branch_counts_exact"] for row in heldout_rows)
    zero_calls = sum(row["truth_label"] in selected for row, _, selected in evaluated if row["category"] == "positive_holdout" and float(row["target_depth"]) == 0)
    negative_calls = sum(len(selected) for row, _, selected in evaluated if row["category"] == "strict_negative_holdout")
    half_misses = sum(row["truth_label"] not in selected for row, _, selected in evaluated if row["category"] == "positive_holdout" and float(row["target_depth"]) == 0.5)
    baseline_q = sum(row["truth_label"] in baseline for row, baseline, _ in evaluated if row["category"] == "positive_holdout" and float(row["target_depth"]) == 0.25)
    selected_q = sum(row["truth_label"] in selected for row, _, selected in evaluated if row["category"] == "positive_holdout" and float(row["target_depth"]) == 0.25)
    baseline_losses = sum(row["truth_label"] in baseline and row["truth_label"] not in selected for row, baseline, selected in evaluated)
    peak_rss = _peak_rss_gb()
    construction_violations = sum(
        len(row["excluded_accessions"]) != 1
        or row["excluded_accessions"][0] not in row["fold_id"]
        or row["flank_callable_anchors"] == 0
        or row["minimum_left_markers"] < MIN_FLANK_MARKERS
        or row["minimum_right_markers"] < MIN_FLANK_MARKERS
        for row in markers["audit"]
    )
    gates = {
        "marker_construction_violations": {"value": construction_violations, "threshold": 0, "pass": construction_violations == 0},
        "completed_heldout_libraries": {"value": len(heldout_rows), "threshold": 68, "pass": len(heldout_rows) == 68},
        "branch_count_mismatches": {"value": branch_mismatches, "threshold": 0, "pass": branch_mismatches == 0},
        "baseline_call_mismatches": {"value": sum(row["baseline_calls"] != row["v15a_calls"] for row in heldout_rows), "threshold": 0, "pass": all(row["baseline_calls"] == row["v15a_calls"] for row in heldout_rows)},
        "zero_x_target_calls": {"value": zero_calls, "threshold": 0, "pass": zero_calls == 0},
        "strict_negative_false_calls": {"value": negative_calls, "threshold": 0, "pass": negative_calls == 0},
        "half_x_target_misses": {"value": half_misses, "threshold": 0, "pass": half_misses == 0},
        "added_quarter_x_calls": {"value": selected_q - baseline_q, "baseline": baseline_q, "selected": selected_q, "threshold": 1, "pass": selected_q - baseline_q >= 1 and baseline_losses == 0},
        "peak_rss_gb": {"value": peak_rss, "threshold": MAX_RSS_GB, "pass": peak_rss < MAX_RSS_GB},
    }
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15b_flank_continuity",
        "status": "complete",
        "contract_sha256": file_sha256(contract_path),
        "markers_sha256": file_sha256(MARKERS_PATH),
        "development_sha256": file_sha256(DEVELOPMENT_PATH),
        "selection_sha256": file_sha256(SELECTION_PATH),
        "selected_candidate": candidate,
        "selected_development_outcome": selection["selected_development_outcome"],
        "heldout_libraries": heldout_rows,
        "sensitivity": _sensitivity(rows, candidate),
        "matched_ablation": _matched_ablation(rows, candidate),
        "gates": gates,
        "all_pass": all(gate["pass"] for gate in gates.values()),
        "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": peak_rss},
        "limitations": [
            "The baseline outcomes and genome difficulty were known before V15b; only the new flank feature was held out.",
            "Two heldout genomes per label provide a mechanism check, not a precise open-world sensitivity estimate.",
            "Uniform PE150 simulation omits empirical insert-size and library bias.",
            "Labels remain genomic neighborhoods rather than terminal strains.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    _write_json(outdir / HELDOUT_PATH.name, payload)
    _plot(payload, outdir / FIGURE_PATH.name)
    print(json.dumps({"selected": candidate["candidate_id"], "heldout_0.25x": [baseline_q, selected_q], "all_pass": payload["all_pass"]}, indent=2))
    return payload


def summarize_existing(outdir: Path = Path("results")) -> dict:
    """Add descriptive analyses without reopening any FASTQ or changing selection."""
    path = outdir / HELDOUT_PATH.name
    payload = json.loads(path.read_text())
    development = json.loads(DEVELOPMENT_PATH.read_text())
    markers = _read_json_gz(MARKERS_PATH)
    rows = development["libraries"] + payload["heldout_libraries"]
    payload["matched_ablation"] = _matched_ablation(rows, payload["selected_candidate"])
    construction_violations = sum(
        len(row["excluded_accessions"]) != 1
        or row["excluded_accessions"][0] not in row["fold_id"]
        or row["flank_callable_anchors"] == 0
        or row["minimum_left_markers"] < MIN_FLANK_MARKERS
        or row["minimum_right_markers"] < MIN_FLANK_MARKERS
        for row in markers["audit"]
    )
    payload["gates"]["marker_construction_violations"] = {
        "value": construction_violations, "threshold": 0, "pass": construction_violations == 0
    }
    payload["gates"]["completed_heldout_libraries"] = {
        "value": len(payload["heldout_libraries"]), "threshold": 68,
        "pass": len(payload["heldout_libraries"]) == 68,
    }
    baseline_mismatches = sum(
        row["baseline_calls"] != row["v15a_calls"] for row in payload["heldout_libraries"]
    )
    payload["gates"]["baseline_call_mismatches"] = {
        "value": baseline_mismatches, "threshold": 0, "pass": baseline_mismatches == 0,
    }
    payload["all_pass"] = all(gate["pass"] for gate in payload["gates"].values())
    _write_json(path, payload)
    _plot(payload, outdir / FIGURE_PATH.name)
    return payload


def main() -> None:
    args = parse_args()
    if args.prepare_contract:
        prepare_contract(args.contract, args.refresh_contract)
    elif args.build_markers:
        build_markers(args.contract, args.outdir / MARKERS_PATH.name)
    elif args.development_only:
        run_development(args.contract)
    elif args.summarize_existing:
        summarize_existing(args.outdir)
    else:
        run_heldout(args.contract, args.outdir)


if __name__ == "__main__":
    main()
