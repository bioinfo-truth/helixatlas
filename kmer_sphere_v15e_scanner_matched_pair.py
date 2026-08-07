"""V15e scanner-matched mate-association audit on materialized V15a reads."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import itertools
import json
import time
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kmer_sphere_v6_identity_audit import MARKER_K, _write_json, canonical_codes_with_positions, file_sha256
from kmer_sphere_v7_neighborhood_audit import _peak_rss_gb
from kmer_sphere_v8_read_validation import READ_LENGTH, _marker_index
from kmer_sphere_v8b_aggregation import candidate_calls
from kmer_sphere_v9_fastq_audit import _iter_fastq_pairs
from kmer_sphere_v15b_flank_continuity import (
    CONTRACT_PATH as V15B_CONTRACT_PATH,
    MARKERS_PATH as V15B_MARKERS_PATH,
    SELECTION_PATH as V15B_SELECTION_PATH,
    V14_SIGNATURES_PATH,
    _calls,
    _flank_index,
    _metrics,
    branch_relaxed_call,
    rescue_call,
    scan_pairs_with_flanks,
)
from kmer_sphere_v15d_materialized_pair_challenge import (
    PANEL_PATH as V15D_PANEL_PATH,
    _read_json_gz,
    _read_multiset_sha256,
    _sha256_text,
    _verify_panel as _verify_v15d_panel,
)


SEED = 20260807
PANEL_PATH = Path("results/kmer_sphere_v15e_scanner_matched_pair_panel.json")
INVENTORY_PATH = Path("results/kmer_sphere_v15e_scanner_matched_pair_inventory.json.gz")
CONTRACT_PATH = Path("results/kmer_sphere_v15e_scanner_matched_pair_contract.json")
RESULT_PATH = Path("results/kmer_sphere_v15e_scanner_matched_pair_validation.json")
FIGURE_PATH = Path("results/kmer_sphere_v15e_scanner_matched_pair_summary.png")
PREREGISTRATION = "docs/kmer-sphere-v15e-scanner-matched-pair-preregistration.md"
TARGET_DEPTH = 0.5
SELECTED_ANCHORS = 6
MINI_LIBRARY_PAIRS = 1_000
TREATMENTS = ("intact_linked_control", "mate_deranged_decoy")
MAX_ANCHOR_COMBINATIONS = 20_000
CANDIDATE_VARIANTS = 4
MAX_RSS_GB = 16.0


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-panel", action="store_true")
    parser.add_argument("--refresh-panel", action="store_true")
    parser.add_argument("--extract-candidates", action="store_true")
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--refresh-contract", action="store_true")
    parser.add_argument("--panel", type=Path, default=PANEL_PATH)
    parser.add_argument("--contract", type=Path, default=CONTRACT_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    return parser.parse_args()


def _write_json_gz(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", compresslevel=9) as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def _source_hashes() -> dict[str, Path]:
    return {
        "v15d_panel_sha256": V15D_PANEL_PATH,
        "v14_signatures_sha256": V14_SIGNATURES_PATH,
        "v15b_contract_sha256": V15B_CONTRACT_PATH,
        "v15b_markers_sha256": V15B_MARKERS_PATH,
        "v15b_selection_sha256": V15B_SELECTION_PATH,
    }


def _verify_panel(panel: dict, panel_path: Path = PANEL_PATH) -> None:
    if panel["status"] != "frozen_before_scanner_matched_candidate_extraction":
        raise RuntimeError("V15e source panel is not frozen")
    v15d = json.loads(V15D_PANEL_PATH.read_text())
    _verify_v15d_panel(v15d, V15D_PANEL_PATH)
    for key, path in _source_hashes().items():
        if panel["source_artifacts"][key] != file_sha256(path):
            raise RuntimeError(f"Frozen V15e source changed: {path}")
    for row in panel["source_libraries"] + panel["donor_libraries"]:
        if file_sha256(Path(row["r1"])) != row["r1_sha256"] or file_sha256(Path(row["r2"])) != row["r2_sha256"]:
            raise RuntimeError(f"Frozen FASTQ changed: {row['library_id']}")


def prepare_panel(path: Path = PANEL_PATH, refresh: bool = False) -> dict:
    if path.exists() and not refresh:
        return json.loads(path.read_text())
    v15d = json.loads(V15D_PANEL_PATH.read_text())
    _verify_v15d_panel(v15d, V15D_PANEL_PATH)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15e_scanner_matched_source_panel",
        "status": "frozen_before_scanner_matched_candidate_extraction",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {key: file_sha256(value) for key, value in _source_hashes().items()},
        "eligibility": {
            "target_branch_counts_per_pair": 1,
            "target_branch_anchors_per_pair": 1,
            "opposite_label_branch_counts": 0,
            "same_pair_target_side_link_required": True,
            "mate_localization_requirement": None,
        },
        "search": {
            "selected_distinct_anchors": SELECTED_ANCHORS,
            "maximum_anchor_combinations": MAX_ANCHOR_COMBINATIONS,
            "candidate_variants_per_anchor_set": CANDIDATE_VARIANTS,
            "derangements": "all nonzero cyclic shifts of R1, then R2",
            "selection": "first feasible result in stable-hash order",
        },
        "source_libraries": v15d["source_libraries"],
        "donor_libraries": v15d["donor_libraries"],
    }
    _write_json(path, payload)
    return payload


def _pair_events(
    pairs: list[tuple[str, str]], branch_index: tuple, flank_index: tuple,
    target_indexes: set[int], opposite_indexes: set[int]
) -> list[tuple[int, int, bool, bool]]:
    branch_codes, branch_anchor, branch_island, anchor_keys = branch_index
    flank_codes, flank_anchor, flank_side = flank_index
    anchor_count = len(anchor_keys)
    if not pairs:
        return []
    segment_length = 2 * READ_LENGTH + 2
    sequence = "".join(r1 + "N" + r2 + "N" for r1, r2 in pairs)
    codes, positions = canonical_codes_with_positions(sequence, MARKER_K)

    indexes = np.searchsorted(branch_codes, codes)
    valid = indexes < len(branch_codes)
    matched = valid.copy()
    matched[valid] = branch_codes[indexes[valid]] == codes[valid]
    if not matched.any():
        return []
    markers = indexes[matched]
    pair_indexes = positions[matched] // segment_length
    branch_groups = pair_indexes * anchor_count + branch_anchor[markers]
    branch_any = np.unique(branch_groups)
    island_base = int(branch_island.max()) + 1
    distinct = np.unique(branch_groups * island_base + branch_island[markers])
    groups, island_counts = np.unique(distinct // island_base, return_counts=True)
    supported = groups[island_counts >= 2]

    findex = np.searchsorted(flank_codes, codes)
    fvalid = findex < len(flank_codes)
    fmatched = fvalid.copy()
    fmatched[fvalid] = flank_codes[findex[fvalid]] == codes[fvalid]
    left_groups: set[int] = set()
    right_groups: set[int] = set()
    if fmatched.any():
        fmarkers = findex[fmatched]
        fpairs = positions[fmatched] // segment_length
        fgroups = fpairs * anchor_count + flank_anchor[fmarkers]
        left_groups = set(int(value) for value in np.unique(fgroups[flank_side[fmarkers] == 0]))
        right_groups = set(int(value) for value in np.unique(fgroups[flank_side[fmarkers] == 1]))
    branch_any_set = set(int(value) for value in branch_any)

    by_pair: dict[int, list[int]] = defaultdict(list)
    for group in supported:
        by_pair[int(group // anchor_count)].append(int(group % anchor_count))
    events = []
    for pair_index, supported_anchors in by_pair.items():
        targets = [value for value in supported_anchors if value in target_indexes]
        opposites = [value for value in supported_anchors if value in opposite_indexes]
        if len(targets) != 1 or opposites or len(supported_anchors) != 1:
            continue
        anchor_index = targets[0]
        group = pair_index * anchor_count + anchor_index
        left = group in branch_any_set and group in left_groups
        right = group in branch_any_set and group in right_groups
        if left or right:
            events.append((pair_index, anchor_index, left, right))
    return events


def extract_candidates(panel_path: Path = PANEL_PATH, path: Path = INVENTORY_PATH) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    _verify_panel(panel, panel_path)
    v14 = _read_json_gz(V14_SIGNATURES_PATH)
    v15b = _read_json_gz(V15B_MARKERS_PATH)
    inventories = []
    for number, source in enumerate(panel["source_libraries"], start=1):
        signatures = v14["folds"][source["fold_id"]]["signatures"]
        branch_index = _marker_index({"signatures": signatures})
        flank_index = _flank_index(v15b["folds"][source["fold_id"]]["signatures"], branch_index[3])
        targets = {i for i, key in enumerate(branch_index[3]) if key[0] == source["truth_label"]}
        opposites = set(range(len(branch_index[3]))) - targets
        rows = []
        pair_offset = 0
        parsed_pairs = 0
        for batch in _iter_fastq_pairs(Path(source["r1"]), Path(source["r2"])):
            for pair_index, anchor_index, left, right in _pair_events(batch, branch_index, flank_index, targets, opposites):
                pair = batch[pair_index]
                anchor_id = branch_index[3][anchor_index][1]
                global_pair = pair_offset + pair_index
                rows.append(
                    {
                        "candidate_id": hashlib.sha256(f"{source['library_id']}:{global_pair}:{anchor_id}".encode()).hexdigest()[:24],
                        "source_pair_index": global_pair,
                        "anchor_id": anchor_id,
                        "left_link": left,
                        "right_link": right,
                        "r1": pair[0],
                        "r2": pair[1],
                        "r1_sha256": _sha256_text(pair[0]),
                        "r2_sha256": _sha256_text(pair[1]),
                    }
                )
            pair_offset += len(batch)
            parsed_pairs += len(batch)
        rows.sort(key=lambda row: (_stable_seed(f"candidate:{row['candidate_id']}"), row["candidate_id"]))
        inventories.append(
            {
                "library_id": source["library_id"],
                "fold_id": source["fold_id"],
                "truth_label": source["truth_label"],
                "test_accession": source["test_accession"],
                "context": source["context"],
                "technical_replicate": source["technical_replicate"],
                "parsed_pairs": parsed_pairs,
                "candidate_pairs": len(rows),
                "distinct_anchors": len({row["anchor_id"] for row in rows}),
                "left_distinct_anchors": len({row["anchor_id"] for row in rows if row["left_link"]}),
                "right_distinct_anchors": len({row["anchor_id"] for row in rows if row["right_link"]}),
                "candidates": rows,
            }
        )
        print(f"[V15e candidate source {number:02d}/{len(panel['source_libraries'])}] {len(rows)} pairs / {inventories[-1]['distinct_anchors']} anchors", flush=True)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15e_scanner_matched_pair_inventory",
        "status": "complete_before_transform_search",
        "panel_sha256": file_sha256(panel_path),
        "sources": inventories,
        "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": _peak_rss_gb()},
    }
    _write_json_gz(path, payload)
    return payload


def _transform_pairs(pairs: list[tuple[str, str]], mate_index: int, shift: int) -> list[tuple[str, str]]:
    moved = [pair[mate_index] for pair in pairs]
    moved = moved[shift:] + moved[:shift]
    return [
        (moved[index], pair[1]) if mate_index == 0 else (pair[0], moved[index])
        for index, pair in enumerate(pairs)
    ]


def _target_metrics(counts: np.ndarray, left: np.ndarray, right: np.ndarray, indexes: list[int]) -> dict:
    return _metrics(counts[indexes], left[indexes], right[indexes])


def _exact_six(metrics: dict) -> bool:
    return (
        metrics["anchors_with_any_phased_fragment"] == 6
        and metrics["total_phased_fragments"] == 6
        and abs(metrics["maximum_single_anchor_fraction"] - 1 / 6) < 1e-12
    )


def _search_source(row: dict, branch_index: tuple, flank_index: tuple, flank_candidate: dict) -> tuple[dict | None, dict]:
    by_anchor: dict[str, list[dict]] = defaultdict(list)
    for candidate in row["candidates"]:
        by_anchor[candidate["anchor_id"]].append(candidate)
    anchors = sorted(by_anchor, key=lambda value: (_stable_seed(f"anchor:{row['library_id']}:{value}"), value))
    target_indexes = [i for i, key in enumerate(branch_index[3]) if key[0] == row["truth_label"]]
    searched_sets = 0
    evaluated_variants = 0
    evaluated_derangements = 0
    for anchor_ids in itertools.islice(itertools.combinations(anchors, SELECTED_ANCHORS), MAX_ANCHOR_COMBINATIONS):
        searched_sets += 1
        for variant in range(CANDIDATE_VARIANTS):
            selected = []
            for anchor in anchor_ids:
                options = sorted(by_anchor[anchor], key=lambda item: (_stable_seed(f"variant:{variant}:{item['candidate_id']}"), item["candidate_id"]))
                selected.append(options[variant % len(options)])
            if len({item["source_pair_index"] for item in selected}) != SELECTED_ANCHORS:
                continue
            evaluated_variants += 1
            intact = [(item["r1"], item["r2"]) for item in selected]
            counts, left, right = scan_pairs_with_flanks(intact, branch_index, flank_index)
            metrics = _target_metrics(counts, left, right, target_indexes)
            if not _exact_six(metrics) or not rescue_call(metrics, flank_candidate):
                continue
            for mate_index in (0, 1):
                for shift in range(1, SELECTED_ANCHORS):
                    evaluated_derangements += 1
                    deranged = _transform_pairs(intact, mate_index, shift)
                    dcounts, dleft, dright = scan_pairs_with_flanks(deranged, branch_index, flank_index)
                    dmetrics = _target_metrics(dcounts, dleft, dright, target_indexes)
                    if (
                        np.array_equal(counts, dcounts)
                        and _exact_six(dmetrics)
                        and not rescue_call(dmetrics, flank_candidate)
                        and _read_multiset_sha256(intact) == _read_multiset_sha256(deranged)
                    ):
                        return (
                            {
                                "selected_candidate_ids": [item["candidate_id"] for item in selected],
                                "selected_anchor_ids": list(anchor_ids),
                                "mate_index": mate_index,
                                "cyclic_shift": shift,
                                "intact_links": {
                                    "left": metrics["left_linked_anchors"],
                                    "right": metrics["right_linked_anchors"],
                                    "union": metrics["linked_union_anchors"],
                                },
                                "deranged_links": {
                                    "left": dmetrics["left_linked_anchors"],
                                    "right": dmetrics["right_linked_anchors"],
                                    "union": dmetrics["linked_union_anchors"],
                                },
                                "branch_counts": counts.tolist(),
                                "read_multiset_sha256": _read_multiset_sha256(intact),
                            },
                            {"anchor_sets": searched_sets, "candidate_variants": evaluated_variants, "derangements": evaluated_derangements},
                        )
    return None, {"anchor_sets": searched_sets, "candidate_variants": evaluated_variants, "derangements": evaluated_derangements}


def _cell_id(row: dict) -> str:
    return f"{row['truth_label']}__{row['test_accession']}__{row['context']}"


def _plot_feasibility(feasibility: list[dict], gates: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 2, figsize=(12.0, 4.5))
    x = np.arange(len(feasibility))
    axes[0].bar(x, [row["distinct_anchors"] for row in feasibility], color=["#4c956c" if row["constructible"] else "#c45230" for row in feasibility])
    axes[0].axhline(6, color="#555555", linestyle=":")
    axes[0].set(xlabel="source FASTQ", ylabel="scanner-matched distinct anchors", title="Source-level construction inventory")
    axes[0].set_xticks(x, [str(i + 1) for i in x], fontsize=7)
    cells = sorted({_cell_id(row) for row in feasibility})
    cell_pass = [any(row["constructible"] for row in feasibility if _cell_id(row) == cell) for cell in cells]
    axes[1].bar(np.arange(len(cells)), [int(value) for value in cell_pass], color=["#4c956c" if value else "#c45230" for value in cell_pass])
    axes[1].set(ylim=(0, 1.15), yticks=[0, 1], yticklabels=["fail", "pass"], title="Genome × context feasibility")
    axes[1].set_xticks(np.arange(len(cells)), [str(i + 1) for i in range(len(cells))], fontsize=8)
    figure.suptitle(f"V15e scanner-matched construction: {gates['feasible_cells']['value']}/8 cells")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def prepare_contract(panel_path: Path = PANEL_PATH, contract_path: Path = CONTRACT_PATH, refresh: bool = False) -> dict:
    if contract_path.exists() and not refresh:
        return json.loads(contract_path.read_text())
    panel = json.loads(panel_path.read_text())
    _verify_panel(panel, panel_path)
    inventory = _read_json_gz(INVENTORY_PATH)
    if inventory["panel_sha256"] != file_sha256(panel_path):
        raise RuntimeError("V15e inventory does not match the frozen panel")
    v14 = _read_json_gz(V14_SIGNATURES_PATH)
    v15b = _read_json_gz(V15B_MARKERS_PATH)
    selection = json.loads(V15B_SELECTION_PATH.read_text())
    candidate = selection["selected_candidate"]
    feasibility = []
    feasible_rows = []
    for number, row in enumerate(sorted(inventory["sources"], key=lambda item: item["library_id"]), start=1):
        branch_index = _marker_index({"signatures": v14["folds"][row["fold_id"]]["signatures"]})
        flank_index = _flank_index(v15b["folds"][row["fold_id"]]["signatures"], branch_index[3])
        transform, audit = _search_source(row, branch_index, flank_index, candidate)
        summary = {key: row[key] for key in ("library_id", "fold_id", "truth_label", "test_accession", "context", "technical_replicate", "parsed_pairs", "candidate_pairs", "distinct_anchors", "left_distinct_anchors", "right_distinct_anchors")}
        summary.update({"cell_id": _cell_id(row), "constructible": transform is not None, "search_audit": audit})
        feasibility.append(summary)
        if transform is not None:
            feasible_rows.append({**row, "transform": transform})
        print(f"[V15e transform source {number:02d}/{len(inventory['sources'])}] {'pass' if transform else 'fail'}", flush=True)

    cells = sorted({_cell_id(row) for row in inventory["sources"]})
    selected = []
    for cell in cells:
        options = [row for row in feasible_rows if _cell_id(row) == cell]
        if options:
            selected.append(min(options, key=lambda row: (_stable_seed(f"source:{row['library_id']}"), row["library_id"])))
    feasible_cells = len(selected)
    gates = {
        "source_libraries_scanned": {"value": len(feasibility), "threshold": 16, "pass": len(feasibility) == 16},
        "genome_context_cells": {"value": len(cells), "threshold": 8, "pass": len(cells) == 8},
        "feasible_cells": {"value": feasible_cells, "threshold": 8, "pass": feasible_cells == 8},
        "peak_rss_gb": {"value": _peak_rss_gb(), "threshold": MAX_RSS_GB, "pass": _peak_rss_gb() < MAX_RSS_GB},
    }
    if not all(gate["pass"] for gate in gates.values()):
        contract = {
            "schema_version": 1,
            "experiment": "kmer_sphere_v15e_scanner_matched_pair_challenge",
            "status": "stopped_before_mate_perturbation_due_to_infeasible_cells",
            "seed": SEED,
            "preregistration": PREREGISTRATION,
            "panel_sha256": file_sha256(panel_path),
            "inventory_sha256": file_sha256(INVENTORY_PATH),
            "feasibility": feasibility,
            "selected_blocks": [],
            "libraries": [],
            "mate_perturbation_authorized": False,
        }
        _write_json(contract_path, contract)
        result = {
            "schema_version": 1,
            "experiment": contract["experiment"],
            "status": "complete_preregistered_feasibility_stop",
            "preregistration": PREREGISTRATION,
            "panel_sha256": file_sha256(panel_path),
            "inventory_sha256": file_sha256(INVENTORY_PATH),
            "contract_sha256": file_sha256(contract_path),
            "feasibility": feasibility,
            "gates": gates,
            "all_pass": False,
            "mate_perturbation_performed": False,
            "caller_comparison_performed": False,
            "decision": {"scanner_matched_design_feasible": False, "promote_caller": False},
        }
        _write_json(RESULT_PATH, result)
        _plot_feasibility(feasibility, gates, FIGURE_PATH)
        return contract

    panel_sources = {row["library_id"]: row for row in panel["source_libraries"]}
    blocks = []
    for index, row in enumerate(selected):
        source = panel_sources[row["library_id"]]
        donor = panel["donor_libraries"][index % len(panel["donor_libraries"])]
        blocks.append(
            {
                "block_id": _cell_id(row),
                "source_library_id": row["library_id"],
                "fold_id": row["fold_id"],
                "truth_label": row["truth_label"],
                "test_accession": row["test_accession"],
                "context": row["context"],
                "technical_replicate": row["technical_replicate"],
                "donor_library_id": donor["library_id"],
                **row["transform"],
            }
        )
    libraries = []
    for block in blocks:
        for treatment in TREATMENTS:
            libraries.append({**block, "library_id": f"{block['block_id']}__{treatment}", "treatment": treatment, "pair_count": MINI_LIBRARY_PAIRS})
    libraries.sort(key=lambda row: (_stable_seed(f"run:{row['library_id']}"), row["library_id"]))
    for order, row in enumerate(libraries):
        row["run_order"] = order
    v15b_contract = json.loads(V15B_CONTRACT_PATH.read_text())
    contract = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15e_scanner_matched_pair_challenge",
        "status": "frozen_before_mate_perturbation",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "inventory_sha256": file_sha256(INVENTORY_PATH),
        "parameters": {"selected_anchors": SELECTED_ANCHORS, "pairs_per_library": MINI_LIBRARY_PAIRS, "treatments": list(TREATMENTS)},
        "production_baseline": v15b_contract["baseline"],
        "flank_composite": candidate,
        "feasibility": feasibility,
        "blocks": blocks,
        "libraries": libraries,
        "source_library_index": {row["library_id"]: row for row in panel["source_libraries"]},
        "donor_library_index": {row["library_id"]: row for row in panel["donor_libraries"]},
        "gates": {
            "completed_libraries": 16,
            "branch_vector_mismatch_blocks": 0,
            "read_multiset_mismatch_blocks": 0,
            "topology_violations": 0,
            "production_baseline_calls": 0,
            "branch_relaxed_target_misses": 0,
            "intact_flank_misses": 0,
            "deranged_flank_calls": 0,
            "absent_label_calls": 0,
            "fully_discriminated_blocks": 8,
            "donor_filler_marker_violations": 0,
        },
    }
    _write_json(contract_path, contract)
    return contract


def _selected_candidates(contract: dict) -> dict[str, list[dict]]:
    inventory = _read_json_gz(INVENTORY_PATH)
    by_source = {row["library_id"]: row for row in inventory["sources"]}
    output = {}
    for block in contract["blocks"]:
        rows = {row["candidate_id"]: row for row in by_source[block["source_library_id"]]["candidates"]}
        output[block["block_id"]] = [rows[value] for value in block["selected_candidate_ids"]]
    return output


def _clean_donor_pairs(contract: dict, block: dict, branch_index: tuple, flank_index: tuple, needed: int) -> tuple[list[tuple[str, str]], int]:
    donor = contract["donor_library_index"][block["donor_library_id"]]
    clean = []
    rejected = 0
    for batch in _iter_fastq_pairs(Path(donor["r1"]), Path(donor["r2"])):
        for pair in batch:
            counts, left, right = scan_pairs_with_flanks([pair], branch_index, flank_index)
            if counts.sum() == 0 and left.sum() == 0 and right.sum() == 0:
                clean.append(pair)
                if len(clean) == needed:
                    return clean, rejected
            else:
                rejected += 1
    raise RuntimeError(f"Donor {donor['library_id']} lacks {needed} clean pairs")


def _plot(payload: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(14.8, 4.5))
    table = payload["summary"]["treatment_table"]
    x = np.arange(2)
    labels = ["intact\nlinked", "mate\nderanged"]
    axes[0].bar(x - 0.18, [row["branch_relaxed_calls"] for row in table], 0.36, label="branch o6/t6", color="#ed7d31")
    axes[0].bar(x + 0.18, [row["flank_composite_calls"] for row in table], 0.36, label="flank composite", color="#4c956c")
    axes[0].set_xticks(x, labels)
    axes[0].set(ylabel="target calls / 8 blocks", ylim=(0, 9), title="Caller response")
    axes[0].legend(frameon=False)
    axes[1].bar(x - 0.18, [row["median_left_links"] for row in table], 0.36, label="left", color="#2878b5")
    axes[1].bar(x + 0.18, [row["median_right_links"] for row in table], 0.36, label="right", color="#c45230")
    axes[1].set_xticks(x, labels)
    axes[1].set(ylabel="median linked anchors", title="Observed pair topology")
    axes[1].legend(frameon=False)
    groups = payload["summary"]["group_table"]
    axes[2].bar([row["label"] for row in groups], [row["passed"] for row in groups], color=["#2878b5", "#6a9bd4", "#c45230", "#e07a5f"])
    axes[2].set(ylabel="discriminated blocks", ylim=(0, 2.4), title="Genome/context coverage")
    for index, row in enumerate(groups):
        axes[2].text(index, row["passed"] + 0.05, f"{row['passed']}/{row['total']}", ha="center")
    figure.suptitle("V15e scanner-matched mate-association audit")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def _summarize(contract: dict, libraries: list[dict], filler_violations: int) -> dict:
    by_block: dict[str, list[dict]] = defaultdict(list)
    for row in libraries:
        by_block[row["block_id"]].append(row)
    audits = []
    for block_id, rows in sorted(by_block.items()):
        index = {row["treatment"]: row for row in rows}
        intact = index["intact_linked_control"]
        deranged = index["mate_deranged_decoy"]
        vector = intact["branch_counts"] == deranged["branch_counts"]
        multiset = intact["read_multiset_sha256"] == deranged["read_multiset_sha256"]
        branch_all = all(row["truth_label"] in row["branch_relaxed_calls"] for row in rows)
        intact_flank = intact["truth_label"] in intact["flank_composite_calls"]
        deranged_rejected = deranged["truth_label"] not in deranged["flank_composite_calls"]
        audits.append(
            {
                "block_id": block_id,
                "branch_vector_identical": vector,
                "read_multiset_identical": multiset,
                "branch_relaxed_calls_both": branch_all,
                "flank_calls_intact": intact_flank,
                "flank_rejects_deranged": deranged_rejected,
                "fully_discriminated": vector and multiset and branch_all and intact_flank and deranged_rejected,
            }
        )
    intact_rows = [row for row in libraries if row["treatment"] == "intact_linked_control"]
    deranged_rows = [row for row in libraries if row["treatment"] == "mate_deranged_decoy"]
    values = {
        "completed_libraries": len(libraries),
        "branch_vector_mismatch_blocks": sum(not row["branch_vector_identical"] for row in audits),
        "read_multiset_mismatch_blocks": sum(not row["read_multiset_identical"] for row in audits),
        "topology_violations": sum(not row["topology_exact"] for row in libraries),
        "production_baseline_calls": sum(row["truth_label"] in row["production_baseline_calls"] for row in libraries),
        "branch_relaxed_target_misses": sum(row["truth_label"] not in row["branch_relaxed_calls"] for row in libraries),
        "intact_flank_misses": sum(row["truth_label"] not in row["flank_composite_calls"] for row in intact_rows),
        "deranged_flank_calls": sum(row["truth_label"] in row["flank_composite_calls"] for row in deranged_rows),
        "absent_label_calls": sum(
            other in calls for row in libraries for other in ({"HDE04", "HDE06"} - {row["truth_label"]})
            for calls in (row["production_baseline_calls"], row["branch_relaxed_calls"], row["flank_composite_calls"])
        ),
        "fully_discriminated_blocks": sum(row["fully_discriminated"] for row in audits),
        "donor_filler_marker_violations": filler_violations,
    }
    gates = {}
    for key, value in values.items():
        threshold = contract["gates"][key]
        passed = value == threshold
        gates[key] = {"value": value, "threshold": threshold, "pass": passed}
    peak = _peak_rss_gb()
    gates["peak_rss_gb"] = {"value": peak, "threshold": MAX_RSS_GB, "pass": peak < MAX_RSS_GB}
    treatment_table = []
    for treatment in TREATMENTS:
        rows = [row for row in libraries if row["treatment"] == treatment]
        treatment_table.append(
            {
                "treatment": treatment,
                "libraries": len(rows),
                "branch_relaxed_calls": sum(row["truth_label"] in row["branch_relaxed_calls"] for row in rows),
                "flank_composite_calls": sum(row["truth_label"] in row["flank_composite_calls"] for row in rows),
                "median_left_links": float(np.median([row["target_metrics"]["left_linked_anchors"] for row in rows])),
                "median_right_links": float(np.median([row["target_metrics"]["right_linked_anchors"] for row in rows])),
            }
        )
    group_table = []
    for label in ("HDE04", "HDE06"):
        for context in ("outside_background", "opposite_neighborhood_10x"):
            ids = {row["block_id"] for row in libraries if row["truth_label"] == label and row["context"] == context}
            group_table.append({"label": f"{label}\n{'outside' if context == 'outside_background' else 'opposite'}", "passed": sum(row["fully_discriminated"] for row in audits if row["block_id"] in ids), "total": len(ids)})
    return {"gates": gates, "all_pass": all(row["pass"] for row in gates.values()), "block_audit": audits, "treatment_table": treatment_table, "group_table": group_table}


def run(panel_path: Path = PANEL_PATH, contract_path: Path = CONTRACT_PATH, outdir: Path = Path("results")) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    _verify_panel(panel, panel_path)
    contract = json.loads(contract_path.read_text())
    if contract["status"] != "frozen_before_mate_perturbation" or contract["panel_sha256"] != file_sha256(panel_path) or contract["inventory_sha256"] != file_sha256(INVENTORY_PATH):
        raise RuntimeError("V15e execution contract is not frozen against panel/inventory")
    v14 = _read_json_gz(V14_SIGNATURES_PATH)
    v15b = _read_json_gz(V15B_MARKERS_PATH)
    selected = _selected_candidates(contract)
    donor_cache = {}
    donor_audit = []
    libraries = []
    filler_violations = 0
    for number, design in enumerate(sorted(contract["libraries"], key=lambda row: row["run_order"]), start=1):
        branch_index = _marker_index({"signatures": v14["folds"][design["fold_id"]]["signatures"]})
        flank_index = _flank_index(v15b["folds"][design["fold_id"]]["signatures"], branch_index[3])
        if design["block_id"] not in donor_cache:
            clean, rejected = _clean_donor_pairs(contract, design, branch_index, flank_index, MINI_LIBRARY_PAIRS - SELECTED_ANCHORS)
            donor_cache[design["block_id"]] = clean
            donor_audit.append({"block_id": design["block_id"], "donor_library_id": design["donor_library_id"], "clean_pairs": len(clean), "screened_marker_positive_pairs": rejected})
        intact = [(row["r1"], row["r2"]) for row in selected[design["block_id"]]]
        special = intact if design["treatment"] == "intact_linked_control" else _transform_pairs(intact, design["mate_index"], design["cyclic_shift"])
        pairs = special + donor_cache[design["block_id"]]
        counts, left, right = scan_pairs_with_flanks(pairs, branch_index, flank_index)
        indexes_by_label = {label: [i for i, key in enumerate(branch_index[3]) if key[0] == label] for label in ("HDE04", "HDE06")}
        metrics = {label: _target_metrics(counts, left, right, indexes) for label, indexes in indexes_by_label.items()}
        baseline_calls = candidate_calls(metrics, contract["production_baseline"])
        branch_calls = sorted(label for label, values in metrics.items() if branch_relaxed_call(values, contract["flank_composite"]))
        _, flank_calls = _calls(metrics, contract["production_baseline"], contract["flank_composite"])
        target = metrics[design["truth_label"]]
        topology = len(pairs) == MINI_LIBRARY_PAIRS and _exact_six(target)
        if design["treatment"] == "intact_linked_control":
            topology = topology and rescue_call(target, contract["flank_composite"])
        else:
            topology = topology and not rescue_call(target, contract["flank_composite"])
        libraries.append(
            {
                **{key: design[key] for key in ("library_id", "block_id", "source_library_id", "fold_id", "truth_label", "test_accession", "context", "technical_replicate", "donor_library_id", "treatment", "run_order")},
                "observed_pairs": len(pairs),
                "branch_counts": counts.tolist(),
                "target_metrics": target,
                "metrics_by_label": metrics,
                "production_baseline_calls": baseline_calls,
                "branch_relaxed_calls": branch_calls,
                "flank_composite_calls": flank_calls,
                "read_multiset_sha256": _read_multiset_sha256(pairs),
                "topology_exact": topology,
            }
        )
        if number % 4 == 0:
            print(f"[V15e library {number:02d}/{len(contract['libraries'])}]", flush=True)
    summary = _summarize(contract, libraries, filler_violations)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15e_scanner_matched_pair_challenge",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "inventory_sha256": file_sha256(INVENTORY_PATH),
        "contract_sha256": file_sha256(contract_path),
        "summary": summary,
        "donor_audit": donor_audit,
        "libraries": libraries,
        "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": _peak_rss_gb(), "mini_library_pairs": sum(row["observed_pairs"] for row in libraries)},
        "decision": {
            "scanner_matched_pair_mechanism_pass": summary["all_pass"],
            "v15d_definition_mismatch_closed": summary["all_pass"],
            "promote_caller": False,
            "reason": "A materialized-read mechanism pass does not replace independent natural or wet-lab specificity validation.",
        },
        "limitations": [
            "Reads are fixed-insert V15a simulations from complete natural genomes, not wet-lab libraries.",
            "Only four biological genomes are represented; contexts and FASTQ seeds are nested technical conditions.",
            "Construction deliberately selects transformable pairs and cannot estimate their natural prevalence.",
            "Mini-libraries fix branch bandwidth at six and test mechanism rather than abundance sensitivity.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    _write_json(outdir / RESULT_PATH.name, payload)
    _plot(payload, outdir / FIGURE_PATH.name)
    print(json.dumps({"libraries": len(libraries), "blocks": len(summary["block_audit"]), "all_pass": summary["all_pass"]}, indent=2))
    return payload


def main() -> None:
    args = parse_args()
    if args.prepare_panel:
        prepare_panel(args.panel, args.refresh_panel)
    elif args.extract_candidates:
        extract_candidates(args.panel, args.outdir / INVENTORY_PATH.name)
    elif args.prepare_contract:
        prepare_contract(args.panel, args.contract, args.refresh_contract)
    else:
        run(args.panel, args.contract, args.outdir)


if __name__ == "__main__":
    main()
