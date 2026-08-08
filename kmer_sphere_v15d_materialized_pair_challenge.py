"""V15d mate-perturbation audit using materialized V15a FASTQ reads."""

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
    HELDOUT_PATH as V15B_HELDOUT_PATH,
    MARKERS_PATH as V15B_MARKERS_PATH,
    SELECTION_PATH as V15B_SELECTION_PATH,
    V14_SIGNATURES_PATH,
    V15A_RESULT_PATH,
    _calls,
    _flank_index,
    _metrics,
    branch_relaxed_call,
    scan_pairs_with_flanks,
)


SEED = 20260806
PANEL_PATH = Path("results/kmer_sphere_v15d_materialized_pair_panel.json")
INVENTORY_PATH = Path("results/kmer_sphere_v15d_materialized_pair_inventory.json.gz")
CONTRACT_PATH = Path("results/kmer_sphere_v15d_materialized_pair_contract.json")
RESULT_PATH = Path("results/kmer_sphere_v15d_materialized_pair_validation.json")
FIGURE_PATH = Path("results/kmer_sphere_v15d_materialized_pair_summary.png")
PREREGISTRATION = "docs/kmer-sphere-v15d-materialized-pair-challenge-preregistration.md"
TARGET_DEPTH = 0.5
SELECTED_ANCHORS = 6
SIDE_ANCHORS = 3
MINI_LIBRARY_PAIRS = 1_000
TREATMENTS = ("intact_linked_control", "mate_rotated_decoy", "negative_mate_replaced_decoy")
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


def _read_json_gz(path: Path) -> dict:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def _write_json_gz(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", compresslevel=9) as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def _sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _source_hashes() -> dict[str, Path]:
    return {
        "v14_signatures_sha256": V14_SIGNATURES_PATH,
        "v15a_result_sha256": V15A_RESULT_PATH,
        "v15b_contract_sha256": V15B_CONTRACT_PATH,
        "v15b_markers_sha256": V15B_MARKERS_PATH,
        "v15b_selection_sha256": V15B_SELECTION_PATH,
        "v15b_heldout_sha256": V15B_HELDOUT_PATH,
    }


def _verify_panel(panel: dict, panel_path: Path = PANEL_PATH) -> None:
    if panel["status"] != "frozen_before_materialized_pair_candidate_extraction":
        raise RuntimeError("V15d source panel is not frozen")
    for key, path in _source_hashes().items():
        if panel["source_artifacts"][key] != file_sha256(path):
            raise RuntimeError(f"Frozen V15d source changed: {path}")
    for row in panel["source_libraries"] + panel["donor_libraries"]:
        if file_sha256(Path(row["r1"])) != row["r1_sha256"] or file_sha256(Path(row["r2"])) != row["r2_sha256"]:
            raise RuntimeError(f"Frozen FASTQ changed: {row['library_id']}")


def prepare_panel(path: Path = PANEL_PATH, refresh: bool = False) -> dict:
    if path.exists() and not refresh:
        return json.loads(path.read_text())
    v15a = json.loads(V15A_RESULT_PATH.read_text())
    v15b = json.loads(V15B_HELDOUT_PATH.read_text())
    heldout_ids = {row["library_id"] for row in v15b["heldout_libraries"]}
    rows = {row["library_id"]: row for row in v15a["libraries"] if row["library_id"] in heldout_ids}

    def source_row(row: dict) -> dict:
        return {
            "library_id": row["library_id"],
            "fold_id": row["fold_id"],
            "category": row["category"],
            "test_accession": row["test_accession"],
            "truth_label": row["truth_label"],
            "target_depth": row["target_depth"],
            "context": row["context"],
            "technical_replicate": row["technical_replicate"],
            "r1": row["artifacts"]["r1"],
            "r2": row["artifacts"]["r2"],
            "r1_sha256": row["artifacts"]["r1_sha256"],
            "r2_sha256": row["artifacts"]["r2_sha256"],
        }

    sources = [
        source_row(row) for row in rows.values()
        if row["category"] == "positive_holdout" and float(row["target_depth"]) == TARGET_DEPTH
    ]
    donors = [source_row(row) for row in rows.values() if row["category"] == "strict_negative_holdout"]
    sources.sort(key=lambda row: row["library_id"])
    donors.sort(key=lambda row: row["library_id"])
    if len(sources) != 16 or len(donors) != 4:
        raise RuntimeError(f"Expected 16 sources and four donors, found {len(sources)}/{len(donors)}")
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15d_materialized_pair_source_panel",
        "status": "frozen_before_materialized_pair_candidate_extraction",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {key: file_sha256(path) for key, path in _source_hashes().items()},
        "eligibility": {
            "target_branch_anchors_per_pair": 1,
            "minimum_branch_islands_in_one_mate": 2,
            "branch_mate_flank_links": 0,
            "other_mate_declared_side_links": 1,
            "opposite_label_branch_counts": 0,
            "selection_requires_distinct_anchors": True,
            "selected_left_anchors": SIDE_ANCHORS,
            "selected_right_anchors": SIDE_ANCHORS,
        },
        "source_libraries": sources,
        "donor_libraries": donors,
    }
    _write_json(path, payload)
    return payload


def _candidate_events(
    pairs: list[tuple[str, str]], branch_index: tuple, flank_index: tuple, target_indexes: set[int]
) -> list[tuple[int, int, int, str]]:
    branch_codes, branch_anchor, branch_island, anchor_keys = branch_index
    flank_codes, flank_anchor, flank_side = flank_index
    anchor_count = len(anchor_keys)
    sequence = "".join(read + "N" for pair in pairs for read in pair)
    codes, positions = canonical_codes_with_positions(sequence, MARKER_K)
    segment_length = READ_LENGTH + 1

    indexes = np.searchsorted(branch_codes, codes)
    valid = indexes < len(branch_codes)
    matched = valid.copy()
    matched[valid] = branch_codes[indexes[valid]] == codes[valid]
    if not matched.any():
        return []
    marker_indexes = indexes[matched]
    read_indexes = positions[matched] // segment_length
    groups = read_indexes * anchor_count + branch_anchor[marker_indexes]
    island_base = int(branch_island.max()) + 1
    distinct = np.unique(groups * island_base + branch_island[marker_indexes])
    supported_groups, island_counts = np.unique(distinct // island_base, return_counts=True)
    supported_groups = supported_groups[island_counts >= 2]

    findex = np.searchsorted(flank_codes, codes)
    fvalid = findex < len(flank_codes)
    fmatched = fvalid.copy()
    fmatched[fvalid] = flank_codes[findex[fvalid]] == codes[fvalid]
    side_keys: set[int] = set()
    if fmatched.any():
        fmarkers = findex[fmatched]
        freads = positions[fmatched] // segment_length
        fgroups = freads * anchor_count + flank_anchor[fmarkers]
        side_keys = set(int(value) for value in np.unique(fgroups * 2 + flank_side[fmarkers]))

    events = []
    for group in supported_groups:
        read_index = int(group // anchor_count)
        anchor_index = int(group % anchor_count)
        if anchor_index not in target_indexes:
            continue
        own = read_index * anchor_count + anchor_index
        mate = (read_index ^ 1) * anchor_count + anchor_index
        own_sides = [side for side in (0, 1) if own * 2 + side in side_keys]
        mate_sides = [side for side in (0, 1) if mate * 2 + side in side_keys]
        if own_sides or len(mate_sides) != 1:
            continue
        events.append((read_index // 2, anchor_index, read_index % 2, "left" if mate_sides[0] == 0 else "right"))
    return events


def _validate_candidate(
    pair: tuple[str, str], anchor_index: int, branch_mate: int, side: str,
    branch_index: tuple, flank_index: tuple, target_indexes: list[int], opposite_indexes: list[int]
) -> bool:
    counts, left, right = scan_pairs_with_flanks([pair], branch_index, flank_index)
    expected_side = left if side == "left" else right
    other_side = right if side == "left" else left
    branch_read = pair[branch_mate]
    isolated = (branch_read, "N" * READ_LENGTH) if branch_mate == 0 else ("N" * READ_LENGTH, branch_read)
    icounts, ileft, iright = scan_pairs_with_flanks([isolated], branch_index, flank_index)
    return (
        int(counts[target_indexes].sum()) == 1
        and int(counts[anchor_index]) == 1
        and int(counts[opposite_indexes].sum()) == 0
        and int(expected_side[target_indexes].sum()) == 1
        and int(expected_side[anchor_index]) == 1
        and int(other_side[target_indexes].sum()) == 0
        and int(icounts[target_indexes].sum()) == 1
        and int(icounts[anchor_index]) == 1
        and int(ileft[target_indexes].sum() + iright[target_indexes].sum()) == 0
    )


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
        target_indexes = [i for i, key in enumerate(branch_index[3]) if key[0] == source["truth_label"]]
        opposite_indexes = [i for i, key in enumerate(branch_index[3]) if key[0] != source["truth_label"]]
        candidates = {}
        pair_offset = 0
        parsed_pairs = 0
        for batch in _iter_fastq_pairs(Path(source["r1"]), Path(source["r2"])):
            events = _candidate_events(batch, branch_index, flank_index, set(target_indexes))
            events_by_pair: dict[int, list[tuple[int, int, str]]] = defaultdict(list)
            for pair_index, anchor_index, branch_mate, side in events:
                events_by_pair[pair_index].append((anchor_index, branch_mate, side))
            for pair_index, rows in events_by_pair.items():
                if len(rows) != 1:
                    continue
                anchor_index, branch_mate, side = rows[0]
                pair = batch[pair_index]
                if not _validate_candidate(pair, anchor_index, branch_mate, side, branch_index, flank_index, target_indexes, opposite_indexes):
                    continue
                anchor_id = branch_index[3][anchor_index][1]
                key = (anchor_id, side)
                if key in candidates:
                    continue
                global_pair = pair_offset + pair_index
                candidates[key] = {
                    "candidate_id": hashlib.sha256(f"{source['library_id']}:{global_pair}:{anchor_id}:{side}".encode()).hexdigest()[:24],
                    "source_pair_index": global_pair,
                    "anchor_id": anchor_id,
                    "side": side,
                    "branch_mate": branch_mate,
                    "r1": pair[0],
                    "r2": pair[1],
                    "r1_sha256": _sha256_text(pair[0]),
                    "r2_sha256": _sha256_text(pair[1]),
                }
            pair_offset += len(batch)
            parsed_pairs += len(batch)
        rows = sorted(candidates.values(), key=lambda row: (row["side"], row["anchor_id"], row["candidate_id"]))
        inventories.append(
            {
                "library_id": source["library_id"],
                "fold_id": source["fold_id"],
                "truth_label": source["truth_label"],
                "test_accession": source["test_accession"],
                "context": source["context"],
                "technical_replicate": source["technical_replicate"],
                "parsed_pairs": parsed_pairs,
                "left_distinct_anchors": sum(row["side"] == "left" for row in rows),
                "right_distinct_anchors": sum(row["side"] == "right" for row in rows),
                "candidates": rows,
            }
        )
        print(f"[V15d candidate source {number:02d}/{len(panel['source_libraries'])}] {len(rows)} anchors", flush=True)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15d_materialized_pair_inventory",
        "status": "complete_before_pair_set_selection",
        "panel_sha256": file_sha256(panel_path),
        "sources": inventories,
        "resource": {"elapsed_seconds": time.perf_counter() - started, "peak_rss_gb": _peak_rss_gb()},
    }
    _write_json_gz(path, payload)
    return payload


def _select_candidates(rows: list[dict], seed: int) -> list[dict] | None:
    by_side_anchor = {(row["side"], row["anchor_id"]): row for row in rows}
    left = sorted({row["anchor_id"] for row in rows if row["side"] == "left"}, key=lambda value: (_stable_seed(f"{seed}:left:{value}"), value))
    right = sorted({row["anchor_id"] for row in rows if row["side"] == "right"}, key=lambda value: (_stable_seed(f"{seed}:right:{value}"), value))
    for left_ids in itertools.combinations(left, SIDE_ANCHORS):
        available_right = [anchor for anchor in right if anchor not in left_ids]
        if len(available_right) < SIDE_ANCHORS:
            continue
        right_ids = available_right[:SIDE_ANCHORS]
        selected = [by_side_anchor[("left", anchor)] for anchor in left_ids]
        selected += [by_side_anchor[("right", anchor)] for anchor in right_ids]
        return selected
    return None


def _plot_feasibility(payload: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))
    rows = payload["feasibility"]["sources"]
    x = np.arange(len(rows))
    axes[0].bar(x - 0.18, [row["left_distinct_anchors"] for row in rows], 0.36, label="left", color="#2878b5")
    axes[0].bar(x + 0.18, [row["right_distinct_anchors"] for row in rows], 0.36, label="right", color="#c45230")
    axes[0].axhline(SIDE_ANCHORS, color="#555555", linestyle=":", linewidth=1)
    axes[0].set(xlabel="source FASTQ block", ylabel="eligible distinct anchors", title="Strict cross-mate availability")
    axes[0].set_xticks(x, [str(i + 1) for i in x], fontsize=7)
    axes[0].legend(frameon=False)

    labels = []
    feasible = []
    total = []
    for label in ("HDE04", "HDE06"):
        for context in ("outside_background", "opposite_neighborhood_10x"):
            chosen = [row for row in rows if row["truth_label"] == label and row["context"] == context]
            labels.append(f"{label}\n{'outside' if context == 'outside_background' else 'opposite'}")
            feasible.append(sum(row["balanced_six_feasible"] for row in chosen))
            total.append(len(chosen))
    axes[1].bar(labels, feasible, color=["#2878b5", "#6a9bd4", "#c45230", "#e07a5f"])
    axes[1].axhline(4, color="#555555", linestyle=":", linewidth=1)
    axes[1].set(ylabel="feasible source blocks", ylim=(0, 4.5), title="Label/context feasibility")
    for index, (value, denominator) in enumerate(zip(feasible, total)):
        axes[1].text(index, value + 0.06, f"{value}/{denominator}", ha="center")

    gates = payload["gates"]
    names = ["sources\nscanned", "balanced\nblocks", "zero missing"]
    passed = [gates[key]["pass"] for key in ("source_libraries_scanned", "balanced_six_source_blocks", "infeasible_source_blocks")]
    axes[2].bar(names, [1 if value else 0 for value in passed], color=["#4c956c" if value else "#c45230" for value in passed])
    axes[2].set(ylim=(0, 1.15), yticks=[0, 1], yticklabels=["fail", "pass"], title="Preregistered feasibility gates")
    figure.suptitle("V15d materialized-pair feasibility stop")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def _write_feasibility_stop(
    panel_path: Path,
    contract_path: Path,
    feasibility: list[dict],
    selected_blocks: list[dict],
) -> dict:
    feasible = sum(row["balanced_six_feasible"] for row in feasibility)
    missing = len(feasibility) - feasible
    inventory_peak = float(_read_json_gz(INVENTORY_PATH)["resource"]["peak_rss_gb"])
    peak = max(_peak_rss_gb(), inventory_peak)
    gates = {
        "source_libraries_scanned": {"value": len(feasibility), "threshold": 16, "pass": len(feasibility) == 16},
        "balanced_six_source_blocks": {"value": feasible, "threshold": 16, "pass": feasible == 16},
        "infeasible_source_blocks": {"value": missing, "threshold": 0, "pass": missing == 0},
        "peak_rss_gb": {"value": peak, "threshold": MAX_RSS_GB, "pass": peak < MAX_RSS_GB},
    }
    contract = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15d_materialized_pair_challenge",
        "status": "stopped_before_mate_perturbation_due_to_infeasible_sources",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "inventory_sha256": file_sha256(INVENTORY_PATH),
        "required_source_blocks": 16,
        "feasible_source_blocks": feasible,
        "infeasible_source_blocks": missing,
        "feasibility": feasibility,
        "provisionally_selectable_blocks": selected_blocks,
        "libraries": [],
        "mate_perturbation_authorized": False,
    }
    _write_json(contract_path, contract)
    result = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15d_materialized_pair_challenge",
        "status": "complete_preregistered_feasibility_stop",
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "inventory_sha256": file_sha256(INVENTORY_PATH),
        "contract_sha256": file_sha256(contract_path),
        "feasibility": {
            "sources": feasibility,
            "source_libraries": len(feasibility),
            "feasible_balanced_six": feasible,
            "infeasible_balanced_six": missing,
            "parsed_source_pairs": sum(row["parsed_pairs"] for row in feasibility),
            "eligible_anchor_side_pairs": sum(row["candidate_anchor_side_pairs"] for row in feasibility),
        },
        "gates": gates,
        "all_pass": all(gate["pass"] for gate in gates.values()),
        "mate_perturbation_performed": False,
        "caller_comparison_performed": False,
        "decision": {
            "v15d_primary_design_feasible": False,
            "promote_caller": False,
            "reason": "Four of sixteen frozen 0.5x source FASTQs lack six distinct strict cross-mate anchors balanced three per side.",
        },
        "resource": {"peak_rss_gb": peak},
        "next_authorized_step": (
            "Freeze a separate higher-depth or scanner-matched pair-topology design; "
            "do not lower the V15d eligibility threshold post hoc."
        ),
        "limitations": [
            "This is a preregistered feasibility result; no mate perturbation or caller outcome was generated.",
            "Strict eligibility requires a fully phased branch in one mate and its side-flank evidence exclusively in the other, which is narrower than the V15b aggregate link definition.",
            "The 16 FASTQs represent four biological genomes with contexts and seeds nested within genome.",
        ],
    }
    _write_json(RESULT_PATH, result)
    _plot_feasibility(result, FIGURE_PATH)
    print(json.dumps({"source_libraries": len(feasibility), "feasible": feasible, "infeasible": missing, "mate_perturbation_authorized": False}, indent=2))
    return contract


def prepare_contract(panel_path: Path = PANEL_PATH, contract_path: Path = CONTRACT_PATH, refresh: bool = False) -> dict:
    if contract_path.exists() and not refresh:
        return json.loads(contract_path.read_text())
    panel = json.loads(panel_path.read_text())
    _verify_panel(panel, panel_path)
    inventory = _read_json_gz(INVENTORY_PATH)
    if inventory["panel_sha256"] != file_sha256(panel_path):
        raise RuntimeError("Candidate inventory does not match frozen V15d panel")
    source_index = {row["library_id"]: row for row in panel["source_libraries"]}
    donors = panel["donor_libraries"]
    blocks = []
    libraries = []
    feasibility = []
    for index, row in enumerate(sorted(inventory["sources"], key=lambda item: item["library_id"])):
        selected = _select_candidates(row["candidates"], _stable_seed(f"selection:{row['library_id']}"))
        feasibility.append(
            {
                "library_id": row["library_id"],
                "fold_id": row["fold_id"],
                "truth_label": row["truth_label"],
                "test_accession": row["test_accession"],
                "context": row["context"],
                "technical_replicate": row["technical_replicate"],
                "parsed_pairs": row["parsed_pairs"],
                "left_distinct_anchors": row["left_distinct_anchors"],
                "right_distinct_anchors": row["right_distinct_anchors"],
                "candidate_anchor_side_pairs": len(row["candidates"]),
                "balanced_six_feasible": selected is not None,
                "failure_reason": None if selected is not None else "requires >=3 left and >=3 right candidates on six distinct anchors",
            }
        )
        if selected is None:
            continue
        donor = donors[index % len(donors)]
        block = {
            "block_id": row["library_id"],
            "source_library_id": row["library_id"],
            "fold_id": row["fold_id"],
            "truth_label": row["truth_label"],
            "test_accession": row["test_accession"],
            "context": row["context"],
            "technical_replicate": row["technical_replicate"],
            "selected_candidate_ids": [item["candidate_id"] for item in selected],
            "selected_anchor_ids": [item["anchor_id"] for item in selected],
            "selected_sides": [item["side"] for item in selected],
            "donor_library_id": donor["library_id"],
        }
        blocks.append(block)
        for treatment in TREATMENTS:
            library_id = f"{row['library_id']}__{treatment}"
            libraries.append({**block, "library_id": library_id, "treatment": treatment, "pair_count": MINI_LIBRARY_PAIRS})
    if len(blocks) != len(inventory["sources"]):
        return _write_feasibility_stop(panel_path, contract_path, feasibility, blocks)
    libraries.sort(key=lambda row: (_stable_seed(f"run_order:{row['library_id']}"), row["library_id"]))
    for run_order, row in enumerate(libraries):
        row["run_order"] = run_order
    v15b_contract = json.loads(V15B_CONTRACT_PATH.read_text())
    selection = json.loads(V15B_SELECTION_PATH.read_text())
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15d_materialized_pair_challenge",
        "status": "frozen_before_mate_perturbation",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "inventory_sha256": file_sha256(INVENTORY_PATH),
        "parameters": {
            "selected_anchors": SELECTED_ANCHORS,
            "left_anchors": SIDE_ANCHORS,
            "right_anchors": SIDE_ANCHORS,
            "pairs_per_library": MINI_LIBRARY_PAIRS,
            "treatments": list(TREATMENTS),
        },
        "production_baseline": v15b_contract["baseline"],
        "flank_composite": selection["selected_candidate"],
        "matched_branch_relaxation": {
            "minimum_occupied_anchors": 6,
            "minimum_total_phased_fragments": 6,
            "maximum_single_anchor_fraction": 0.5,
        },
        "blocks": blocks,
        "libraries": libraries,
        "gates": {
            "completed_libraries": 48,
            "infeasible_source_blocks": 0,
            "topology_violations": 0,
            "branch_vector_mismatch_blocks": 0,
            "intact_rotated_read_multiset_mismatch_blocks": 0,
            "production_baseline_calls": 0,
            "branch_relaxed_target_misses": 0,
            "intact_flank_misses": 0,
            "disrupted_flank_calls": 0,
            "absent_label_calls": 0,
            "fully_discriminated_blocks": 16,
            "donor_marker_contaminated_blocks": 0,
            "maximum_peak_rss_gb": MAX_RSS_GB,
        },
        "source_library_index": {row["library_id"]: row for row in panel["source_libraries"]},
        "donor_library_index": {row["library_id"]: row for row in panel["donor_libraries"]},
    }
    _write_json(contract_path, payload)
    return payload


def _read_multiset_sha256(pairs: list[tuple[str, str]]) -> str:
    hashes = sorted(_sha256_text(read) for pair in pairs for read in pair)
    return hashlib.sha256("".join(hashes).encode()).hexdigest()


def _selected_inventory(contract: dict) -> dict[str, list[dict]]:
    inventory = _read_json_gz(INVENTORY_PATH)
    output = {}
    by_source = {row["library_id"]: row for row in inventory["sources"]}
    for block in contract["blocks"]:
        candidates = {row["candidate_id"]: row for row in by_source[block["source_library_id"]]["candidates"]}
        output[block["block_id"]] = [candidates[candidate_id] for candidate_id in block["selected_candidate_ids"]]
    return output


def _clean_donor_pairs(design: dict, branch_index: tuple, flank_index: tuple, needed: int) -> tuple[list[tuple[str, str]], int]:
    donor = design["donor_library_index"][design["donor_library_id"]]
    clean = []
    rejected = 0
    for batch in _iter_fastq_pairs(Path(donor["r1"]), Path(donor["r2"])):
        for pair in batch:
            counts, left, right = scan_pairs_with_flanks([pair], branch_index, flank_index)
            if counts.sum() == 0 and left.sum() == 0 and right.sum() == 0:
                clean.append(pair)
                if len(clean) >= needed:
                    return clean, rejected
            else:
                rejected += 1
    raise RuntimeError(f"Donor {donor['library_id']} lacks {needed} clean pairs")


def _place_pair(branch_read: str, mate_read: str, branch_mate: int) -> tuple[str, str]:
    return (branch_read, mate_read) if branch_mate == 0 else (mate_read, branch_read)


def _treatment_pairs(treatment: str, candidates: list[dict], donors: list[tuple[str, str]]) -> list[tuple[str, str]]:
    branch_reads = [row["r1"] if row["branch_mate"] == 0 else row["r2"] for row in candidates]
    flank_reads = [row["r2"] if row["branch_mate"] == 0 else row["r1"] for row in candidates]
    if treatment == "intact_linked_control":
        special = [(row["r1"], row["r2"]) for row in candidates]
    elif treatment == "mate_rotated_decoy":
        rotated = flank_reads[1:] + flank_reads[:1]
        special = [_place_pair(branch, mate, row["branch_mate"]) for branch, mate, row in zip(branch_reads, rotated, candidates)]
    elif treatment == "negative_mate_replaced_decoy":
        replacement = [pair[index % 2] for index, pair in enumerate(donors[:SELECTED_ANCHORS])]
        special = [_place_pair(branch, mate, row["branch_mate"]) for branch, mate, row in zip(branch_reads, replacement, candidates)]
    else:
        raise ValueError(f"Unknown treatment: {treatment}")
    return special + donors[SELECTED_ANCHORS : SELECTED_ANCHORS + MINI_LIBRARY_PAIRS - SELECTED_ANCHORS]


def _expected_topology(treatment: str) -> tuple[int, int, int]:
    return (3, 3, 6) if treatment == "intact_linked_control" else (0, 0, 0)


def _summarize(contract: dict, libraries: list[dict], donor_audit: list[dict]) -> dict:
    by_block: dict[str, list[dict]] = defaultdict(list)
    for row in libraries:
        by_block[row["block_id"]].append(row)
    block_audit = []
    for block_id, rows in sorted(by_block.items()):
        index = {row["treatment"]: row for row in rows}
        vectors = {tuple(row["branch_counts"]) for row in rows}
        intact = index["intact_linked_control"]
        rotated = index["mate_rotated_decoy"]
        branch_all = all(row["truth_label"] in row["branch_relaxed_calls"] for row in rows)
        flank_intact = intact["truth_label"] in intact["flank_composite_calls"]
        flank_disrupted = all(
            row["truth_label"] not in row["flank_composite_calls"]
            for row in rows if row["treatment"] != "intact_linked_control"
        )
        vector_exact = len(vectors) == 1
        multiset_exact = intact["read_multiset_sha256"] == rotated["read_multiset_sha256"]
        block_audit.append(
            {
                "block_id": block_id,
                "branch_vector_identical": vector_exact,
                "intact_rotated_read_multiset_identical": multiset_exact,
                "branch_relaxed_calls_all": branch_all,
                "flank_calls_intact": flank_intact,
                "flank_rejects_disruptions": flank_disrupted,
                "fully_discriminated": len(rows) == 3 and vector_exact and multiset_exact and branch_all and flank_intact and flank_disrupted,
            }
        )
    intact = [row for row in libraries if row["treatment"] == "intact_linked_control"]
    disrupted = [row for row in libraries if row["treatment"] != "intact_linked_control"]
    values = {
        "completed_libraries": len(libraries),
        "infeasible_source_blocks": 16 - len(block_audit),
        "topology_violations": sum(not row["topology_exact"] for row in libraries),
        "branch_vector_mismatch_blocks": sum(not row["branch_vector_identical"] for row in block_audit),
        "intact_rotated_read_multiset_mismatch_blocks": sum(not row["intact_rotated_read_multiset_identical"] for row in block_audit),
        "production_baseline_calls": sum(row["truth_label"] in row["production_baseline_calls"] for row in libraries),
        "branch_relaxed_target_misses": sum(row["truth_label"] not in row["branch_relaxed_calls"] for row in libraries),
        "intact_flank_misses": sum(row["truth_label"] not in row["flank_composite_calls"] for row in intact),
        "disrupted_flank_calls": sum(row["truth_label"] in row["flank_composite_calls"] for row in disrupted),
        "absent_label_calls": sum(
            other in calls for row in libraries for other in ({"HDE04", "HDE06"} - {row["truth_label"]})
            for calls in (row["production_baseline_calls"], row["branch_relaxed_calls"], row["flank_composite_calls"])
        ),
        "fully_discriminated_blocks": sum(row["fully_discriminated"] for row in block_audit),
        "donor_marker_contaminated_blocks": sum(row["rejected_marker_pairs"] > 0 for row in donor_audit),
    }
    gates = {}
    for key, value in values.items():
        threshold = contract["gates"][key]
        passed = value == threshold if key in ("completed_libraries", "fully_discriminated_blocks") else value == 0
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
    return {"gates": gates, "all_pass": all(gate["pass"] for gate in gates.values()), "block_audit": block_audit, "treatment_table": treatment_table}


def _plot(payload: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(14.8, 4.5))
    table = payload["summary"]["treatment_table"]
    labels = ["intact\nlinked", "mate\nrotated", "negative mate\nreplaced"]
    x = np.arange(3)
    axes[0].bar(x - 0.18, [row["branch_relaxed_calls"] for row in table], 0.36, label="branch o6/t6", color="#ed7d31")
    axes[0].bar(x + 0.18, [row["flank_composite_calls"] for row in table], 0.36, label="flank composite", color="#4c956c")
    axes[0].set_xticks(x, labels)
    axes[0].set(ylabel="target calls / 16 blocks", ylim=(0, 17.5), title="Materialized-read caller comparison")
    axes[0].legend(frameon=False)
    axes[1].bar(x - 0.18, [row["median_left_links"] for row in table], 0.36, label="left", color="#2878b5")
    axes[1].bar(x + 0.18, [row["median_right_links"] for row in table], 0.36, label="right", color="#c45230")
    axes[1].set_xticks(x, labels)
    axes[1].set(ylabel="median linked anchors", title="Observed branch--flank topology")
    axes[1].legend(frameon=False)
    block_rows = payload["summary"]["block_audit"]
    groups = []
    for label in ("HDE04", "HDE06"):
        for context in ("outside_background", "opposite_neighborhood_10x"):
            ids = {row["block_id"] for row in payload["libraries"] if row["truth_label"] == label and row["context"] == context}
            passed = sum(next(item for item in block_rows if item["block_id"] == block)["fully_discriminated"] for block in ids)
            groups.append((f"{label}\n{'outside' if context=='outside_background' else 'opposite'}", passed, len(ids)))
    axes[2].bar([row[0] for row in groups], [row[1] for row in groups], color=["#2878b5", "#6a9bd4", "#c45230", "#e07a5f"])
    axes[2].set(ylabel="fully discriminated source blocks", ylim=(0, 4.5), title="Genome/context replication")
    for i, (_, passed, total) in enumerate(groups):
        axes[2].text(i, passed + 0.06, f"{passed}/{total}", ha="center")
    figure.suptitle("V15d materialized FASTQ mate-perturbation audit")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def run(panel_path: Path = PANEL_PATH, contract_path: Path = CONTRACT_PATH, outdir: Path = Path("results")) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    _verify_panel(panel, panel_path)
    contract = json.loads(contract_path.read_text())
    if contract["status"] != "frozen_before_mate_perturbation" or contract["panel_sha256"] != file_sha256(panel_path) or contract["inventory_sha256"] != file_sha256(INVENTORY_PATH):
        raise RuntimeError("V15d execution contract is not frozen against panel/inventory")
    v14 = _read_json_gz(V14_SIGNATURES_PATH)
    v15b = _read_json_gz(V15B_MARKERS_PATH)
    selected_by_block = _selected_inventory(contract)
    donor_cache = {}
    donor_audit = []
    libraries = []
    for number, design in enumerate(sorted(contract["libraries"], key=lambda row: row["run_order"]), start=1):
        signatures = v14["folds"][design["fold_id"]]["signatures"]
        branch_index = _marker_index({"signatures": signatures})
        flank_index = _flank_index(v15b["folds"][design["fold_id"]]["signatures"], branch_index[3])
        cache_key = (design["block_id"], design["donor_library_id"])
        if cache_key not in donor_cache:
            clean, rejected = _clean_donor_pairs({**design, "donor_library_index": contract["donor_library_index"]}, branch_index, flank_index, MINI_LIBRARY_PAIRS + SELECTED_ANCHORS)
            donor_cache[cache_key] = clean
            donor_audit.append({"block_id": design["block_id"], "donor_library_id": design["donor_library_id"], "clean_pairs": len(clean), "rejected_marker_pairs": rejected})
        pairs = _treatment_pairs(design["treatment"], selected_by_block[design["block_id"]], donor_cache[cache_key])
        counts, left, right = scan_pairs_with_flanks(pairs, branch_index, flank_index)
        indexes_by_label = {label: [i for i, key in enumerate(branch_index[3]) if key[0] == label] for label in ("HDE04", "HDE06")}
        metrics = {label: _metrics(counts[indexes], left[indexes], right[indexes]) for label, indexes in indexes_by_label.items()}
        baseline_calls = candidate_calls(metrics, contract["production_baseline"])
        branch_calls = sorted(label for label, values in metrics.items() if branch_relaxed_call(values, contract["flank_composite"]))
        _, flank_calls = _calls(metrics, contract["production_baseline"], contract["flank_composite"])
        target = metrics[design["truth_label"]]
        expected_links = _expected_topology(design["treatment"])
        topology_exact = (
            len(pairs) == MINI_LIBRARY_PAIRS
            and target["anchors_with_any_phased_fragment"] == 6
            and target["total_phased_fragments"] == 6
            and abs(target["maximum_single_anchor_fraction"] - 1 / 6) < 1e-12
            and (target["left_linked_anchors"], target["right_linked_anchors"], target["linked_union_anchors"]) == expected_links
        )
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
                "topology_exact": topology_exact,
            }
        )
        if number % 8 == 0:
            print(f"[V15d library {number:02d}/{len(contract['libraries'])}]", flush=True)
    summary = _summarize(contract, libraries, donor_audit)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15d_materialized_pair_challenge",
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
            "materialized_pair_mechanism_pass": summary["all_pass"],
            "promote_caller": False,
            "reason": "Mate perturbation is applied to simulated materialized reads; independent wet-lab or natural-discordant specificity evidence is still required.",
        },
        "limitations": [
            "V15a reads originate from complete natural genomes but use uniform fixed-insert simulation and substitution errors, not wet-lab sequencing.",
            "Only four biological genomes are represented; contexts and seeds are nested technical blocks.",
            "Candidate pairs are eligibility-selected from 0.5x libraries and do not estimate prevalence of natural discordant evidence.",
            "Mini-libraries deliberately fix branch bandwidth at six and are mechanism challenges rather than abundance estimates.",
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
