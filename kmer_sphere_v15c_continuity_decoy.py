"""V15c paired synthetic audit of branch-to-flank continuity discrimination."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import time
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kmer_sphere_v6_identity_audit import _write_json, file_sha256, load_fasta
from kmer_sphere_v7_neighborhood_audit import TARGETS, _peak_rss_gb
from kmer_sphere_v8_read_validation import _marker_index
from kmer_sphere_v8b_aggregation import candidate_calls
from kmer_sphere_v15b_flank_continuity import (
    CONTRACT_PATH as V15B_CONTRACT_PATH,
    V14_SIGNATURES_PATH,
    V7_PANEL_PATH,
    HELDOUT_PATH as V15B_HELDOUT_PATH,
    MARKERS_PATH as V15B_MARKERS_PATH,
    SELECTION_PATH as V15B_SELECTION_PATH,
    _calls,
    _flank_index,
    _metrics,
    branch_relaxed_call,
    scan_pairs_with_flanks,
)


SEED = 20260806
CONTRACT_PATH = Path("results/kmer_sphere_v15c_continuity_decoy_contract.json")
RESULT_PATH = Path("results/kmer_sphere_v15c_continuity_decoy_validation.json")
FIGURE_PATH = Path("results/kmer_sphere_v15c_continuity_decoy_summary.png")
PREREGISTRATION = "docs/kmer-sphere-v15c-continuity-decoy-preregistration.md"
FOLDS = (
    ("positive_HDE04_GCF_002224675.1", "HDE04"),
    ("positive_HDE04_GCF_054890165.1", "HDE04"),
    ("positive_HDE06_GCF_016803255.1", "HDE06"),
    ("positive_HDE06_GCF_051861805.1", "HDE06"),
)
BANDWIDTHS = (6, 7)
ANCHOR_SET_SEEDS = 3
TOPOLOGIES = (
    "anchor_only_broken",
    "left_only_broken",
    "right_only_broken",
    "balanced_unlinked_broken",
    "balanced_linked_control",
)
BROKEN_TOPOLOGIES = TOPOLOGIES[:-1]
MAX_RSS_GB = 16.0
BASES = np.asarray(list("ACGT"))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--refresh-contract", action="store_true")
    parser.add_argument("--contract", type=Path, default=CONTRACT_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    return parser.parse_args()


def _read_json_gz(path: Path) -> dict:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def _source_paths() -> dict[str, Path]:
    return {
        "v7_panel_sha256": V7_PANEL_PATH,
        "v14_signatures_sha256": V14_SIGNATURES_PATH,
        "v15b_markers_sha256": V15B_MARKERS_PATH,
        "v15b_contract_sha256": V15B_CONTRACT_PATH,
        "v15b_selection_sha256": V15B_SELECTION_PATH,
        "v15b_heldout_sha256": V15B_HELDOUT_PATH,
    }


def _verify_sources(contract: dict) -> None:
    if contract["status"] != "frozen_before_v15c_sequence_generation":
        raise RuntimeError("V15c contract is not frozen")
    for key, path in _source_paths().items():
        if contract["source_artifacts"][key] != file_sha256(path):
            raise RuntimeError(f"Frozen V15c source changed: {path}")


def _eligible_anchor_ids(fold_id: str, label: str, v14: dict, v15b: dict) -> list[str]:
    branch = {row["anchor_id"] for row in v14["folds"][fold_id]["signatures"][label]}
    flank = {row["anchor_id"] for row in v15b["folds"][fold_id]["signatures"][label]}
    return sorted(branch & flank)


def prepare_contract(path: Path = CONTRACT_PATH, refresh: bool = False) -> dict:
    if path.exists() and not refresh:
        return json.loads(path.read_text())
    v14 = _read_json_gz(V14_SIGNATURES_PATH)
    v15b = _read_json_gz(V15B_MARKERS_PATH)
    selection = json.loads(V15B_SELECTION_PATH.read_text())
    v15b_contract = json.loads(V15B_CONTRACT_PATH.read_text())
    candidate = selection["selected_candidate"]
    if candidate["candidate_id"] != "flank_o6_t6_s2_u4":
        raise RuntimeError("V15c requires the locked V15b flank_o6_t6_s2_u4 rule")
    blocks = []
    libraries = []
    for fold_id, label in FOLDS:
        eligible = _eligible_anchor_ids(fold_id, label, v14, v15b)
        if len(eligible) < max(BANDWIDTHS):
            raise RuntimeError(f"Insufficient double-sided anchors for {fold_id}/{label}")
        for bandwidth in BANDWIDTHS:
            for replicate in range(ANCHOR_SET_SEEDS):
                block_id = f"{fold_id}__w{bandwidth}__s{replicate}"
                rng = np.random.default_rng(_stable_seed(f"anchors:{block_id}"))
                anchors = rng.choice(eligible, size=bandwidth, replace=False).tolist()
                rng.shuffle(anchors)
                sides = ["left" if index < (bandwidth + 1) // 2 else "right" for index in range(bandwidth)]
                block = {
                    "block_id": block_id,
                    "fold_id": fold_id,
                    "truth_label": label,
                    "bandwidth": bandwidth,
                    "anchor_set_replicate": replicate,
                    "anchor_ids": anchors,
                    "balanced_sides": sides,
                }
                blocks.append(block)
                for topology in TOPOLOGIES:
                    library_id = f"{block_id}__{topology}"
                    libraries.append(
                        {
                            **block,
                            "library_id": library_id,
                            "topology": topology,
                            "expected_baseline_call": False,
                            "expected_branch_relaxed_call": True,
                            "expected_flank_composite_call": topology == "balanced_linked_control",
                            "pair_count": 3 * bandwidth,
                            "sequence_seed": _stable_seed(f"sequence:{library_id}"),
                        }
                    )
    libraries.sort(key=lambda row: (_stable_seed(f"run_order:{row['library_id']}"), row["library_id"]))
    for run_order, row in enumerate(libraries):
        row["run_order"] = run_order
    contract = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15c_continuity_decoy",
        "status": "frozen_before_v15c_sequence_generation",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {key: file_sha256(path) for key, path in _source_paths().items()},
        "experimental_unit": "seeded anchor-set block; topology libraries are paired transformations",
        "parameters": {
            "folds": [{"fold_id": fold, "truth_label": label} for fold, label in FOLDS],
            "bandwidths": list(BANDWIDTHS),
            "anchor_set_seeds_per_fold_bandwidth": ANCHOR_SET_SEEDS,
            "topologies": list(TOPOLOGIES),
            "pairs_per_bandwidth": 3,
            "read_length": 150,
        },
        "production_baseline": v15b_contract["baseline"],
        "matched_branch_relaxation": {
            "minimum_occupied_anchors": candidate["minimum_occupied_anchors"],
            "minimum_total_phased_fragments": candidate["minimum_total_phased_fragments"],
            "maximum_single_anchor_fraction": candidate["maximum_single_anchor_fraction"],
        },
        "flank_composite": candidate,
        "blocks": blocks,
        "libraries": libraries,
        "gates": {
            "completed_libraries": 120,
            "topology_violations": 0,
            "production_baseline_calls": 0,
            "branch_relaxed_target_misses": 0,
            "broken_flank_false_calls": 0,
            "linked_flank_misses": 0,
            "absent_label_calls": 0,
            "fully_discriminated_blocks": 24,
            "maximum_peak_rss_gb": MAX_RSS_GB,
        },
    }
    _write_json(path, contract)
    return contract


def _random_read(rng: np.random.Generator) -> str:
    return "".join(rng.choice(BASES, 150))


def _anchor_sequences(contract_row: dict, v14: dict, panel: dict) -> dict[str, dict[str, str]]:
    label = contract_row["truth_label"]
    fold_id = contract_row["fold_id"]
    source_accession = next(accession for accession, value in TARGETS.items() if value == label)
    panel_rows = {row["accession"]: row for row in panel["assemblies"]}
    _, contigs = load_fasta(Path(panel_rows[source_accession]["fasta_path"]))
    by_id = {row["anchor_id"]: row for row in v14["folds"][fold_id]["signatures"][label]}
    output = {}
    for anchor_id in contract_row["anchor_ids"]:
        row = by_id[anchor_id]
        sequence = contigs[row["contig_index"]]
        if row["start"] < 150 or row["end"] + 150 > len(sequence):
            raise RuntimeError(f"Frozen anchor has incomplete flank: {anchor_id}")
        output[anchor_id] = {
            "anchor": sequence[row["start"] : row["end"]],
            "left": sequence[row["start"] - 150 : row["start"]],
            "right": sequence[row["end"] : row["end"] + 150],
        }
    return output


def generate_pairs(design: dict, sequences: dict[str, dict[str, str]]) -> list[tuple[str, str]]:
    rng = np.random.default_rng(design["sequence_seed"])
    pairs = []
    for index, anchor_id in enumerate(design["anchor_ids"]):
        row = sequences[anchor_id]
        side = design["balanced_sides"][index]
        if design["topology"] == "anchor_only_broken":
            pairs.append((row["anchor"], _random_read(rng)))
        elif design["topology"] == "left_only_broken":
            pairs.append((row["anchor"], row["left"]))
        elif design["topology"] == "right_only_broken":
            pairs.append((row["anchor"], row["right"]))
        elif design["topology"] == "balanced_unlinked_broken":
            pairs.append((row["anchor"], _random_read(rng)))
            pairs.append((row[side], _random_read(rng)))
        elif design["topology"] == "balanced_linked_control":
            pairs.append((row["anchor"], row[side]))
        else:
            raise ValueError(f"Unknown topology: {design['topology']}")
    while len(pairs) < design["pair_count"]:
        pairs.append((_random_read(rng), _random_read(rng)))
    if len(pairs) != design["pair_count"]:
        raise RuntimeError("Pair balancing failed")
    rng.shuffle(pairs)
    return pairs


def _expected_topology(design: dict) -> dict:
    bandwidth = design["bandwidth"]
    topology = design["topology"]
    left_expected = right_expected = union_expected = 0
    if topology == "left_only_broken":
        left_expected = union_expected = bandwidth
    elif topology == "right_only_broken":
        right_expected = union_expected = bandwidth
    elif topology == "balanced_linked_control":
        left_expected = sum(side == "left" for side in design["balanced_sides"])
        right_expected = sum(side == "right" for side in design["balanced_sides"])
        union_expected = bandwidth
    return {
        "occupied": bandwidth,
        "total": bandwidth,
        "concentration": 1 / bandwidth,
        "left": left_expected,
        "right": right_expected,
        "union": union_expected,
        "pairs": 3 * bandwidth,
    }


def _topology_exact(design: dict, metrics: dict, pair_count: int) -> bool:
    expected = _expected_topology(design)
    return (
        metrics["anchors_with_any_phased_fragment"] == expected["occupied"]
        and metrics["total_phased_fragments"] == expected["total"]
        and abs(metrics["maximum_single_anchor_fraction"] - expected["concentration"]) < 1e-12
        and metrics["left_linked_anchors"] == expected["left"]
        and metrics["right_linked_anchors"] == expected["right"]
        and metrics["linked_union_anchors"] == expected["union"]
        and pair_count == expected["pairs"]
    )


def _summarize(contract: dict, libraries: list[dict]) -> dict:
    broken = [row for row in libraries if row["topology"] in BROKEN_TOPOLOGIES]
    linked = [row for row in libraries if row["topology"] == "balanced_linked_control"]
    by_block: dict[str, list[dict]] = defaultdict(list)
    for row in libraries:
        by_block[row["block_id"]].append(row)
    block_audit = []
    for block_id, rows in sorted(by_block.items()):
        complete = len(rows) == len(TOPOLOGIES)
        branch_all = all(row["truth_label"] in row["branch_relaxed_calls"] for row in rows)
        flank_broken_silent = all(
            row["truth_label"] not in row["flank_composite_calls"]
            for row in rows if row["topology"] in BROKEN_TOPOLOGIES
        )
        flank_linked_calls = all(
            row["truth_label"] in row["flank_composite_calls"]
            for row in rows if row["topology"] == "balanced_linked_control"
        )
        block_audit.append(
            {
                "block_id": block_id,
                "complete": complete,
                "branch_relaxed_calls_all": branch_all,
                "flank_rejects_all_broken": flank_broken_silent,
                "flank_calls_linked_control": flank_linked_calls,
                "fully_discriminated": complete and branch_all and flank_broken_silent and flank_linked_calls,
            }
        )
    values = {
        "completed_libraries": len(libraries),
        "topology_violations": sum(not row["topology_exact"] for row in libraries),
        "production_baseline_calls": sum(row["truth_label"] in row["production_baseline_calls"] for row in libraries),
        "branch_relaxed_target_misses": sum(row["truth_label"] not in row["branch_relaxed_calls"] for row in libraries),
        "broken_flank_false_calls": sum(row["truth_label"] in row["flank_composite_calls"] for row in broken),
        "linked_flank_misses": sum(row["truth_label"] not in row["flank_composite_calls"] for row in linked),
        "absent_label_calls": sum(
            other in calls
            for row in libraries
            for other in ({"HDE04", "HDE06"} - {row["truth_label"]})
            for calls in (row["production_baseline_calls"], row["branch_relaxed_calls"], row["flank_composite_calls"])
        ),
        "fully_discriminated_blocks": sum(row["fully_discriminated"] for row in block_audit),
    }
    gates = {}
    for key, value in values.items():
        threshold = contract["gates"][key]
        if key in ("completed_libraries", "fully_discriminated_blocks"):
            passed = value == threshold
        else:
            passed = value == 0
        gates[key] = {"value": value, "threshold": threshold, "pass": passed}
    peak = _peak_rss_gb()
    gates["peak_rss_gb"] = {"value": peak, "threshold": MAX_RSS_GB, "pass": peak < MAX_RSS_GB}
    topology_table = []
    for topology in TOPOLOGIES:
        rows = [row for row in libraries if row["topology"] == topology]
        topology_table.append(
            {
                "topology": topology,
                "libraries": len(rows),
                "production_baseline_calls": sum(row["truth_label"] in row["production_baseline_calls"] for row in rows),
                "branch_relaxed_calls": sum(row["truth_label"] in row["branch_relaxed_calls"] for row in rows),
                "flank_composite_calls": sum(row["truth_label"] in row["flank_composite_calls"] for row in rows),
                "median_left_links": float(np.median([row["target_metrics"]["left_linked_anchors"] for row in rows])),
                "median_right_links": float(np.median([row["target_metrics"]["right_linked_anchors"] for row in rows])),
            }
        )
    return {
        "gates": gates,
        "all_pass": all(gate["pass"] for gate in gates.values()),
        "topology_table": topology_table,
        "block_audit": block_audit,
        "experimental_units": len(block_audit),
        "transformed_libraries": len(libraries),
    }


def _plot(payload: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))
    table = payload["summary"]["topology_table"]
    labels = [row["topology"].replace("_broken", "").replace("balanced_", "bal.\n").replace("_", "\n") for row in table]
    x = np.arange(len(table))
    width = 0.25
    axes[0].bar(x - width, [row["production_baseline_calls"] for row in table], width, label="o8/t8 baseline", color="#9aa0a6")
    axes[0].bar(x, [row["branch_relaxed_calls"] for row in table], width, label="branch o6/t6", color="#ed7d31")
    axes[0].bar(x + width, [row["flank_composite_calls"] for row in table], width, label="flank composite", color="#4c956c")
    axes[0].set_xticks(x, labels, fontsize=8)
    axes[0].set(ylabel="target calls / 24 libraries", ylim=(0, 26), title="Frozen caller comparison")
    axes[0].legend(frameon=False, fontsize=8)

    axes[1].bar(x - 0.18, [row["median_left_links"] for row in table], 0.36, label="left", color="#2878b5")
    axes[1].bar(x + 0.18, [row["median_right_links"] for row in table], 0.36, label="right", color="#c45230")
    axes[1].set_xticks(x, labels, fontsize=8)
    axes[1].set(ylabel="median linked anchors", title="Observed pair topology")
    axes[1].legend(frameon=False, fontsize=8)

    blocks = payload["summary"]["block_audit"]
    groups = []
    for label in ("HDE04", "HDE06"):
        for bandwidth in BANDWIDTHS:
            selected = [row for row in payload["libraries"] if row["truth_label"] == label and row["bandwidth"] == bandwidth]
            ids = {row["block_id"] for row in selected}
            passed = sum(next(item for item in blocks if item["block_id"] == block)["fully_discriminated"] for block in ids)
            groups.append((f"{label}\nw{bandwidth}", passed, len(ids)))
    axes[2].bar([row[0] for row in groups], [row[1] for row in groups], color=["#2878b5", "#6a9bd4", "#c45230", "#e07a5f"])
    axes[2].set(ylabel="fully discriminated blocks", ylim=(0, 6.6), title="Paired block replication")
    for index, (_, passed, total) in enumerate(groups):
        axes[2].text(index, passed + 0.08, f"{passed}/{total}", ha="center")
    figure.suptitle("V15c controlled continuity-breaking decoy audit")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def run(contract_path: Path = CONTRACT_PATH, outdir: Path = Path("results")) -> dict:
    started = time.perf_counter()
    contract = json.loads(contract_path.read_text())
    _verify_sources(contract)
    panel = json.loads(V7_PANEL_PATH.read_text())
    v14 = _read_json_gz(V14_SIGNATURES_PATH)
    v15b = _read_json_gz(V15B_MARKERS_PATH)
    libraries = []
    for number, design in enumerate(sorted(contract["libraries"], key=lambda row: row["run_order"]), start=1):
        branch_signatures = v14["folds"][design["fold_id"]]["signatures"]
        branch_index = _marker_index({"signatures": branch_signatures})
        flank_index = _flank_index(v15b["folds"][design["fold_id"]]["signatures"], branch_index[3])
        sequences = _anchor_sequences(design, v14, panel)
        pairs = generate_pairs(design, sequences)
        counts, left, right = scan_pairs_with_flanks(pairs, branch_index, flank_index)
        indexes_by_label = {
            label: [index for index, key in enumerate(branch_index[3]) if key[0] == label]
            for label in ("HDE04", "HDE06")
        }
        metrics = {
            label: _metrics(counts[indexes], left[indexes], right[indexes])
            for label, indexes in indexes_by_label.items()
        }
        baseline_calls = candidate_calls(metrics, contract["production_baseline"])
        branch_calls = sorted(
            label for label, values in metrics.items()
            if branch_relaxed_call(values, contract["flank_composite"])
        )
        _, flank_calls = _calls(metrics, contract["production_baseline"], contract["flank_composite"])
        target_metrics = metrics[design["truth_label"]]
        libraries.append(
            {
                **{key: design[key] for key in ("library_id", "block_id", "fold_id", "truth_label", "bandwidth", "anchor_set_replicate", "anchor_ids", "balanced_sides", "topology", "pair_count", "run_order")},
                "observed_pairs": len(pairs),
                "target_metrics": target_metrics,
                "metrics_by_label": metrics,
                "production_baseline_calls": baseline_calls,
                "branch_relaxed_calls": branch_calls,
                "flank_composite_calls": flank_calls,
                "topology_exact": _topology_exact(design, target_metrics, len(pairs)),
            }
        )
        if number % 20 == 0:
            print(f"[V15c library {number:03d}/{len(contract['libraries'])}]", flush=True)
    summary = _summarize(contract, libraries)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v15c_continuity_decoy",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "contract_sha256": file_sha256(contract_path),
        "summary": summary,
        "libraries": libraries,
        "resource": {
            "elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": _peak_rss_gb(),
            "synthetic_pairs": sum(row["observed_pairs"] for row in libraries),
        },
        "decision": {
            "mechanism_demonstrated": summary["all_pass"],
            "promote_caller": False,
            "reason": "Controlled constructs test logical discrimination but do not establish natural-decoy prevalence or real-sample specificity gain.",
        },
        "limitations": [
            "Synthetic anchor/flank constructs are deliberately adversarial and are not biological genomes or empirical libraries.",
            "The experimental unit is the seeded anchor set; topology libraries and reads are paired repeated measurements.",
            "Passing demonstrates implemented logical discrimination, not open-world false-positive performance.",
            "The production baseline remains unchanged because V15c supplies no new biological heldout genomes.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    _write_json(outdir / RESULT_PATH.name, payload)
    _plot(payload, outdir / FIGURE_PATH.name)
    print(json.dumps({"libraries": len(libraries), "blocks": len(summary["block_audit"]), "all_pass": summary["all_pass"]}, indent=2))
    return payload


def main() -> None:
    args = parse_args()
    if args.prepare_contract:
        prepare_contract(args.contract, args.refresh_contract)
    else:
        run(args.contract, args.outdir)


if __name__ == "__main__":
    main()
