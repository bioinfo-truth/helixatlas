"""Sparse cross-anchor aggregation development and fresh-seed validation."""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from copy import deepcopy
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kmer_sphere_v6_identity_audit import _write_json, file_sha256
from kmer_sphere_v7_neighborhood_audit import TARGETS, _peak_rss_gb
from kmer_sphere_v8_read_validation import (
    BASE_ERROR_RATE,
    BACKGROUND_ACCESSION,
    MIN_CALLED_ANCHORS,
    MIN_PHASED_FRAGMENTS,
    READ_LENGTH,
    _evaluate_gates,
    _marker_index,
)


SEED = 20260804
V8_PANEL_PATH = Path("results/kmer_sphere_v8_read_panel.json")
V8_RESULT_PATH = Path("results/kmer_sphere_v8_read_validation.json")
PANEL_PATH = Path("results/kmer_sphere_v8b_aggregation_panel.json")
DEVELOPMENT_PATH = Path("results/kmer_sphere_v8b_development.json")
SELECTION_PATH = Path("results/kmer_sphere_v8b_selection.json")
HELDOUT_PATH = Path("results/kmer_sphere_v8b_heldout.json")
PREREGISTRATION = "docs/kmer-sphere-v8b-aggregation-preregistration.md"
MAX_RSS_GB = 16.0


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-panel", action="store_true")
    parser.add_argument("--refresh-panel", action="store_true")
    parser.add_argument("--development-only", action="store_true")
    parser.add_argument("--panel", type=Path, default=PANEL_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    return parser.parse_args()


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def candidate_grid() -> list[dict]:
    candidates = [
        {
            "candidate_id": "v8_baseline_r2_a3",
            "mode": "v8_baseline",
            "minimum_phased_fragments_per_anchor": MIN_PHASED_FRAGMENTS,
            "minimum_called_anchors": MIN_CALLED_ANCHORS,
        }
    ]
    for occupied in (3, 5, 8):
        for total in (3, 5, 8):
            for concentration in (0.50, 0.70, 1.00):
                candidates.append(
                    {
                        "candidate_id": (
                            f"sparse_o{occupied}_t{total}_c{int(concentration * 100):03d}"
                        ),
                        "mode": "sparse_cross_anchor",
                        "minimum_occupied_anchors": occupied,
                        "minimum_total_phased_fragments": total,
                        "maximum_single_anchor_fraction": concentration,
                    }
                )
    return candidates


def _copy_library(design: dict, outcome: dict, heldout: bool) -> dict:
    row = deepcopy(design)
    row["source_library_id"] = design["library_id"]
    row["positive_submitters"] = outcome["positive_submitters"]
    if heldout:
        row["library_id"] = f"heldout__{design['library_id']}"
        row["seed"] = _stable_seed(f"heldout:{design['library_id']}")
    return row


def _heldout_two_anchor_controls(v8_panel: dict) -> list[dict]:
    rows = []
    for label in TARGETS.values():
        anchors = [row["anchor_id"] for row in v8_panel["signatures"][label][:2]]
        for replicate in range(3):
            library_id = f"heldout__two_anchor_spike_{label}_r{replicate}"
            rows.append(
                {
                    "library_id": library_id,
                    "source_library_id": None,
                    "category": "mechanism_control",
                    "condition": "two_anchor_phased_spike",
                    "components": [
                        {"accession": BACKGROUND_ACCESSION, "coverage": 10.0}
                    ],
                    "error_rate": BASE_ERROR_RATE,
                    "seed": _stable_seed(library_id),
                    "expected_labels": [],
                    "positive_submitters": {},
                    "spike": {
                        "type": "two_anchor_phased",
                        "target": label,
                        "anchors": anchors,
                        "fragments_per_anchor": 20,
                    },
                }
            )
    return rows


def prepare_panel(panel_path: Path = PANEL_PATH, refresh: bool = False) -> dict:
    if panel_path.exists() and not refresh:
        return json.loads(panel_path.read_text())
    v8_panel = json.loads(V8_PANEL_PATH.read_text())
    v8_result = json.loads(V8_RESULT_PATH.read_text())
    if v8_result["panel"]["panel_sha256"] != file_sha256(V8_PANEL_PATH):
        raise RuntimeError("V8 result does not match the frozen V8 panel")
    outcomes = {row["library_id"]: row for row in v8_result["libraries"]}
    development = [
        _copy_library(row, outcomes[row["library_id"]], heldout=False)
        for row in v8_panel["libraries"]
    ]
    heldout = [
        _copy_library(row, outcomes[row["library_id"]], heldout=True)
        for row in v8_panel["libraries"]
    ]
    heldout.extend(_heldout_two_anchor_controls(v8_panel))
    heldout.sort(
        key=lambda row: (_stable_seed(f"run_order:{row['library_id']}"), row["library_id"])
    )
    for run_order, row in enumerate(heldout):
        row["run_order"] = run_order
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v8b_sparse_cross_anchor_aggregation",
        "status": "frozen_before_v8b_development_replay_and_heldout_generation",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {
            "v8_panel_sha256": file_sha256(V8_PANEL_PATH),
            "v8_result_sha256": file_sha256(V8_RESULT_PATH),
        },
        "immutable_evidence": {
            "labels": list(TARGETS.values()),
            "signature_counts": v8_panel["signature_counts"],
            "simulation": v8_panel["parameters"]["simulation"],
            "read_length": v8_panel["parameters"]["read_length"],
            "insert_length": v8_panel["parameters"]["insert_length"],
        },
        "selection_order": [
            "maximize_minimum_low_abundance_sensitivity",
            "maximize_sum_low_abundance_sensitivity",
            "maximize_complete_dual_positive_calls",
            "prefer_more_occupied_anchors",
            "prefer_more_total_phased_fragments",
            "prefer_lower_single_anchor_concentration",
            "candidate_id",
        ],
        "candidates": candidate_grid(),
        "development_libraries": development,
        "heldout_libraries": heldout,
    }
    _write_json(panel_path, payload)
    return payload


def evidence_metrics(values: np.ndarray) -> dict:
    values = np.asarray(values, dtype=np.int64)
    positive = values[values > 0]
    total = int(values.sum())
    occupied = int(len(positive))
    return {
        "anchors_with_any_phased_fragment": occupied,
        "anchors_with_repeated_support": int((values >= 2).sum()),
        "total_phased_fragments": total,
        "maximum_single_anchor_fraction": (
            float(positive.max() / total) if total else None
        ),
        "effective_anchor_count": (
            float(total * total / np.square(positive).sum()) if total else 0.0
        ),
        "occupied_anchor_bandwidth_cv": (
            float(np.std(positive) / np.mean(positive)) if occupied else None
        ),
        "median_occupied_anchor_support": (
            float(np.median(positive)) if occupied else 0.0
        ),
    }


def candidate_calls(metrics_by_label: dict[str, dict], candidate: dict) -> list[str]:
    calls = []
    for label, metrics in metrics_by_label.items():
        if candidate["mode"] == "v8_baseline":
            passed = (
                metrics["anchors_with_repeated_support"]
                >= candidate["minimum_called_anchors"]
            )
        else:
            concentration = metrics["maximum_single_anchor_fraction"]
            passed = (
                metrics["anchors_with_any_phased_fragment"]
                >= candidate["minimum_occupied_anchors"]
                and metrics["total_phased_fragments"]
                >= candidate["minimum_total_phased_fragments"]
                and concentration is not None
                and concentration <= candidate["maximum_single_anchor_fraction"]
            )
        if passed:
            calls.append(label)
    return sorted(calls)


def _simulate_evidence(libraries: list[dict], v8_panel: dict, profiles: dict) -> list[dict]:
    _, _, _, anchor_keys = _marker_index(v8_panel)
    target_indexes = {
        label: [index for index, key in enumerate(anchor_keys) if key[0] == label]
        for label in TARGETS.values()
    }
    evidence = []
    for design in libraries:
        rng = np.random.default_rng(design["seed"])
        counts = np.zeros(len(anchor_keys), dtype=np.int32)
        total_fragments = 0
        for component in design["components"]:
            profile = profiles[component["accession"]]
            fragments = round(
                float(component["coverage"]) * profile["genome_bp"] / (2 * READ_LENGTH)
            )
            total_fragments += fragments
            masses = np.asarray(
                profile["phased_start_mass"][str(design["error_rate"])], dtype=float
            )
            counts += rng.poisson(
                fragments * masses / max(1, profile["valid_fragment_starts"])
            )
        marginal_unphased = 0
        spike = design.get("spike")
        if spike:
            if spike["type"] == "one_anchor_phased":
                index = anchor_keys.index((spike["target"], spike["anchor_id"]))
                counts[index] += spike["fragments"]
            elif spike["type"] == "two_anchor_phased":
                for anchor_id in spike["anchors"]:
                    index = anchor_keys.index((spike["target"], anchor_id))
                    counts[index] += spike["fragments_per_anchor"]
            elif spike["type"] == "three_anchor_unphased":
                marginal_unphased = spike["marginal_fragments"] * len(spike["anchors"])
            else:
                raise ValueError(f"Unknown spike type: {spike['type']}")
        by_label_counts = {
            label: counts[indexes].astype(int).tolist()
            for label, indexes in target_indexes.items()
        }
        evidence.append(
            {
                **design,
                "total_fragments": total_fragments,
                "unphased_marginal_fragments": marginal_unphased,
                "target_metrics": {
                    label: evidence_metrics(np.asarray(values))
                    for label, values in by_label_counts.items()
                },
                "anchor_counts": by_label_counts,
            }
        )
    return evidence


def _outcomes(evidence: list[dict], candidate: dict) -> list[dict]:
    rows = []
    for row in evidence:
        rows.append(
            {
                key: value
                for key, value in row.items()
                if key != "anchor_counts"
            }
            | {"calls": candidate_calls(row["target_metrics"], candidate)}
        )
    return rows


def _candidate_result(evidence: list[dict], candidate: dict) -> dict:
    outcomes = _outcomes(evidence, candidate)
    return {
        "candidate": candidate,
        "gate_summary": _evaluate_gates(outcomes),
        "library_calls": [
            {"library_id": row["library_id"], "calls": row["calls"]}
            for row in outcomes
        ],
    }


def _selection_key(result: dict) -> tuple:
    gates = result["gate_summary"]["gates"]
    candidate = result["candidate"]
    low = [gates[f"{label}_low_sensitivity"]["value"] for label in TARGETS.values()]
    return (
        -min(low),
        -sum(low),
        -gates["dual_positive_complete_calls"]["value"],
        -candidate.get("minimum_occupied_anchors", 0),
        -candidate.get("minimum_total_phased_fragments", 0),
        candidate.get("maximum_single_anchor_fraction", 1.0),
        candidate["candidate_id"],
    )


def select_candidate(candidate_results: list[dict]) -> tuple[dict | None, list[str]]:
    feasible = [row for row in candidate_results if row["gate_summary"]["all_pass"]]
    ranked = sorted(feasible, key=_selection_key)
    return (ranked[0]["candidate"] if ranked else None), [
        row["candidate"]["candidate_id"] for row in ranked
    ]


def run_development(panel_path: Path = PANEL_PATH, outdir: Path = Path("results")) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    if panel["status"] != "frozen_before_v8b_development_replay_and_heldout_generation":
        raise RuntimeError("V8b panel is not frozen")
    v8_panel = json.loads(V8_PANEL_PATH.read_text())
    v8_result = json.loads(V8_RESULT_PATH.read_text())
    evidence = _simulate_evidence(
        panel["development_libraries"], v8_panel, v8_result["assembly_profiles"]
    )
    candidate_results = [
        _candidate_result(evidence, candidate) for candidate in panel["candidates"]
    ]
    baseline = next(
        row for row in candidate_results if row["candidate"]["mode"] == "v8_baseline"
    )
    expected_calls = {
        row["library_id"]: row["calls"] for row in v8_result["libraries"]
    }
    replay_match = all(
        expected_calls[row["library_id"]] == row["calls"]
        for row in baseline["library_calls"]
    )
    if not replay_match:
        raise RuntimeError("V8 baseline replay changed an existing library call")
    selected, ranking = select_candidate(candidate_results)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v8b_sparse_cross_anchor_aggregation_development",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "v8_baseline_replay_exact": replay_match,
        "selected_candidate_id": selected["candidate_id"] if selected else None,
        "feasible_ranking": ranking,
        "candidate_results": candidate_results,
        "evidence": evidence,
        "resource": {
            "elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": _peak_rss_gb(),
        },
    }
    outdir.mkdir(parents=True, exist_ok=True)
    development_path = outdir / DEVELOPMENT_PATH.name
    _write_json(development_path, payload)
    selection = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v8b_locked_aggregation_selection",
        "status": "locked_before_fresh_seed_heldout_generation",
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "development_sha256": file_sha256(development_path),
        "selected_candidate": selected,
        "feasible_ranking": ranking,
        "heldout_opening_authorized": selected is not None,
    }
    _write_json(outdir / SELECTION_PATH.name, selection)
    print(
        json.dumps(
            {
                "development": str(development_path),
                "selected": payload["selected_candidate_id"],
                "feasible_candidates": len(ranking),
                "v8_replay_exact": replay_match,
            },
            indent=2,
        )
    )
    return payload


def _add_execution_gates(gate_summary: dict, completed: int, expected: int) -> None:
    gate_summary["gates"]["completed_libraries"] = {
        "value": completed,
        "threshold": expected,
        "pass": completed == expected,
    }
    rss = _peak_rss_gb()
    gate_summary["gates"]["peak_rss_gb"] = {
        "value": rss,
        "threshold": MAX_RSS_GB,
        "pass": rss < MAX_RSS_GB,
    }
    gate_summary["all_pass"] = all(
        gate["pass"] for gate in gate_summary["gates"].values()
    )


def _plot_summary(payload: dict, path: Path) -> None:
    conditions = ("standard", "low", "high_error")
    labels = list(TARGETS.values())
    figure, axes = plt.subplots(1, 2, figsize=(10.5, 4.5))
    x = np.arange(len(conditions))
    width = 0.18
    series = [
        ("selected", payload["selected_gate_summary"], "#2878b5"),
        ("v8 baseline", payload["baseline_gate_summary"], "#b7b7b7"),
    ]
    offsets = (-1.5 * width, -0.5 * width, 0.5 * width, 1.5 * width)
    offset_index = 0
    for name, summary, color in series:
        for label in labels:
            values = [
                summary["gates"][f"{label}_{condition}_sensitivity"]["value"]
                for condition in conditions
            ]
            axes[0].bar(
                x + offsets[offset_index], values, width,
                color=color, alpha=1.0 if label == labels[0] else 0.62,
                label=f"{name}: {label}",
            )
            offset_index += 1
    axes[0].set_xticks(x, conditions)
    axes[0].set_ylim(0, 1.05)
    axes[0].set_ylabel("held-out library sensitivity")
    axes[0].set_title("Fresh-seed sensitivity")
    axes[0].legend(frameon=False, fontsize=8)
    selected = payload["selected_gate_summary"]["gates"]
    categories = ["HDE04 absent", "HDE06 absent", "mechanism"]
    values = [
        selected["HDE04_false_positive_calls"]["value"],
        selected["HDE06_false_positive_calls"]["value"],
        selected["mechanism_control_calls"]["value"],
    ]
    axes[1].bar(categories, values, color=["#c45230", "#c45230", "#75509a"])
    for index, value in enumerate(values):
        axes[1].text(index, value + 0.03, str(value), ha="center", va="bottom")
    axes[1].set_ylim(0, max(1, max(values) + 1))
    axes[1].tick_params(axis="x", rotation=18)
    axes[1].set_ylabel("selected-rule calls")
    axes[1].set_title("Specificity and concentration controls")
    figure.suptitle("V8b sparse cross-anchor aggregation")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def run_heldout(panel_path: Path = PANEL_PATH, outdir: Path = Path("results")) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    development_path = outdir / DEVELOPMENT_PATH.name
    selection_path = outdir / SELECTION_PATH.name
    selection = json.loads(selection_path.read_text())
    if selection["status"] != "locked_before_fresh_seed_heldout_generation":
        raise RuntimeError("V8b selection is not locked")
    if selection["panel_sha256"] != file_sha256(panel_path):
        raise RuntimeError("Locked selection does not match the V8b panel")
    if selection["development_sha256"] != file_sha256(development_path):
        raise RuntimeError("Locked selection does not match development results")
    selected = selection["selected_candidate"]
    if selected is None:
        raise RuntimeError("No feasible development candidate authorized held-out generation")
    v8_panel = json.loads(V8_PANEL_PATH.read_text())
    v8_result = json.loads(V8_RESULT_PATH.read_text())
    evidence = _simulate_evidence(
        panel["heldout_libraries"], v8_panel, v8_result["assembly_profiles"]
    )
    baseline = next(row for row in panel["candidates"] if row["mode"] == "v8_baseline")
    selected_outcomes = _outcomes(evidence, selected)
    baseline_outcomes = _outcomes(evidence, baseline)
    selected_gates = _evaluate_gates(selected_outcomes)
    baseline_gates = _evaluate_gates(baseline_outcomes)
    two_anchor = [
        row for row in selected_outcomes if row["condition"] == "two_anchor_phased_spike"
    ]
    two_anchor_calls = sum(bool(row["calls"]) for row in two_anchor)
    selected_gates["gates"]["two_anchor_concentration_control_calls"] = {
        "value": two_anchor_calls,
        "threshold": 0,
        "pass": two_anchor_calls == 0 and len(two_anchor) == 6,
    }
    _add_execution_gates(selected_gates, len(evidence), len(panel["heldout_libraries"]))
    _add_execution_gates(baseline_gates, len(evidence), len(panel["heldout_libraries"]))
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v8b_sparse_cross_anchor_aggregation_heldout",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "panel_sha256": file_sha256(panel_path),
        "development_sha256": file_sha256(development_path),
        "selection_sha256": file_sha256(selection_path),
        "selected_candidate": selected,
        "selected_gate_summary": selected_gates,
        "baseline_gate_summary": baseline_gates,
        "advance_to_materialized_fastq": selected_gates["all_pass"],
        "selected_libraries": selected_outcomes,
        "baseline_library_calls": [
            {"library_id": row["library_id"], "calls": row["calls"]}
            for row in baseline_outcomes
        ],
        "evidence": evidence,
        "resource": {
            "elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": _peak_rss_gb(),
        },
        "limitations": [
            "Fresh seeds provide technical held-out replication, not new biological genomes or temporal confirmation.",
            "Poisson thinning is exact for this phased-marker caller but does not materialize FASTQ reads.",
            "Calls identify frozen neighborhoods and cannot distinguish member strains.",
            "Occupancy, concentration and effective-anchor bandwidth are not calibrated abundance estimates.",
        ],
    }
    heldout_path = outdir / HELDOUT_PATH.name
    _write_json(heldout_path, payload)
    _plot_summary(payload, outdir / "kmer_sphere_v8b_summary.png")
    print(
        json.dumps(
            {
                "heldout": str(heldout_path),
                "selected": selected["candidate_id"],
                "all_pass": selected_gates["all_pass"],
                "advance_to_materialized_fastq": payload["advance_to_materialized_fastq"],
            },
            indent=2,
        )
    )
    return payload


def main() -> None:
    args = parse_args()
    if args.prepare_panel:
        panel = prepare_panel(args.panel, args.refresh_panel)
        print(
            json.dumps(
                {
                    "panel": str(args.panel),
                    "candidates": len(panel["candidates"]),
                    "development_libraries": len(panel["development_libraries"]),
                    "heldout_libraries": len(panel["heldout_libraries"]),
                },
                indent=2,
            )
        )
    elif args.development_only:
        run_development(args.panel, args.outdir)
    else:
        run_heldout(args.panel, args.outdir)


if __name__ == "__main__":
    main()
