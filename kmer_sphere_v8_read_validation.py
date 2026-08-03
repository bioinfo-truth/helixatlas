"""Neighborhood-labelled whole-genome paired-fragment feasibility validation."""

from __future__ import annotations

import argparse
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
    merge_marker_islands,
)
from kmer_sphere_v7_neighborhood_audit import (
    MIN_CORE_PREVALENCE,
    MIN_SUBMITTER_SUPPORT,
    TARGETS,
    _peak_rss_gb,
    _popcount,
    marker_copy_counts,
)


SEED = 20260803
V7_PANEL_PATH = Path("results/kmer_sphere_v7_neighborhood_panel.json")
V7_AUDIT_PATH = Path("results/kmer_sphere_v7_neighborhood_audit.json")
V7_TABLES_PATH = Path("results/kmer_sphere_v7_neighborhood_tables.json.gz")
PANEL_PATH = Path("results/kmer_sphere_v8_read_panel.json")
PREREGISTRATION = "docs/kmer-sphere-v8-read-preregistration.md"
READ_LENGTH = 150
INSERT_LENGTH = 350
TOTAL_COVERAGE = 10.0
STANDARD_MINOR_COVERAGE = 3.0
LOW_MINOR_COVERAGE = 0.5
BASE_ERROR_RATE = 0.002
HIGH_ERROR_RATE = 0.01
MIN_PHASED_FRAGMENTS = 2
MIN_CALLED_ANCHORS = 3
BACKGROUND_ACCESSION = "GCF_025151535.1"
MIN_STANDARD_SENSITIVITY = 0.90
MIN_LOW_SENSITIVITY = 0.70
MIN_HIGH_ERROR_SENSITIVITY = 0.80
MIN_DUAL_POSITIVE_FRACTION = 5 / 6


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-panel", action="store_true")
    parser.add_argument("--refresh-panel", action="store_true")
    parser.add_argument("--panel", type=Path, default=PANEL_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    return parser.parse_args()


def _read_json_gz(path: Path) -> dict:
    import gzip

    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def _stable_seed(text: str) -> int:
    digest = hashlib.sha256(f"{SEED}:{text}".encode()).digest()
    return int.from_bytes(digest[:8], "big") & ((1 << 63) - 1)


def _label(row: dict) -> str:
    return row.get("strain") or row.get("isolate") or row["assembly_name"]


def _select_representatives(panel: dict, target_label: str) -> list[str]:
    neighborhood = panel["neighborhoods"][target_label]
    members = set(neighborhood["members"])
    row_by_accession = {row["accession"]: row for row in panel["assemblies"]}
    distance = {
        row["accession"]: row["sketch_distance"] for row in neighborhood["ranking"]
    }
    if target_label == "HDE06":
        return sorted(members, key=lambda accession: (distance[accession], accession))
    by_submitter: dict[str, list[str]] = defaultdict(list)
    for accession in members:
        by_submitter[row_by_accession[accession]["submitter"]].append(accession)
    selected = {
        min(
            accessions,
            key=lambda accession: (
                -float(row_by_accession[accession]["checkm_completeness"] or 0.0),
                row_by_accession[accession]["contig_count"],
                distance[accession],
                accession,
            ),
        )
        for accessions in by_submitter.values()
    }
    ranked_members = sorted(members, key=lambda accession: (distance[accession], accession))
    selected.update((ranked_members[0], ranked_members[-1], next(
        accession for accession, label in TARGETS.items() if label == target_label
    )))
    return sorted(selected, key=lambda accession: (distance[accession], accession))


def _candidate_anchor_markers(v7_panel: dict, v7_tables: dict) -> tuple[dict, dict]:
    row_by_accession = {row["accession"]: row for row in v7_panel["assemblies"]}
    anchor_rows: dict[str, list[dict]] = {}
    candidate_codes: dict[str, np.ndarray] = {}
    for accession, label in TARGETS.items():
        ids, sequences = load_fasta(Path(row_by_accession[accession]["fasta_path"]))
        selected = [
            row for row in v7_tables[label]["selected_anchors"] if row["challenge_survives"]
        ]
        prepared = []
        pieces = []
        for row in selected:
            sequence = sequences[row["contig_index"]][row["start"] : row["end"]]
            codes, positions = canonical_codes_with_positions(sequence, MARKER_K)
            pieces.append(codes)
            prepared.append(
                {
                    "anchor_id": row["anchor_id"],
                    "contig_id": ids[row["contig_index"]],
                    "contig_index": row["contig_index"],
                    "start": row["start"],
                    "end": row["end"],
                    "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
                    "sequence": sequence,
                    "candidate_codes": codes,
                    "candidate_positions": positions,
                }
            )
        anchor_rows[label] = prepared
        candidate_codes[label] = np.unique(np.concatenate(pieces))
    return anchor_rows, candidate_codes


def _freeze_signatures(v7_panel: dict, v7_tables: dict) -> dict[str, list[dict]]:
    anchors, candidate_codes = _candidate_anchor_markers(v7_panel, v7_tables)
    combined = np.unique(np.concatenate(list(candidate_codes.values())))
    indexes = {
        label: np.searchsorted(combined, values) for label, values in candidate_codes.items()
    }
    rows = v7_panel["assemblies"]
    neighborhoods = {
        label: set(v7_panel["neighborhoods"][label]["members"])
        for label in TARGETS.values()
    }
    submitters = sorted({row["submitter"] for row in rows})
    source_bit = {
        submitter: np.uint64(1) << np.uint64(index)
        for index, submitter in enumerate(submitters)
    }
    core_counts = {
        label: sum(
            row["accession"] in neighborhoods[label]
            and row["quality_class"] == "core_reference_quality"
            for row in rows
        )
        for label in TARGETS.values()
    }
    support = {
        label: np.zeros(len(values), dtype=np.uint16)
        for label, values in candidate_codes.items()
    }
    sources = {
        label: np.zeros(len(values), dtype=np.uint64)
        for label, values in candidate_codes.items()
    }
    outside_core = {
        label: np.zeros(len(values), dtype=bool) for label, values in candidate_codes.items()
    }
    outside_presence = {
        label: np.zeros(len(values), dtype=bool) for label, values in candidate_codes.items()
    }
    target_single = {
        label: np.zeros(len(values), dtype=bool) for label, values in candidate_codes.items()
    }
    target_accession = {label: accession for accession, label in TARGETS.items()}
    for index, row in enumerate(rows, start=1):
        _, sequences = load_fasta(Path(row["fasta_path"]))
        combined_counts = marker_copy_counts(combined, sequences)
        for label, marker_indexes in indexes.items():
            counts = combined_counts[marker_indexes]
            if row["accession"] == target_accession[label]:
                target_single[label] = counts == 1
            if row["accession"] in neighborhoods[label]:
                if row["quality_class"] == "core_reference_quality":
                    single = counts == 1
                    support[label] += single
                    sources[label][single] |= source_bit[row["submitter"]]
            elif row["quality_class"] == "core_reference_quality":
                outside_core[label] |= counts > 0
            else:
                outside_presence[label] |= counts > 0
        if index % 50 == 0:
            print(f"[signature {index:03d}/{len(rows)}]", flush=True)

    robust: dict[str, np.ndarray] = {}
    for label, values in candidate_codes.items():
        minimum = math.ceil(MIN_CORE_PREVALENCE * core_counts[label])
        mask = (
            target_single[label]
            & (support[label] >= minimum)
            & (_popcount(sources[label]) >= MIN_SUBMITTER_SUPPORT)
            & ~outside_core[label]
            & ~outside_presence[label]
        )
        robust[label] = values[mask]

    signatures: dict[str, list[dict]] = {}
    for label, rows_for_target in anchors.items():
        marker_set = robust[label]
        output = []
        for row in rows_for_target:
            codes = row.pop("candidate_codes")
            positions = row.pop("candidate_positions")
            marker_indexes = np.searchsorted(marker_set, codes)
            valid = marker_indexes < len(marker_set)
            retained = valid.copy()
            retained[valid] = marker_set[marker_indexes[valid]] == codes[valid]
            kept_codes = codes[retained]
            kept_positions = positions[retained]
            islands = [
                island
                for island in merge_marker_islands(kept_positions)
                if island["marker_count"] >= 3
            ]
            if len(islands) < 2 or islands[-1]["end"] - islands[0]["start"] < 60:
                continue
            marker_rows = []
            for code, position in zip(kept_codes, kept_positions):
                island_index = next(
                    (
                        index
                        for index, island in enumerate(islands)
                        if island["start"] <= int(position) < island["end"]
                    ),
                    None,
                )
                if island_index is not None:
                    marker_rows.append(
                        {
                            "code": int(code),
                            "position": int(position),
                            "island_index": island_index,
                        }
                    )
            if len({item["island_index"] for item in marker_rows}) < 2:
                continue
            output.append(
                {
                    **row,
                    "islands": islands,
                    "markers": marker_rows,
                    "marker_count": len(marker_rows),
                    "marker_codes_sha256": hashlib.sha256(
                        np.asarray(sorted(item["code"] for item in marker_rows), dtype=np.uint64).tobytes()
                    ).hexdigest(),
                }
            )
        signatures[label] = output
    return signatures


def _truth_labels(components: list[dict], neighborhoods: dict[str, set[str]]) -> list[str]:
    return sorted(
        label
        for label, members in neighborhoods.items()
        if any(component["accession"] in members and component["coverage"] > 0 for component in components)
    )


def _library_design(v7_panel: dict, signatures: dict) -> tuple[dict, list[dict]]:
    neighborhoods = {
        label: set(v7_panel["neighborhoods"][label]["members"])
        for label in TARGETS.values()
    }
    representatives = {
        label: _select_representatives(v7_panel, label) for label in TARGETS.values()
    }
    if any(BACKGROUND_ACCESSION in members for members in neighborhoods.values()):
        raise RuntimeError("Frozen background belongs to a target neighborhood")
    libraries: list[dict] = []

    def add(
        library_id: str,
        category: str,
        condition: str,
        components: list[dict],
        error_rate: float,
        spike: dict | None = None,
    ) -> None:
        libraries.append(
            {
                "library_id": library_id,
                "category": category,
                "condition": condition,
                "components": components,
                "error_rate": error_rate,
                "seed": _stable_seed(library_id),
                "expected_labels": _truth_labels(components, neighborhoods),
                "spike": spike,
            }
        )

    for label, accessions in representatives.items():
        for accession in accessions:
            for condition, minor_coverage, error_rate in (
                ("standard", STANDARD_MINOR_COVERAGE, BASE_ERROR_RATE),
                ("low", LOW_MINOR_COVERAGE, BASE_ERROR_RATE),
                ("high_error", STANDARD_MINOR_COVERAGE, HIGH_ERROR_RATE),
            ):
                components = [
                    {"accession": accession, "coverage": minor_coverage},
                    {
                        "accession": BACKGROUND_ACCESSION,
                        "coverage": TOTAL_COVERAGE - minor_coverage,
                    },
                ]
                add(
                    f"{label}_{condition}_{accession}",
                    "positive",
                    condition,
                    components,
                    error_rate,
                )

    for replicate in range(5):
        add(
            f"background_only_r{replicate}",
            "negative",
            "background_only",
            [{"accession": BACKGROUND_ACCESSION, "coverage": TOTAL_COVERAGE}],
            BASE_ERROR_RATE,
        )

    nearest_outside: dict[str, list[str]] = {}
    for label, neighborhood in v7_panel["neighborhoods"].items():
        members = neighborhoods[label]
        nearest_outside[label] = [
            row["accession"]
            for row in neighborhood["ranking"]
            if row["accession"] not in members
        ][:5]
    for accession in sorted(set().union(*map(set, nearest_outside.values()))):
        add(
            f"nearest_outside_{accession}",
            "negative_or_cross_neighborhood",
            "nearest_outside",
            [{"accession": accession, "coverage": TOTAL_COVERAGE}],
            BASE_ERROR_RATE,
        )
    for label, accessions in nearest_outside.items():
        for accession in accessions[:2]:
            add(
                f"nearest_outside_high_error_{label}_{accession}",
                "negative_or_cross_neighborhood",
                "nearest_outside_high_error",
                [{"accession": accession, "coverage": TOTAL_COVERAGE}],
                HIGH_ERROR_RATE,
            )

    low_quality = [
        row["accession"]
        for row in v7_panel["assemblies"]
        if row["quality_class"] == "presence_only_quality"
    ]
    for accession in low_quality:
        add(
            f"low_completeness_{accession}",
            "negative",
            "low_completeness",
            [{"accession": accession, "coverage": TOTAL_COVERAGE}],
            BASE_ERROR_RATE,
        )

    outside_mix = sorted(
        accession
        for accession in set().union(*map(set, nearest_outside.values()))
        if all(accession not in members for members in neighborhoods.values())
    )[:5]
    for replicate in range(3):
        add(
            f"outside_mix_r{replicate}",
            "negative",
            "outside_mix",
            [
                {"accession": accession, "coverage": TOTAL_COVERAGE / len(outside_mix)}
                for accession in outside_mix
            ],
            BASE_ERROR_RATE,
        )

    hde04 = next(accession for accession, label in TARGETS.items() if label == "HDE04")
    hde06 = next(accession for accession, label in TARGETS.items() if label == "HDE06")
    for error_name, error_rate in (("standard", BASE_ERROR_RATE), ("high_error", HIGH_ERROR_RATE)):
        for replicate in range(3):
            add(
                f"dual_{error_name}_r{replicate}",
                "dual_positive",
                f"dual_{error_name}",
                [
                    {"accession": hde04, "coverage": 1.5},
                    {"accession": hde06, "coverage": 1.5},
                    {"accession": BACKGROUND_ACCESSION, "coverage": 7.0},
                ],
                error_rate,
            )

    for label in TARGETS.values():
        first_anchor = signatures[label][0]["anchor_id"]
        for replicate in range(3):
            add(
                f"one_anchor_spike_{label}_r{replicate}",
                "mechanism_control",
                "one_anchor_phased_spike",
                [{"accession": BACKGROUND_ACCESSION, "coverage": TOTAL_COVERAGE}],
                BASE_ERROR_RATE,
                {"type": "one_anchor_phased", "target": label, "anchor_id": first_anchor, "fragments": 20},
            )
            add(
                f"unphased_spike_{label}_r{replicate}",
                "mechanism_control",
                "three_anchor_unphased_spike",
                [{"accession": BACKGROUND_ACCESSION, "coverage": TOTAL_COVERAGE}],
                BASE_ERROR_RATE,
                {"type": "three_anchor_unphased", "target": label, "anchors": [row["anchor_id"] for row in signatures[label][:3]], "marginal_fragments": 20},
            )

    libraries.sort(key=lambda row: (_stable_seed(f"run_order:{row['library_id']}"), row["library_id"]))
    for run_order, row in enumerate(libraries):
        row["run_order"] = run_order
    return {
        "representatives": representatives,
        "nearest_outside": nearest_outside,
        "low_quality": low_quality,
        "background": BACKGROUND_ACCESSION,
    }, libraries


def prepare_panel(panel_path: Path, refresh: bool = False) -> dict:
    if panel_path.exists() and not refresh:
        return json.loads(panel_path.read_text())
    v7_panel = json.loads(V7_PANEL_PATH.read_text())
    v7_audit = json.loads(V7_AUDIT_PATH.read_text())
    if not v7_audit["advance_to_neighborhood_read_validation"]:
        raise RuntimeError("V7 did not authorize neighborhood read validation")
    v7_tables = _read_json_gz(V7_TABLES_PATH)
    signatures = _freeze_signatures(v7_panel, v7_tables)
    selection, libraries = _library_design(v7_panel, signatures)
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v8_neighborhood_read_feasibility",
        "status": "frozen_before_v8_library_simulation",
        "seed": SEED,
        "preregistration": PREREGISTRATION,
        "source_artifacts": {
            "v7_panel_sha256": file_sha256(V7_PANEL_PATH),
            "v7_audit_sha256": file_sha256(V7_AUDIT_PATH),
            "v7_tables_sha256": file_sha256(V7_TABLES_PATH),
        },
        "parameters": {
            "read_length": READ_LENGTH,
            "insert_length": INSERT_LENGTH,
            "total_coverage": TOTAL_COVERAGE,
            "standard_minor_coverage": STANDARD_MINOR_COVERAGE,
            "low_minor_coverage": LOW_MINOR_COVERAGE,
            "base_error_rate": BASE_ERROR_RATE,
            "high_error_rate": HIGH_ERROR_RATE,
            "minimum_phased_fragments_per_anchor": MIN_PHASED_FRAGMENTS,
            "minimum_called_anchors": MIN_CALLED_ANCHORS,
            "simulation": "Poisson-thinned uniform whole-genome paired fragments",
        },
        "selection": selection,
        "signature_counts": {
            label: {
                "anchors": len(rows),
                "markers": sum(row["marker_count"] for row in rows),
                "submitter_representatives": len(selection["representatives"][label]),
            }
            for label, rows in signatures.items()
        },
        "signatures": signatures,
        "libraries": libraries,
    }
    _write_json(panel_path, payload)
    return payload


def _marker_index(panel: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[tuple[str, str]]]:
    rows = []
    anchor_keys: list[tuple[str, str]] = []
    anchor_index: dict[tuple[str, str], int] = {}
    for label, anchors in panel["signatures"].items():
        for anchor in anchors:
            key = (label, anchor["anchor_id"])
            anchor_index[key] = len(anchor_keys)
            anchor_keys.append(key)
            for marker in anchor["markers"]:
                rows.append((marker["code"], anchor_index[key], marker["island_index"]))
    rows.sort()
    codes = np.asarray([row[0] for row in rows], dtype=np.uint64)
    if len(np.unique(codes)) != len(codes):
        raise RuntimeError("V8 marker codes are not uniquely assigned to anchors")
    anchors = np.asarray([row[1] for row in rows], dtype=np.int32)
    islands = np.asarray([row[2] for row in rows], dtype=np.int16)
    return codes, anchors, islands, anchor_keys


def _assembly_marker_occurrences(
    sequences: list[str], marker_codes: np.ndarray, marker_anchor: np.ndarray, marker_island: np.ndarray
) -> dict[int, dict[int, list[tuple[int, int]]]]:
    output: dict[int, dict[int, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    for contig_index, sequence in enumerate(sequences):
        codes, positions = canonical_codes_with_positions(sequence, MARKER_K)
        indexes = np.searchsorted(marker_codes, codes)
        valid = indexes < len(marker_codes)
        matched = valid.copy()
        matched[valid] = marker_codes[indexes[valid]] == codes[valid]
        for marker_index, position in zip(indexes[matched], positions[matched]):
            output[int(marker_anchor[marker_index])][contig_index].append(
                (int(position), int(marker_island[marker_index]))
            )
    return output


def phased_start_mass(
    contig_length: int,
    marker_occurrences: list[tuple[int, int]],
    error_rate: float,
    read_length: int = READ_LENGTH,
    insert_length: int = INSERT_LENGTH,
) -> float:
    if contig_length < insert_length or len({island for _, island in marker_occurrences}) < 2:
        return 0.0
    intervals = []
    for position, island in marker_occurrences:
        intervals.append((position + MARKER_K - read_length, position, island))
        intervals.append((position + MARKER_K - insert_length, position + read_length - insert_length, island))
    left = max(0, min(value[0] for value in intervals))
    right = min(contig_length - insert_length, max(value[1] for value in intervals))
    if right < left:
        return 0.0
    starts = np.arange(left, right + 1)
    island_ids = sorted({island for _, _, island in intervals})
    q = (1.0 - error_rate) ** MARKER_K
    p0 = np.ones(len(starts), dtype=float)
    p1 = np.zeros(len(starts), dtype=float)
    for island in island_ids:
        covered = np.zeros(len(starts), dtype=np.int16)
        for interval_left, interval_right, interval_island in intervals:
            if interval_island != island:
                continue
            mask = (starts >= interval_left) & (starts <= interval_right)
            covered[mask] += 1
        hit = 1.0 - np.power(1.0 - q, covered)
        p1 = p1 * (1.0 - hit) + p0 * hit
        p0 = p0 * (1.0 - hit)
    return float(np.sum(1.0 - p0 - p1))


def _profile_assembly(
    row: dict,
    marker_codes: np.ndarray,
    marker_anchor: np.ndarray,
    marker_island: np.ndarray,
    error_rates: tuple[float, ...],
) -> dict:
    _, sequences = load_fasta(Path(row["fasta_path"]))
    occurrences = _assembly_marker_occurrences(
        sequences, marker_codes, marker_anchor, marker_island
    )
    masses = {}
    for error_rate in error_rates:
        by_anchor = np.zeros(int(marker_anchor.max()) + 1, dtype=float)
        for anchor_index, by_contig in occurrences.items():
            for contig_index, values in by_contig.items():
                by_anchor[anchor_index] += phased_start_mass(
                    len(sequences[contig_index]), values, error_rate
                )
        masses[str(error_rate)] = by_anchor.tolist()
    return {
        "accession": row["accession"],
        "genome_bp": sum(map(len, sequences)),
        "valid_fragment_starts": sum(max(0, len(sequence) - INSERT_LENGTH + 1) for sequence in sequences),
        "phased_start_mass": masses,
    }


def _evaluate_gates(libraries: list[dict]) -> dict:
    gates = {}
    for label in TARGETS.values():
        for condition, threshold in (
            ("standard", MIN_STANDARD_SENSITIVITY),
            ("low", MIN_LOW_SENSITIVITY),
            ("high_error", MIN_HIGH_ERROR_SENSITIVITY),
        ):
            rows = [
                row
                for row in libraries
                if row["condition"] == condition and label in row["expected_labels"]
            ]
            value = sum(label in row["calls"] for row in rows) / len(rows) if rows else 0.0
            gates[f"{label}_{condition}_sensitivity"] = {
                "value": value,
                "numerator": sum(label in row["calls"] for row in rows),
                "denominator": len(rows),
                "threshold": threshold,
                "pass": value >= threshold,
            }
        standard = [
            row for row in libraries if row["condition"] == "standard" and label in row["expected_labels"]
        ]
        cohorts = defaultdict(list)
        for row in standard:
            cohorts[row["positive_submitters"][label]].append(row)
        cohort_pass = all(any(label in row["calls"] for row in values) for values in cohorts.values())
        gates[f"{label}_standard_source_cohort_coverage"] = {
            "value": sum(any(label in row["calls"] for row in values) for values in cohorts.values()),
            "threshold": len(cohorts),
            "pass": cohort_pass,
        }
        absent = [row for row in libraries if label not in row["expected_labels"]]
        false_calls = sum(label in row["calls"] for row in absent)
        gates[f"{label}_false_positive_calls"] = {
            "value": false_calls,
            "threshold": 0,
            "pass": false_calls == 0,
        }
    dual = [row for row in libraries if row["category"] == "dual_positive"]
    dual_value = sum(set(row["calls"]) == set(row["expected_labels"]) for row in dual) / len(dual)
    gates["dual_positive_complete_calls"] = {
        "value": dual_value,
        "numerator": sum(set(row["calls"]) == set(row["expected_labels"]) for row in dual),
        "denominator": len(dual),
        "threshold": MIN_DUAL_POSITIVE_FRACTION,
        "pass": dual_value >= MIN_DUAL_POSITIVE_FRACTION,
    }
    controls = [row for row in libraries if row["category"] == "mechanism_control"]
    control_calls = sum(bool(row["calls"]) for row in controls)
    gates["mechanism_control_calls"] = {
        "value": control_calls,
        "threshold": 0,
        "pass": control_calls == 0,
    }
    return {"gates": gates, "all_pass": all(row["pass"] for row in gates.values())}


def _plot_summary(summary: dict, path: Path) -> None:
    labels = list(TARGETS.values())
    conditions = ["standard", "low", "high_error"]
    figure, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    x = np.arange(len(conditions))
    for offset, label in zip((-0.18, 0.18), labels):
        values = [
            summary["gate_summary"]["gates"][f"{label}_{condition}_sensitivity"]["value"]
            for condition in conditions
        ]
        axes[0].bar(x + offset, values, 0.36, label=label)
    axes[0].set_xticks(x, conditions)
    axes[0].set_ylim(0, 1.05)
    axes[0].set_ylabel("library sensitivity")
    axes[0].set_title("Cross-member neighborhood calls")
    axes[0].legend(frameon=False)
    call_counts = [
        sum(label in row["calls"] for row in summary["libraries"] if label not in row["expected_labels"])
        for label in labels
    ]
    axes[1].bar(labels, call_counts, color=["#2962a3", "#c45230"])
    for index, value in enumerate(call_counts):
        axes[1].text(index, value + 0.03, str(value), ha="center", va="bottom")
    axes[1].set_ylim(0, max(1, max(call_counts, default=0) + 1))
    axes[1].set_ylabel("false-positive libraries")
    axes[1].set_title("All absent-label controls")
    figure.suptitle("V8 neighborhood-labelled whole-genome read feasibility")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def run_validation(panel_path: Path, outdir: Path) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    if panel["status"] != "frozen_before_v8_library_simulation":
        raise RuntimeError("V8 panel was not frozen before simulation")
    v7_panel = json.loads(V7_PANEL_PATH.read_text())
    row_by_accession = {row["accession"]: row for row in v7_panel["assemblies"]}
    marker_codes, marker_anchor, marker_island, anchor_keys = _marker_index(panel)
    used_accessions = sorted(
        {component["accession"] for row in panel["libraries"] for component in row["components"]}
    )
    profiles = {
        accession: _profile_assembly(
            row_by_accession[accession],
            marker_codes,
            marker_anchor,
            marker_island,
            (BASE_ERROR_RATE, HIGH_ERROR_RATE),
        )
        for accession in used_accessions
    }
    target_anchor_indexes = {
        label: [index for index, key in enumerate(anchor_keys) if key[0] == label]
        for label in TARGETS.values()
    }
    neighborhoods = {
        label: set(v7_panel["neighborhoods"][label]["members"])
        for label in TARGETS.values()
    }
    results = []
    for design in panel["libraries"]:
        rng = np.random.default_rng(design["seed"])
        counts = np.zeros(len(anchor_keys), dtype=np.int32)
        total_fragments = 0
        for component in design["components"]:
            profile = profiles[component["accession"]]
            coverage = float(component["coverage"])
            fragments = round(coverage * profile["genome_bp"] / (2 * READ_LENGTH))
            total_fragments += fragments
            denominator = max(1, profile["valid_fragment_starts"])
            masses = np.asarray(profile["phased_start_mass"][str(design["error_rate"])])
            counts += rng.poisson(fragments * masses / denominator)
        marginal_unphased = 0
        if design["spike"]:
            spike = design["spike"]
            if spike["type"] == "one_anchor_phased":
                anchor_index = anchor_keys.index((spike["target"], spike["anchor_id"]))
                counts[anchor_index] += spike["fragments"]
            elif spike["type"] == "three_anchor_unphased":
                marginal_unphased = spike["marginal_fragments"] * len(spike["anchors"])
        calls = []
        target_metrics = {}
        for label, indexes in target_anchor_indexes.items():
            values = counts[indexes]
            called = int((values >= MIN_PHASED_FRAGMENTS).sum())
            positive_values = values[values > 0]
            target_metrics[label] = {
                "anchors_with_any_phased_fragment": int((values > 0).sum()),
                "anchors_with_minimum_support": called,
                "total_phased_fragments": int(values.sum()),
                "median_positive_anchor_support": (
                    float(np.median(positive_values)) if len(positive_values) else 0.0
                ),
                "positive_anchor_bandwidth_cv": (
                    float(np.std(positive_values) / np.mean(positive_values))
                    if len(positive_values) and np.mean(positive_values) > 0
                    else None
                ),
            }
            if called >= MIN_CALLED_ANCHORS:
                calls.append(label)
        positive_submitters = {}
        for label, members in neighborhoods.items():
            sources = {
                row_by_accession[component["accession"]]["submitter"]
                for component in design["components"]
                if component["accession"] in members
            }
            if sources:
                positive_submitters[label] = "+".join(sorted(sources))
        results.append(
            {
                **design,
                "calls": sorted(calls),
                "total_fragments": total_fragments,
                "unphased_marginal_fragments": marginal_unphased,
                "target_metrics": target_metrics,
                "positive_submitters": positive_submitters,
            }
        )
    gate_summary = _evaluate_gates(results)
    resource = {
        "elapsed_seconds": time.perf_counter() - started,
        "peak_rss_gb": _peak_rss_gb(),
    }
    gate_summary["gates"]["completed_libraries"] = {
        "value": len(results),
        "threshold": len(panel["libraries"]),
        "pass": len(results) == len(panel["libraries"]),
    }
    gate_summary["gates"]["peak_rss_gb"] = {
        "value": resource["peak_rss_gb"],
        "threshold": 16.0,
        "pass": resource["peak_rss_gb"] < 16.0,
    }
    gate_summary["all_pass"] = all(
        row["pass"] for row in gate_summary["gates"].values()
    )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v8_neighborhood_read_feasibility",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "panel": {
            "panel_sha256": file_sha256(panel_path),
            "libraries": len(results),
            "assemblies_profiled": len(profiles),
            "signature_markers": len(marker_codes),
            "signature_anchors": len(anchor_keys),
        },
        "caller": {
            "minimum_phased_fragments_per_anchor": MIN_PHASED_FRAGMENTS,
            "minimum_called_anchors": MIN_CALLED_ANCHORS,
            "labels": list(TARGETS.values()),
        },
        "gate_summary": gate_summary,
        "advance_to_full_read_implementation": gate_summary["all_pass"],
        "assembly_profiles": profiles,
        "libraries": results,
        "resource": resource,
        "limitations": [
            "Poisson thinning is distributionally equivalent for the exact phased-marker caller but does not materialize FASTQ reads.",
            "The same RefSeq catalog defined v7 neighborhoods and v8 representatives; temporal confirmation is still required.",
            "The caller reports neighborhood presence only and cannot distinguish member strains.",
            "Abundance and band-width summaries are descriptive and are not calibrated estimates.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    result_path = outdir / "kmer_sphere_v8_read_validation.json"
    _write_json(result_path, payload)
    _plot_summary(payload, outdir / "kmer_sphere_v8_read_summary.png")
    print(json.dumps({"result": str(result_path), "all_pass": gate_summary["all_pass"]}, indent=2))
    return payload


def main() -> None:
    args = parse_args()
    if args.prepare_panel:
        panel = prepare_panel(args.panel, args.refresh_panel)
        print(
            json.dumps(
                {
                    "panel": str(args.panel),
                    "signature_counts": panel["signature_counts"],
                    "libraries": len(panel["libraries"]),
                },
                indent=2,
            )
        )
        return
    run_validation(args.panel, args.outdir)


if __name__ == "__main__":
    main()
