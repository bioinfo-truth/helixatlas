"""Quality-aware genomic-neighborhood edge audit for k-mer sphere v7."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import time
from pathlib import Path

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from numba import njit

from kmer_sphere_v6_identity_audit import (
    ANCHOR_BP,
    MARKER_K,
    MIN_ANCHOR_SEPARATION,
    MIN_ISLAND_START_SEPARATION,
    MIN_MARKER_SPAN,
    _overlaps,
    _positions_for_markers,
    _write_json,
    _write_json_gz,
    canonical_codes,
    file_sha256,
    genome_sketch,
    load_fasta,
    prior_exclusion_masks,
    select_anchor_windows,
    sketch_distance,
)
from kmer_sphere_v6b_identity_scope import (
    API_URL,
    MAX_GENOME_BP,
    MIN_GENOME_BP,
    SPECIES_TAXID,
    _canonical_json_sha256,
    _peak_rss_gb,
    _report_accession,
    _single_copy_codes,
    _window_status,
    fetch_dataset_reports,
    usable_islands,
)


TARGETS = {
    "GCF_019249655.2": "HDE06",
    "GCF_019249805.2": "HDE04",
}
BASE_PANEL_PATH = Path("results/kmer_sphere_v6_identity_anchor_panel.json")
V6B_PANEL_PATH = Path("results/kmer_sphere_v6b_identity_scope_panel.json")
PANEL_PATH = Path("results/kmer_sphere_v7_neighborhood_panel.json")
PREREGISTRATION = "docs/kmer-sphere-v7-neighborhood-preregistration.md"
CHECKM_MIN_COMPLETENESS = 95.0
CHECKM_MAX_CONTAMINATION = 5.0
NEIGHBOR_LEFT_MAX_DISTANCE = 0.75
NEIGHBOR_RIGHT_MAX_DISTANCE = 0.90
MIN_BOUNDARY_GAP = 0.10
KNN_K = 5
MIN_CORE_PREVALENCE = 0.80
MIN_SUBMITTER_SUPPORT = 3
MIN_SURVIVING_ANCHORS = 12
MIN_ANCHOR_SURVIVAL = 0.80


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-panel", action="store_true")
    parser.add_argument("--refresh-panel", action="store_true")
    parser.add_argument("--panel", type=Path, default=PANEL_PATH)
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    return parser.parse_args()


def _existing_fasta_rows() -> dict[str, dict]:
    base = json.loads(BASE_PANEL_PATH.read_text())["assemblies"]
    v6b = json.loads(V6B_PANEL_PATH.read_text())
    rows = base + v6b["assemblies"] + v6b["excluded_over_500_contigs"]
    return {row["accession"]: row for row in rows}


def _quality_class(checkm: dict) -> str:
    completeness = checkm.get("completeness")
    contamination = checkm.get("contamination")
    if (
        completeness is not None
        and float(completeness) >= CHECKM_MIN_COMPLETENESS
        and (
            contamination is None
            or float(contamination) <= CHECKM_MAX_CONTAMINATION
        )
    ):
        return "core_reference_quality"
    return "presence_only_quality"


def _metadata_row(report: dict, existing: dict) -> dict:
    accession = _report_accession(report)
    info = report.get("assembly_info", {})
    stats = report.get("assembly_stats", {})
    organism = report.get("organism", {})
    names = organism.get("infraspecific_names", {})
    biosample = info.get("biosample", {})
    checkm = report.get("checkm_info", {})
    return {
        "accession": accession,
        "assembly_level": info.get("assembly_level"),
        "assembly_name": info.get("assembly_name"),
        "biosample": biosample.get("accession"),
        "checkm_completeness": checkm.get("completeness"),
        "checkm_contamination": checkm.get("contamination"),
        "contig_count": int(stats.get("number_of_contigs", 0)),
        "fasta_path": existing["fasta_path"],
        "genome_size": int(stats.get("total_sequence_length", 0)),
        "isolate": names.get("isolate"),
        "organism": organism.get("organism_name"),
        "quality_class": _quality_class(checkm),
        "release_date": info.get("release_date"),
        "strain": names.get("strain"),
        "submitter": info.get("submitter"),
    }


def _pairwise_distances(sketches: np.ndarray) -> np.ndarray:
    count = len(sketches)
    distances = np.zeros((count, count), dtype=np.float32)
    for left in range(count):
        for right in range(left):
            distance = sketch_distance(sketches[left], sketches[right])
            distances[left, right] = distance
            distances[right, left] = distance
    return distances


def select_adaptive_neighborhood(
    accessions: list[str], distances: np.ndarray, target: str
) -> dict:
    target_index = accessions.index(target)
    order = np.argsort(distances[target_index], kind="stable")
    ranked = [int(index) for index in order if int(index) != target_index]
    candidates: list[dict] = []
    for rank in range(1, len(ranked)):
        left = float(distances[target_index, ranked[rank - 1]])
        right = float(distances[target_index, ranked[rank]])
        if left <= NEIGHBOR_LEFT_MAX_DISTANCE and right <= NEIGHBOR_RIGHT_MAX_DISTANCE:
            candidates.append(
                {
                    "after_neighbor_rank": rank,
                    "left_distance": left,
                    "right_distance": right,
                    "gap": right - left,
                }
            )
    if not candidates:
        raise RuntimeError(f"No admissible neighborhood boundary for {target}")
    boundary = max(candidates, key=lambda row: (row["gap"], -row["after_neighbor_rank"]))
    if boundary["gap"] < MIN_BOUNDARY_GAP:
        raise RuntimeError(
            f"No stable distance gap for {target}: maximum {boundary['gap']:.6f}"
        )
    member_indexes = [target_index] + ranked[: boundary["after_neighbor_rank"]]
    members = [accessions[index] for index in member_indexes]
    ranking = [
        {
            "rank": rank,
            "accession": accessions[index],
            "sketch_distance": float(distances[target_index, index]),
        }
        for rank, index in enumerate(order)
    ]
    return {"members": sorted(members), "boundary": boundary, "ranking": ranking}


def _knn_edges(accessions: list[str], distances: np.ndarray) -> list[dict]:
    edge_values: dict[tuple[str, str], float] = {}
    for index, accession in enumerate(accessions):
        order = np.argsort(distances[index], kind="stable")
        neighbors = [int(value) for value in order if int(value) != index][:KNN_K]
        for neighbor in neighbors:
            pair = tuple(sorted((accession, accessions[neighbor])))
            edge_values[pair] = float(distances[index, neighbor])
    return [
        {"source": left, "target": right, "sketch_distance": edge_values[(left, right)]}
        for left, right in sorted(edge_values)
    ]


def prepare_panel(panel_path: Path, refresh: bool = False) -> dict:
    if panel_path.exists() and not refresh:
        return json.loads(panel_path.read_text())
    existing = _existing_fasta_rows()
    reports = fetch_dataset_reports()
    current: dict[str, dict] = {}
    for report in reports:
        accession = _report_accession(report)
        stats = report.get("assembly_stats", {})
        size = int(stats.get("total_sequence_length", 0))
        if accession.startswith("GCF_") and MIN_GENOME_BP <= size <= MAX_GENOME_BP:
            current[accession] = report
    if len(current) != 292 or set(current) != set(existing):
        raise RuntimeError(
            f"Current catalog changed: API={len(current)}, downloaded={len(existing)}, "
            f"only_api={sorted(set(current)-set(existing))}, "
            f"only_downloaded={sorted(set(existing)-set(current))}"
        )

    rows: list[dict] = []
    sketches: list[np.ndarray] = []
    for index, accession in enumerate(sorted(current), start=1):
        row = _metadata_row(current[accession], existing[accession])
        path = Path(row["fasta_path"])
        ids, sequences = load_fasta(path)
        sketch = genome_sketch(sequences)
        row.update(
            {
                "fasta_sha256": file_sha256(path),
                "observed_contigs": len(ids),
                "observed_genome_bp": sum(map(len, sequences)),
                "sketch_sha256": hashlib.sha256(sketch.tobytes()).hexdigest(),
            }
        )
        rows.append(row)
        sketches.append(sketch)
        print(f"[panel {index:03d}/{len(current)}] {accession}", flush=True)

    accessions = [row["accession"] for row in rows]
    sketch_matrix = np.stack(sketches)
    distances = _pairwise_distances(sketch_matrix)
    neighborhoods = {
        TARGETS[target]: select_adaptive_neighborhood(accessions, distances, target)
        for target in TARGETS
    }
    row_by_accession = {row["accession"]: row for row in rows}
    for neighborhood in neighborhoods.values():
        neighborhood["member_details"] = [
            {
                "accession": accession,
                "label": (
                    row_by_accession[accession].get("strain")
                    or row_by_accession[accession].get("isolate")
                    or row_by_accession[accession]["assembly_name"]
                ),
                "quality_class": row_by_accession[accession]["quality_class"],
                "submitter": row_by_accession[accession]["submitter"],
                "contig_count": row_by_accession[accession]["contig_count"],
                "checkm_completeness": row_by_accession[accession]["checkm_completeness"],
                "checkm_contamination": row_by_accession[accession]["checkm_contamination"],
            }
            for accession in neighborhood["members"]
        ]

    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v7_quality_aware_neighborhood_edge",
        "status": "frozen_distance_design_before_edge_marker_scan",
        "preregistration": PREREGISTRATION,
        "api": {
            "url": API_URL,
            "page_size": 1000,
            "assembly_reports": len(reports),
            "canonical_response_sha256": _canonical_json_sha256(reports),
        },
        "eligibility": {
            "species_taxid": SPECIES_TAXID,
            "minimum_genome_bp": MIN_GENOME_BP,
            "maximum_genome_bp": MAX_GENOME_BP,
            "current_refseq_accession_prefix": "GCF_",
            "contig_count_exclusion": None,
        },
        "quality_rule": {
            "core_minimum_checkm_completeness": CHECKM_MIN_COMPLETENESS,
            "core_maximum_checkm_contamination": CHECKM_MAX_CONTAMINATION,
            "missing_contamination": "allowed_when_completeness_passes",
            "otherwise": "presence_only_quality",
        },
        "neighborhood_rule": {
            "sketch_k": 21,
            "sketch_size": 4096,
            "left_maximum_distance": NEIGHBOR_LEFT_MAX_DISTANCE,
            "right_maximum_distance": NEIGHBOR_RIGHT_MAX_DISTANCE,
            "minimum_boundary_gap": MIN_BOUNDARY_GAP,
            "selection": "largest admissible non-self adjacent target-distance gap",
        },
        "counts": {
            "assemblies": len(rows),
            "core_reference_quality": sum(
                row["quality_class"] == "core_reference_quality" for row in rows
            ),
            "presence_only_quality": sum(
                row["quality_class"] == "presence_only_quality" for row in rows
            ),
            "submitters": len({row["submitter"] for row in rows}),
        },
        "base_artifacts": {
            "v6_panel_sha256": file_sha256(BASE_PANEL_PATH),
            "v6b_panel_sha256": file_sha256(V6B_PANEL_PATH),
        },
        "targets": TARGETS,
        "neighborhoods": neighborhoods,
        "knn_k": KNN_K,
        "knn_edges": _knn_edges(accessions, distances),
        "assemblies": rows,
    }
    _write_json(panel_path, payload)
    return payload


def marker_copy_counts(candidate_codes: np.ndarray, sequences: list[str]) -> np.ndarray:
    pieces = [canonical_codes(sequence, MARKER_K) for sequence in sequences]
    if not pieces:
        return np.zeros(len(candidate_codes), dtype=np.uint8)
    observed, counts = np.unique(np.concatenate(pieces), return_counts=True)
    indexes = np.searchsorted(observed, candidate_codes)
    valid = indexes < len(observed)
    output = np.zeros(len(candidate_codes), dtype=np.uint8)
    matched = np.zeros(len(candidate_codes), dtype=bool)
    matched[valid] = observed[indexes[valid]] == candidate_codes[valid]
    clipped = np.minimum(counts[indexes[matched]], 255).astype(np.uint8)
    output[matched] = clipped
    return output


@njit(cache=True)
def _popcount(values: np.ndarray) -> np.ndarray:
    output = np.zeros(len(values), dtype=np.uint8)
    for index in range(len(values)):
        value = values[index]
        count = 0
        while value:
            value &= value - np.uint64(1)
            count += 1
        output[index] = count
    return output


def _histogram(values: np.ndarray) -> dict[str, int]:
    unique, counts = np.unique(values, return_counts=True)
    return {str(int(value)): int(count) for value, count in zip(unique, counts)}


def evaluate_target(selected: list[dict], boundary_gap: float) -> dict:
    surviving = [row for row in selected if row["challenge_survives"]]
    survival = len(surviving) / len(selected) if selected else 0.0
    gates = {
        "minimum_surviving_anchors": {
            "value": len(surviving),
            "threshold": MIN_SURVIVING_ANCHORS,
            "pass": len(surviving) >= MIN_SURVIVING_ANCHORS,
        },
        "presence_only_survival_fraction": {
            "value": survival,
            "threshold": MIN_ANCHOR_SURVIVAL,
            "pass": survival >= MIN_ANCHOR_SURVIVAL,
        },
        "minimum_neighborhood_boundary_gap": {
            "value": boundary_gap,
            "threshold": MIN_BOUNDARY_GAP,
            "pass": boundary_gap >= MIN_BOUNDARY_GAP,
        },
        "anchor_structure_violations": {
            "value": sum(
                row["challenge_survives"]
                and (
                    row["challenge_island_count"] < 2
                    or row["challenge_minimum_island_marker_count"] < 3
                    or row["challenge_marker_span"] < MIN_MARKER_SPAN
                )
                for row in selected
            ),
            "threshold": 0,
            "pass": all(
                not row["challenge_survives"]
                or (
                    row["challenge_island_count"] >= 2
                    and row["challenge_minimum_island_marker_count"] >= 3
                    and row["challenge_marker_span"] >= MIN_MARKER_SPAN
                )
                for row in selected
            ),
        },
        "prior_window_overlap_count": {
            "value": sum(row["prior_overlap"] for row in selected),
            "threshold": 0,
            "pass": not any(row["prior_overlap"] for row in selected),
        },
        "scope_rule_violations": {
            "value": sum(row["scope_rule_violation"] for row in selected),
            "threshold": 0,
            "pass": not any(row["scope_rule_violation"] for row in selected),
        },
    }
    return {
        "reference_selected_anchors": len(selected),
        "presence_only_surviving_anchors": len(surviving),
        "survival_fraction": survival,
        "gates": gates,
        "all_pass": all(gate["pass"] for gate in gates.values()),
    }


def _write_graph(panel: dict, path: Path) -> None:
    graph = nx.Graph()
    rows = {row["accession"]: row for row in panel["assemblies"]}
    membership = {
        accession: label
        for label, neighborhood in panel["neighborhoods"].items()
        for accession in neighborhood["members"]
    }
    for accession, row in rows.items():
        graph.add_node(
            accession,
            label=row.get("strain") or row.get("isolate") or row["assembly_name"],
            quality_class=row["quality_class"],
            neighborhood=membership.get(accession, "outside"),
            contig_count=row["contig_count"],
        )
    for edge in panel["knn_edges"]:
        graph.add_edge(
            edge["source"], edge["target"], sketch_distance=edge["sketch_distance"]
        )
    nx.write_graphml(graph, path)


def _plot_summary(panel: dict, target_results: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    colors = {"HDE06": "#2962a3", "HDE04": "#c45230"}
    for label, neighborhood in panel["neighborhoods"].items():
        distances = [row["sketch_distance"] for row in neighborhood["ranking"]][1:70]
        ranks = np.arange(1, len(distances) + 1)
        axes[0].plot(ranks, distances, marker=".", label=label, color=colors[label])
        boundary_rank = neighborhood["boundary"]["after_neighbor_rank"]
        axes[0].axvline(boundary_rank, color=colors[label], linestyle="--", alpha=0.7)
    axes[0].set_xlabel("non-self neighbor rank")
    axes[0].set_ylabel("21-mer sketch distance")
    axes[0].set_title("Adaptive neighborhood boundaries")
    axes[0].legend(frameon=False)

    labels = list(target_results)
    reference = [target_results[label]["gate_summary"]["reference_selected_anchors"] for label in labels]
    surviving = [target_results[label]["gate_summary"]["presence_only_surviving_anchors"] for label in labels]
    x = np.arange(len(labels))
    axes[1].bar(x - 0.18, reference, 0.36, label="reference-selected")
    axes[1].bar(x + 0.18, surviving, 0.36, label="presence-only surviving")
    axes[1].axhline(MIN_SURVIVING_ANCHORS, color="black", linestyle="--", linewidth=1)
    axes[1].set_xticks(x, labels)
    axes[1].set_ylabel("independent 150 bp anchors")
    axes[1].set_title("Neighborhood-edge anchor audit")
    axes[1].legend(frameon=False)
    figure.suptitle("V7 assembly-quality-aware neighborhood identity")
    figure.tight_layout()
    figure.savefig(path, dpi=180)
    plt.close(figure)


def run_audit(panel_path: Path, outdir: Path) -> dict:
    started = time.perf_counter()
    panel = json.loads(panel_path.read_text())
    if panel["status"] != "frozen_distance_design_before_edge_marker_scan":
        raise RuntimeError("V7 panel was not frozen before marker scanning")
    rows = panel["assemblies"]
    row_by_accession = {row["accession"]: row for row in rows}
    submitters = sorted({row["submitter"] for row in rows})
    if len(submitters) > 64:
        raise RuntimeError("Submitter bitset exceeds 64 cohorts")
    submitter_bit = {
        submitter: np.uint64(1) << np.uint64(index)
        for index, submitter in enumerate(submitters)
    }

    target_sequences: dict[str, list[str]] = {}
    target_contig_ids: dict[str, list[str]] = {}
    target_candidates: dict[str, np.ndarray] = {}
    for accession, label in TARGETS.items():
        ids, sequences = load_fasta(Path(row_by_accession[accession]["fasta_path"]))
        target_contig_ids[label] = ids
        target_sequences[label] = sequences
        target_candidates[label] = _single_copy_codes(sequences)

    combined = np.unique(np.concatenate(list(target_candidates.values())))
    indexes = {
        label: np.searchsorted(combined, values)
        for label, values in target_candidates.items()
    }
    core_support = {
        label: np.zeros(len(values), dtype=np.uint16)
        for label, values in target_candidates.items()
    }
    source_support = {
        label: np.zeros(len(values), dtype=np.uint64)
        for label, values in target_candidates.items()
    }
    reference_outside_seen = {
        label: np.zeros(len(values), dtype=bool)
        for label, values in target_candidates.items()
    }
    challenge_outside_seen = {
        label: np.zeros(len(values), dtype=bool)
        for label, values in target_candidates.items()
    }
    neighborhoods = {
        label: set(panel["neighborhoods"][label]["members"]) for label in TARGETS.values()
    }
    core_member_count = {
        label: sum(
            row["accession"] in neighborhoods[label]
            and row["quality_class"] == "core_reference_quality"
            for row in rows
        )
        for label in TARGETS.values()
    }
    for index, row in enumerate(rows, start=1):
        _, sequences = load_fasta(Path(row["fasta_path"]))
        combined_counts = marker_copy_counts(combined, sequences)
        for label, candidate_indexes in indexes.items():
            counts = combined_counts[candidate_indexes]
            if row["accession"] in neighborhoods[label]:
                if row["quality_class"] == "core_reference_quality":
                    single = counts == 1
                    core_support[label] += single
                    source_support[label][single] |= submitter_bit[row["submitter"]]
            elif row["quality_class"] == "core_reference_quality":
                reference_outside_seen[label] |= counts > 0
            else:
                challenge_outside_seen[label] |= counts > 0
        print(f"[audit {index:03d}/{len(rows)}] {row['accession']}", flush=True)

    reference_markers: dict[str, np.ndarray] = {}
    robust_markers: dict[str, np.ndarray] = {}
    marker_metrics: dict[str, dict] = {}
    for label, values in target_candidates.items():
        minimum_support = math.ceil(MIN_CORE_PREVALENCE * core_member_count[label])
        submitter_counts = _popcount(source_support[label])
        reference_mask = (
            (core_support[label] >= minimum_support)
            & (submitter_counts >= MIN_SUBMITTER_SUPPORT)
            & ~reference_outside_seen[label]
        )
        reference_markers[label] = values[reference_mask]
        robust_markers[label] = values[
            reference_mask & ~challenge_outside_seen[label]
        ]
        marker_metrics[label] = {
            "target_single_copy_candidates": len(values),
            "target_candidate_codes_sha256": hashlib.sha256(values.tobytes()).hexdigest(),
            "core_neighborhood_members": core_member_count[label],
            "minimum_core_member_support": minimum_support,
            "reference_edge_markers": len(reference_markers[label]),
            "reference_marker_codes_sha256": hashlib.sha256(
                reference_markers[label].tobytes()
            ).hexdigest(),
            "reference_core_support_histogram": _histogram(
                core_support[label][reference_mask]
            ),
            "reference_submitter_support_histogram": _histogram(
                submitter_counts[reference_mask]
            ),
            "presence_only_surviving_markers": len(robust_markers[label]),
            "presence_only_marker_codes_sha256": hashlib.sha256(
                robust_markers[label].tobytes()
            ).hexdigest(),
            "presence_only_core_support_histogram": _histogram(
                core_support[label][
                    reference_mask & ~challenge_outside_seen[label]
                ]
            ),
            "presence_only_submitter_support_histogram": _histogram(
                submitter_counts[
                    reference_mask & ~challenge_outside_seen[label]
                ]
            ),
            "marker_survival_fraction": (
                len(robust_markers[label]) / len(reference_markers[label])
                if len(reference_markers[label])
                else 0.0
            ),
        }

    challenge_overlap: dict[str, list[dict]] = {label: [] for label in TARGETS.values()}
    combined_reference = np.unique(np.concatenate(list(reference_markers.values())))
    reference_indexes = {
        label: np.searchsorted(combined_reference, values)
        for label, values in reference_markers.items()
    }
    for row in rows:
        if row["quality_class"] != "presence_only_quality":
            continue
        _, sequences = load_fasta(Path(row["fasta_path"]))
        counts = marker_copy_counts(combined_reference, sequences)
        for label, marker_indexes in reference_indexes.items():
            if row["accession"] in neighborhoods[label]:
                continue
            shared = int((counts[marker_indexes] > 0).sum())
            challenge_overlap[label].append(
                {
                    "accession": row["accession"],
                    "label": row.get("strain") or row.get("isolate") or row["assembly_name"],
                    "shared_reference_markers": shared,
                    "fraction_of_reference_markers": (
                        shared / len(reference_markers[label])
                        if len(reference_markers[label])
                        else 0.0
                    ),
                }
            )
    for values in challenge_overlap.values():
        values.sort(key=lambda row: (-row["shared_reference_markers"], row["accession"]))

    tables: dict[str, dict] = {}
    target_results: dict[str, dict] = {}
    for accession, label in TARGETS.items():
        sequences = target_sequences[label]
        reference_positions = _positions_for_markers(sequences, reference_markers[label])
        robust_positions = _positions_for_markers(sequences, robust_markers[label])
        reference_islands = [usable_islands(value) for value in reference_positions]
        robust_islands = [usable_islands(value) for value in robust_positions]
        masks, exclusion_provenance = prior_exclusion_masks(label)
        selected = select_anchor_windows(
            reference_islands, [len(sequence) for sequence in sequences], masks
        )
        for anchor_index, row in enumerate(selected):
            contig_index = row["contig_index"]
            challenge = _window_status(robust_islands[contig_index], row)
            row.update(
                {
                    "anchor_id": f"{label}_neighborhood_edge_{anchor_index:04d}",
                    "contig_id": target_contig_ids[label][contig_index],
                    "challenge_survives": challenge["survives"],
                    "challenge_island_count": challenge["island_count"],
                    "challenge_marker_count": challenge["marker_count"],
                    "challenge_minimum_island_marker_count": challenge[
                        "minimum_island_marker_count"
                    ],
                    "challenge_marker_span": challenge["marker_span"],
                    "prior_overlap": _overlaps(
                        (row["start"], row["end"]), masks.get(contig_index, [])
                    ),
                    "scope_rule_violation": False,
                    "sequence_sha256": hashlib.sha256(
                        sequences[contig_index][row["start"] : row["end"]].encode()
                    ).hexdigest(),
                }
            )
        boundary_gap = panel["neighborhoods"][label]["boundary"]["gap"]
        gate_summary = evaluate_target(selected, boundary_gap)
        tables[label] = {
            "accession": accession,
            "reference_islands": reference_islands,
            "presence_only_surviving_islands": robust_islands,
            "selected_anchors": selected,
            "prior_exclusions": exclusion_provenance,
        }
        target_results[label] = {
            "accession": accession,
            "neighborhood_members": panel["neighborhoods"][label]["members"],
            "neighborhood_size": len(panel["neighborhoods"][label]["members"]),
            "boundary": panel["neighborhoods"][label]["boundary"],
            "marker_metrics": marker_metrics[label],
            "presence_only_overlap": challenge_overlap[label],
            "gate_summary": gate_summary,
        }

    outdir.mkdir(parents=True, exist_ok=True)
    table_path = outdir / "kmer_sphere_v7_neighborhood_tables.json.gz"
    graph_path = outdir / "kmer_sphere_v7_neighborhood_graph.graphml"
    _write_json_gz(table_path, tables)
    _write_graph(panel, graph_path)
    all_pass = all(row["gate_summary"]["all_pass"] for row in target_results.values())
    result = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v7_quality_aware_neighborhood_edge",
        "status": "complete",
        "preregistration": PREREGISTRATION,
        "parameters": {
            "marker_k": MARKER_K,
            "minimum_core_prevalence": MIN_CORE_PREVALENCE,
            "minimum_submitter_support": MIN_SUBMITTER_SUPPORT,
            "anchor_bp": ANCHOR_BP,
            "minimum_markers_per_island": 3,
            "minimum_islands": 2,
            "minimum_marker_span": MIN_MARKER_SPAN,
            "minimum_anchor_separation": MIN_ANCHOR_SEPARATION,
            "minimum_surviving_anchors": MIN_SURVIVING_ANCHORS,
            "minimum_anchor_survival": MIN_ANCHOR_SURVIVAL,
        },
        "panel": {
            "assemblies": len(rows),
            "core_reference_quality": panel["counts"]["core_reference_quality"],
            "presence_only_quality": panel["counts"]["presence_only_quality"],
            "panel_sha256": file_sha256(panel_path),
            "tables_sha256": file_sha256(table_path),
            "graph_sha256": file_sha256(graph_path),
        },
        "targets": target_results,
        "all_pass": all_pass,
        "advance_to_neighborhood_read_validation": all_pass,
        "resource": {
            "elapsed_seconds": time.perf_counter() - started,
            "peak_rss_gb": _peak_rss_gb(),
        },
        "limitations": [
            "The distance graph is operational and is not a recombination-aware phylogeny.",
            "The same catalog supplied scope definition and exact audit; a future temporal cohort remains required.",
            "Presence-only genomes can invalidate markers but their absences do not confirm uniqueness.",
            "Coordinate feasibility does not establish read-level performance or abundance calibration.",
        ],
    }
    result_path = outdir / "kmer_sphere_v7_neighborhood_audit.json"
    _write_json(result_path, result)
    _plot_summary(panel, target_results, outdir / "kmer_sphere_v7_neighborhood_summary.png")
    print(json.dumps({"result": str(result_path), "all_pass": all_pass}, indent=2))
    return result


def main() -> None:
    args = parse_args()
    if args.prepare_panel:
        panel = prepare_panel(args.panel, args.refresh_panel)
        print(
            json.dumps(
                {
                    "panel": str(args.panel),
                    "counts": panel["counts"],
                    "neighborhood_sizes": {
                        label: len(value["members"])
                        for label, value in panel["neighborhoods"].items()
                    },
                },
                indent=2,
            )
        )
        return
    run_audit(args.panel, args.outdir)


if __name__ == "__main__":
    main()
