#!/usr/bin/env python3
"""Validate linkage-aware diffusion embeddings on the difficult Flow--Band case.

The embedding is reference-free.  It combines a self-tuning read-neighbor
graph, exact canonical-minimizer overlap evidence, and paired-fragment nodes,
then uses a short lazy diffusion map.  Source coordinates and strain labels
are retained only for nested evaluation of continuity and branch recovery.
"""

from __future__ import annotations

import argparse
import json
import math
import time
from collections import defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh
from sklearn.metrics import average_precision_score
from sklearn.neighbors import NearestNeighbors

from flow_band_validation import (
    DetectorParameters,
    choose_threshold,
    detect_window,
    is_positive_truth,
    load_assembly,
    read_manifest,
    select_windows,
    simulate_library_window,
)
from pilot import ReadRecord, project_sketch, splitmix64
from vectorizers import build_specs, oriented_kmer_codes, vectorize_reads


SEED = 20260730
TOTAL_COVERAGE = 20
MINOR_COVERAGES = (0, 5)
ERROR_RATES = (0.002, 0.01)
REPLICATES = 3
KNN_NEIGHBORS = 10
MINIMIZER_KMER = 15
MINIMIZER_WINDOW = 10
MIN_SHARED_MINIMIZERS = 2
MAX_MINIMIZER_BUCKET = 64
OVERLAP_WEIGHT = 0.25
FRAGMENT_WEIGHT = 0.10
DIFFUSION_RESTART = 0.35
PRIMARY_SCORE = "density_bandwidth_flow_mate"
PRIMARY_VECTORIZER = "k15_plus_order16_lite"


@dataclass(frozen=True)
class EmbeddingConfig:
    name: str
    graph_mode: str
    dimensions: int
    diffusion_time: int


CONFIGS = (
    EmbeddingConfig("baseline", "baseline", 128, 0),
    EmbeddingConfig("adaptive_t2_d16", "adaptive", 16, 2),
    EmbeddingConfig("overlap_t2_d16", "overlap", 16, 2),
    EmbeddingConfig("linkage_t1_d16", "linkage", 16, 1),
    EmbeddingConfig("linkage_t2_d16", "linkage", 16, 2),
    EmbeddingConfig("linkage_t4_d16", "linkage", 16, 4),
    EmbeddingConfig("linkage_t2_d32", "linkage", 32, 2),
    EmbeddingConfig("linkage_t1_d128", "linkage", 128, 1),
    EmbeddingConfig("linkage_t2_d128", "linkage", 128, 2),
)


@dataclass
class GraphBuild:
    adjacency: sparse.csr_matrix
    n_reads: int
    node_labels: np.ndarray
    overlap_edges: int
    adaptive_edges: int
    fragment_nodes: int


@dataclass
class DiffusionSystem:
    eigenvalues: np.ndarray
    right_eigenvectors: np.ndarray
    degree: np.ndarray
    transition: sparse.csr_matrix
    adjacency: sparse.csr_matrix
    diagnostics: dict


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/whole_genome_panel.tsv"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Use one error rate and one replicate for implementation checks.",
    )
    return parser.parse_args()


def read_minimizers(
    sequence: str,
    kmer: int = MINIMIZER_KMER,
    window: int = MINIMIZER_WINDOW,
) -> frozenset[int]:
    codes = [
        splitmix64(min(forward, reverse))
        for forward, reverse in oriented_kmer_codes(sequence, kmer)
    ]
    if not codes:
        return frozenset()
    if len(codes) < window:
        return frozenset({min(codes)})
    return frozenset(
        min(codes[start : start + window])
        for start in range(len(codes) - window + 1)
    )


def minimizer_overlap_edges(
    reads: list[ReadRecord],
    min_shared: int = MIN_SHARED_MINIMIZERS,
    max_bucket: int = MAX_MINIMIZER_BUCKET,
) -> tuple[dict[tuple[int, int], float], list[frozenset[int]]]:
    signatures = [read_minimizers(read.sequence) for read in reads]
    inverted: dict[int, list[int]] = defaultdict(list)
    for read_index, signature in enumerate(signatures):
        for minimizer in signature:
            inverted[minimizer].append(read_index)
    shared_counts: dict[tuple[int, int], int] = defaultdict(int)
    for members in inverted.values():
        if len(members) > max_bucket:
            continue
        for left_offset, left in enumerate(members):
            for right in members[left_offset + 1 :]:
                shared_counts[(left, right)] += 1
    edges = {
        pair: OVERLAP_WEIGHT * min(1.0, count / 6.0)
        for pair, count in shared_counts.items()
        if count >= min_shared
    }
    return edges, signatures


def adaptive_knn_edges(
    vectors: np.ndarray,
    neighbors: int = KNN_NEIGHBORS,
) -> dict[tuple[int, int], float]:
    n_rows = len(vectors)
    if n_rows < 2:
        return {}
    normalized = vectors / np.maximum(
        np.linalg.norm(vectors, axis=1, keepdims=True),
        1e-9,
    )
    k = min(neighbors, n_rows - 1)
    distances, indices = NearestNeighbors(
        n_neighbors=k + 1,
        metric="cosine",
        algorithm="brute",
        n_jobs=1,
    ).fit(normalized).kneighbors(normalized)
    distances = np.maximum(distances[:, 1:], 0.0)
    indices = indices[:, 1:]
    positive = distances[distances > 1e-12]
    floor = float(np.quantile(positive, 0.05)) if len(positive) else 1e-6
    scales = np.maximum(distances[:, -1], floor)
    neighbor_sets = [set(map(int, row)) for row in indices]
    edges: dict[tuple[int, int], float] = {}
    for source in range(n_rows):
        for distance, target_value in zip(
            distances[source],
            indices[source],
            strict=True,
        ):
            target = int(target_value)
            if source not in neighbor_sets[target]:
                continue
            pair = (min(source, target), max(source, target))
            denominator = max(scales[source] * scales[target], 1e-12)
            weight = math.exp(-(float(distance) ** 2) / denominator)
            edges[pair] = max(edges.get(pair, 0.0), weight)
    return edges


def pair_members(reads: list[ReadRecord]) -> dict[str, list[int]]:
    members: dict[str, list[int]] = defaultdict(list)
    for index, read in enumerate(reads):
        members[read.name.rsplit("/", 1)[0]].append(index)
    return dict(members)


def _add_weight(
    edges: dict[tuple[int, int], float],
    left: int,
    right: int,
    weight: float,
) -> None:
    pair = (min(left, right), max(left, right))
    edges[pair] = edges.get(pair, 0.0) + weight


def build_linkage_graph(
    projected: np.ndarray,
    reads: list[ReadRecord],
    mode: str,
) -> GraphBuild:
    if mode not in ("adaptive", "overlap", "linkage"):
        raise ValueError(f"Unknown graph mode: {mode}")
    adaptive = adaptive_knn_edges(projected)
    edges = dict(adaptive)
    overlap_count = 0
    if mode in ("overlap", "linkage"):
        overlaps, _ = minimizer_overlap_edges(reads)
        overlap_count = len(overlaps)
        for (left, right), weight in overlaps.items():
            _add_weight(edges, left, right, weight)

    node_labels = [read.strain for read in reads]
    fragments = pair_members(reads)
    fragment_nodes = 0
    if mode == "linkage":
        for members in fragments.values():
            if len(members) != 2:
                continue
            node_index = len(reads) + fragment_nodes
            fragment_nodes += 1
            node_labels.append(reads[members[0]].strain)
            for member in members:
                _add_weight(edges, member, node_index, FRAGMENT_WEIGHT)

    n_nodes = len(reads) + fragment_nodes
    row: list[int] = []
    column: list[int] = []
    data: list[float] = []
    for (left, right), weight in edges.items():
        row.extend((left, right))
        column.extend((right, left))
        data.extend((weight, weight))
    adjacency = sparse.coo_matrix(
        (np.asarray(data), (row, column)),
        shape=(n_nodes, n_nodes),
        dtype=np.float64,
    ).tocsr()
    return GraphBuild(
        adjacency=adjacency,
        n_reads=len(reads),
        node_labels=np.asarray(node_labels, dtype=np.int8),
        overlap_edges=overlap_count,
        adaptive_edges=len(adaptive),
        fragment_nodes=fragment_nodes,
    )


def graph_diagnostics(
    graph: GraphBuild,
    reads: list[ReadRecord],
) -> dict:
    binary = graph.adjacency.copy()
    binary.data = np.ones_like(binary.data)
    n_components, labels = connected_components(binary, directed=False)
    read_component_sizes = np.bincount(
        labels[: graph.n_reads],
        minlength=n_components,
    )
    degree = np.asarray(binary.sum(axis=1)).ravel()
    truth_kept = 0
    truth_total = 0
    per_strain = {}
    for strain in sorted(set(int(read.strain) for read in reads)):
        eligible_nodes = np.flatnonzero(graph.node_labels == strain)
        subgraph = binary[eligible_nodes][:, eligible_nodes]
        sub_n, sub_labels = connected_components(subgraph, directed=False)
        read_mask = eligible_nodes < graph.n_reads
        read_nodes = eligible_nodes[read_mask]
        read_sub_labels = sub_labels[read_mask]
        sizes = np.bincount(read_sub_labels, minlength=sub_n)
        largest = int(sizes.max()) if len(sizes) else 0
        truth_kept += largest
        truth_total += len(read_nodes)
        per_strain[str(strain)] = {
            "n_reads": int(len(read_nodes)),
            "largest_component_fraction": (
                largest / len(read_nodes) if len(read_nodes) else 0.0
            ),
            "n_components": int(sub_n),
        }

    read_edges = sparse.triu(
        binary[: graph.n_reads, : graph.n_reads],
        k=1,
    ).tocoo()
    local_edges = 0
    cross_strain = 0
    for left, right in zip(read_edges.row, read_edges.col, strict=True):
        local_edges += int(
            abs(reads[int(left)].midpoint - reads[int(right)].midpoint) <= 350
        )
        cross_strain += int(
            reads[int(left)].strain != reads[int(right)].strain
        )
    n_read_edges = len(read_edges.data)
    return {
        "nodes": int(graph.adjacency.shape[0]),
        "read_nodes": graph.n_reads,
        "fragment_nodes": graph.fragment_nodes,
        "adaptive_edges": graph.adaptive_edges,
        "overlap_edges": graph.overlap_edges,
        "components": int(n_components),
        "largest_read_component_fraction": float(
            read_component_sizes.max() / graph.n_reads
            if graph.n_reads
            else 0.0
        ),
        "isolated_read_fraction": float(
            np.mean(degree[: graph.n_reads] == 0)
        ),
        "truth_fragmented_fraction": float(
            1.0 - truth_kept / max(1, truth_total)
        ),
        "local_read_edge_fraction": (
            local_edges / n_read_edges if n_read_edges else 0.0
        ),
        "cross_strain_read_edge_fraction": (
            cross_strain / n_read_edges if n_read_edges else 0.0
        ),
        "per_strain": per_strain,
    }


def diffusion_system(
    graph: GraphBuild,
    reads: list[ReadRecord],
    max_dimensions: int,
    seed: int,
) -> DiffusionSystem:
    adjacency = graph.adjacency.astype(np.float64)
    degree = np.asarray(adjacency.sum(axis=1)).ravel()
    safe_degree = np.maximum(degree, 1e-12)
    inverse_sqrt = sparse.diags(1.0 / np.sqrt(safe_degree))
    symmetric = inverse_sqrt @ adjacency @ inverse_sqrt
    lazy = 0.5 * (
        sparse.eye(adjacency.shape[0], format="csr") + symmetric
    )
    n_nodes = adjacency.shape[0]
    n_eigen = min(max_dimensions + 1, max(1, n_nodes - 1))
    if n_nodes <= 96 or n_eigen >= n_nodes - 1:
        values, vectors = np.linalg.eigh(lazy.toarray())
        order = np.argsort(values)[::-1][:n_eigen]
        values = values[order]
        vectors = vectors[:, order]
    else:
        rng = np.random.default_rng(seed)
        values, vectors = eigsh(
            lazy,
            k=n_eigen,
            which="LA",
            v0=rng.normal(size=n_nodes),
            tol=1e-5,
            maxiter=5_000,
        )
        order = np.argsort(values)[::-1]
        values = values[order]
        vectors = vectors[:, order]
    right = vectors / np.sqrt(safe_degree[:, None])
    return DiffusionSystem(
        eigenvalues=np.clip(values[1:], 0.0, 1.0),
        right_eigenvectors=right[:, 1:],
        degree=degree,
        transition=sparse.diags(1.0 / safe_degree) @ adjacency,
        adjacency=adjacency,
        diagnostics=graph_diagnostics(graph, reads),
    )


def diffusion_coordinates(
    system: DiffusionSystem,
    n_reads: int,
    dimensions: int,
    diffusion_time: int,
    initial_read_features: np.ndarray | None = None,
    seed: int = SEED,
) -> np.ndarray:
    if initial_read_features is not None:
        if dimensions == initial_read_features.shape[1]:
            read_features = np.asarray(
                initial_read_features,
                dtype=np.float64,
            )
        else:
            rng = np.random.default_rng(seed)
            projection = rng.normal(
                0.0,
                1.0 / math.sqrt(dimensions),
                size=(initial_read_features.shape[1], dimensions),
            )
            read_features = initial_read_features @ projection
        initial = np.zeros(
            (system.adjacency.shape[0], dimensions),
            dtype=np.float64,
        )
        initial[:n_reads] = read_features
        if system.adjacency.shape[0] > n_reads:
            fragment_links = system.adjacency[n_reads:, :n_reads]
            fragment_degree = np.asarray(
                fragment_links.sum(axis=1)
            ).ravel()
            initial[n_reads:] = (
                fragment_links @ read_features
                / np.maximum(fragment_degree[:, None], 1e-12)
            )
        coordinates = initial.copy()
        for _ in range(diffusion_time):
            coordinates = (
                DIFFUSION_RESTART * initial
                + (1.0 - DIFFUSION_RESTART)
                * (system.transition @ coordinates)
            )
        coordinates = coordinates[:n_reads]
        norms = np.linalg.norm(coordinates, axis=1, keepdims=True)
        return np.asarray(
            coordinates / np.maximum(norms, 1e-12),
            dtype=np.float32,
        )

    count = min(dimensions, system.right_eigenvectors.shape[1])
    coordinates = (
        system.right_eigenvectors[:n_reads, :count]
        * system.eigenvalues[:count][None, :] ** diffusion_time
    )
    return np.asarray(coordinates, dtype=np.float32)


def output_embedding_diagnostics(
    coordinates: np.ndarray,
    reads: list[ReadRecord],
) -> dict:
    graph = build_linkage_graph(coordinates, reads, "adaptive")
    return graph_diagnostics(graph, reads)


def embed_all_configs(
    projected: np.ndarray,
    reads: list[ReadRecord],
    seed: int,
) -> tuple[dict[str, np.ndarray], dict[str, dict]]:
    coordinates = {"baseline": np.asarray(projected, dtype=np.float32)}
    diagnostics = {
        "baseline": output_embedding_diagnostics(projected, reads)
    }
    systems = {}
    for mode in ("adaptive", "overlap", "linkage"):
        graph = build_linkage_graph(projected, reads, mode)
        systems[mode] = diffusion_system(graph, reads, 32, seed)
    for config in CONFIGS:
        if config.graph_mode == "baseline":
            continue
        system = systems[config.graph_mode]
        embedded = diffusion_coordinates(
            system,
            len(reads),
            config.dimensions,
            config.diffusion_time,
            projected,
            seed,
        )
        coordinates[config.name] = embedded
        diagnostics[config.name] = {
            "input_graph": system.diagnostics,
            "output_space": output_embedding_diagnostics(embedded, reads),
        }
    return coordinates, diagnostics


def calibrate_method(rows: list[dict]) -> DetectorParameters:
    development = [row for row in rows if row["split"] == "development"]
    labels = np.asarray(
        [row["truth_positive"] for row in development],
        dtype=bool,
    )
    scores = np.asarray(
        [row["scores"][PRIMARY_SCORE] for row in development]
    )
    threshold = choose_threshold(labels, scores)
    return DetectorParameters(thresholds={PRIMARY_SCORE: threshold})


def safe_auprc(labels: np.ndarray, scores: np.ndarray) -> float:
    if not np.any(labels):
        return 0.0
    return float(average_precision_score(labels, scores))


def summarize_method(
    rows: list[dict],
    parameters: DetectorParameters,
    split: str,
) -> dict:
    selected = [row for row in rows if row["split"] == split]
    threshold = parameters.thresholds[PRIMARY_SCORE]
    labels = np.asarray(
        [row["truth_positive"] for row in selected],
        dtype=bool,
    )
    scores = np.asarray(
        [row["scores"][PRIMARY_SCORE] for row in selected],
        dtype=float,
    )
    calls = scores >= threshold
    tp = int(np.sum(labels & calls))
    fp = int(np.sum(~labels & calls))
    fn = int(np.sum(labels & ~calls))
    tn = int(np.sum(~labels & ~calls))
    for row, call in zip(selected, calls, strict=True):
        row["call"] = bool(call)

    libraries: dict[str, list[dict]] = defaultdict(list)
    for row in selected:
        libraries[row["library_id"]].append(row)
    library_records = []
    for library_id, group in libraries.items():
        called = [row for row in group if row["call"]]
        abundances = np.asarray(
            [
                row["scores"]["mate_estimated_minor_fraction"]
                for row in called
            ]
        )
        abundance_cv = (
            float(np.std(abundances) / max(np.mean(abundances), 1e-9))
            if len(abundances)
            else math.inf
        )
        library_records.append(
            {
                "library_id": library_id,
                "minor_coverage": group[0]["minor_coverage"],
                "sample_call": (
                    len(called) >= 3 and abundance_cv <= 0.5
                ),
                "n_branch_loci": len(called),
                "abundance_cv": (
                    abundance_cv if math.isfinite(abundance_cv) else None
                ),
            }
        )
    sample_rates = {}
    for minor in MINOR_COVERAGES:
        group = [
            row for row in library_records if row["minor_coverage"] == minor
        ]
        sample_rates[str(minor)] = {
            "calls": int(sum(row["sample_call"] for row in group)),
            "libraries": len(group),
            "call_rate": float(
                np.mean([row["sample_call"] for row in group])
                if group
                else math.nan
            ),
        }
    medium_high = [
        row
        for row in selected
        if row["minor_coverage"] == 5
        and row["stratum"] in ("medium", "high")
    ]
    conserved = [
        row
        for row in selected
        if row["minor_coverage"] == 5 and row["stratum"] == "conserved"
    ]
    single_libraries = [
        row for row in library_records if row["minor_coverage"] == 0
    ]
    fragmentation = np.asarray(
        [
            row["diagnostics"]["output_space"][
                "truth_fragmented_fraction"
            ]
            if "output_space" in row["diagnostics"]
            else row["diagnostics"]["truth_fragmented_fraction"]
            for row in selected
        ]
    )
    return {
        "threshold": threshold,
        "branch_auprc": safe_auprc(labels, scores),
        "precision": tp / max(1, tp + fp),
        "recall": tp / max(1, tp + fn),
        "specificity": tn / max(1, tn + fp),
        "confusion": {"tp": tp, "fp": fp, "fn": fn, "tn": tn},
        "sample_calls": sample_rates,
        "single_strain_specificity": float(
            1.0
            - np.mean([row["sample_call"] for row in single_libraries])
        ),
        "medium_high_branch_recall": float(
            np.mean([row["call"] for row in medium_high])
        ),
        "conserved_false_split_rate": float(
            np.mean([row["call"] for row in conserved])
        ),
        "median_truth_fragmented_fraction": float(
            np.median(fragmentation)
        ),
        "library_records": library_records,
    }


def select_config(
    development_summaries: dict[str, dict],
) -> tuple[str, dict]:
    candidates = [
        name
        for name, summary in development_summaries.items()
        if name.startswith("linkage_")
        and summary["single_strain_specificity"] >= 0.95
        and summary["precision"] >= 0.90
        and summary["conserved_false_split_rate"] <= 0.05
    ]
    if not candidates:
        candidates = [
            name
            for name in development_summaries
            if name.startswith("linkage_")
        ]
    selected = max(
        candidates,
        key=lambda name: (
            development_summaries[name]["sample_calls"]["5"]["call_rate"],
            development_summaries[name]["medium_high_branch_recall"],
            development_summaries[name]["branch_auprc"],
            -development_summaries[name][
                "median_truth_fragmented_fraction"
            ],
        ),
    )
    return selected, {
        "eligible_configs": candidates,
        "selection_order": [
            "development 5x sample call rate",
            "development medium/high recall",
            "development AUPRC",
            "lower development truth-fragmented fraction",
        ],
        "selected": selected,
    }


def gate_result(selected: dict, baseline: dict) -> dict[str, dict]:
    baseline_fragmentation = baseline["median_truth_fragmented_fraction"]
    selected_fragmentation = selected["median_truth_fragmented_fraction"]
    fragmentation_reduction = (
        (baseline_fragmentation - selected_fragmentation)
        / baseline_fragmentation
        if baseline_fragmentation > 0
        else 0.0
    )
    criteria = {
        "sample_detection_20x_5x": {
            "observed": selected["sample_calls"]["5"]["call_rate"],
            "criterion": ">= 0.90",
        },
        "medium_high_branch_recall": {
            "observed": selected["medium_high_branch_recall"],
            "criterion": ">= 0.80",
        },
        "single_strain_specificity": {
            "observed": selected["single_strain_specificity"],
            "criterion": ">= 0.95",
        },
        "conserved_false_split_rate": {
            "observed": selected["conserved_false_split_rate"],
            "criterion": "<= 0.05",
        },
        "truth_fragmentation_reduction": {
            "observed": fragmentation_reduction,
            "criterion": ">= 0.30",
        },
    }
    for item in criteria.values():
        direction, threshold = item["criterion"].split()
        value = item["observed"]
        item["passed"] = (
            value >= float(threshold)
            if direction == ">="
            else value <= float(threshold)
        )
    criteria["all_v1_gate_criteria"] = {
        "passed": all(item["passed"] for item in criteria.values())
    }
    return criteria


def paired_bootstrap(
    rows: list[dict],
    selected_name: str,
    thresholds: dict[str, DetectorParameters],
    seed: int,
    iterations: int = 2_000,
) -> dict:
    heldout = [row for row in rows if row["split"] == "heldout"]
    by_method_library: dict[str, dict[str, list[dict]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for row in heldout:
        by_method_library[row["method"]][row["library_id"]].append(row)
    library_ids = sorted(by_method_library["baseline"])
    library_strata = {
        minor: [
            library_id
            for library_id in library_ids
            if by_method_library["baseline"][library_id][0][
                "minor_coverage"
            ]
            == minor
        ]
        for minor in MINOR_COVERAGES
    }
    rng = np.random.default_rng(seed)
    values = np.empty((iterations, 3))
    for iteration in range(iterations):
        draw = np.concatenate(
            [
                rng.choice(group, size=len(group), replace=True)
                for group in library_strata.values()
                if group
            ]
        )
        metrics = {}
        for method in ("baseline", selected_name):
            sampled = [
                row
                for library_id in draw
                for row in by_method_library[method][str(library_id)]
            ]
            labels = np.asarray(
                [row["truth_positive"] for row in sampled],
                dtype=bool,
            )
            scores = np.asarray(
                [row["scores"][PRIMARY_SCORE] for row in sampled]
            )
            calls = (
                scores
                >= thresholds[method].thresholds[PRIMARY_SCORE]
            )
            metrics[method] = {
                "recall": np.sum(labels & calls) / max(1, np.sum(labels)),
                "auprc": safe_auprc(labels, scores),
                "fragmentation": np.median(
                    [
                        row["diagnostics"]["output_space"][
                            "truth_fragmented_fraction"
                        ]
                        if "output_space" in row["diagnostics"]
                        else row["diagnostics"][
                            "truth_fragmented_fraction"
                        ]
                        for row in sampled
                    ]
                ),
            }
        values[iteration] = (
            metrics[selected_name]["recall"] - metrics["baseline"]["recall"],
            metrics[selected_name]["auprc"] - metrics["baseline"]["auprc"],
            metrics[selected_name]["fragmentation"]
            - metrics["baseline"]["fragmentation"],
        )
    names = (
        "branch_recall_difference",
        "auprc_difference",
        "fragmented_fraction_difference",
    )
    return {
        name: [
            float(value)
            for value in np.quantile(
                values[:, index],
                [0.025, 0.5, 0.975],
            )
        ]
        for index, name in enumerate(names)
    }


def plot_results(
    path: Path,
    summaries: dict[str, dict],
    selected_name: str,
    gate: dict,
) -> None:
    names = ["baseline", "adaptive_t2_d16", "overlap_t2_d16", selected_name]
    labels = ["baseline", "adaptive", "+ overlap", "+ fragment"]
    colors = ["#9ca3af", "#60a5fa", "#2563eb", "#0f766e"]
    fig, axes = plt.subplots(
        2,
        2,
        figsize=(12, 9),
        constrained_layout=True,
    )
    axes[0, 0].bar(
        labels,
        [summaries[name]["branch_auprc"] for name in names],
        color=colors,
    )
    axes[0, 0].set_ylim(0, 1)
    axes[0, 0].set_ylabel("Branch AUPRC")
    axes[0, 0].set_title("A  Held-out branch ranking")

    axes[0, 1].bar(
        labels,
        [
            summaries[name]["median_truth_fragmented_fraction"]
            for name in names
        ],
        color=colors,
    )
    axes[0, 1].set_ylim(0, 1)
    axes[0, 1].set_ylabel("Truth-fragmented read fraction")
    axes[0, 1].set_title("B  Within-strain graph fragmentation")

    rates = [
        summaries[name]["sample_calls"]["5"]["call_rate"]
        for name in names
    ]
    axes[1, 0].bar(labels, rates, color=colors)
    axes[1, 0].axhline(0.9, color="#b91c1c", ls="--", label="gate")
    axes[1, 0].set_ylim(0, 1)
    axes[1, 0].set_ylabel("20×/5× sample call rate")
    axes[1, 0].set_title("C  Difficult-condition detection")
    axes[1, 0].legend(frameon=False)

    criteria = [
        name for name in gate if name != "all_v1_gate_criteria"
    ]
    axes[1, 1].barh(
        [name.replace("_", " ") for name in criteria],
        np.ones(len(criteria)),
        color=[
            "#15803d" if gate[name]["passed"] else "#b91c1c"
            for name in criteria
        ],
    )
    axes[1, 1].set_xlim(0, 1)
    axes[1, 1].set_xticks([])
    axes[1, 1].set_title("D  Frozen v1 advancement gate")
    for axis in axes.flat:
        if axis in (axes[0, 0], axes[0, 1], axes[1, 0]):
            axis.tick_params(axis="x", rotation=18)
    fig.savefig(path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    started = time.perf_counter()
    args.outdir.mkdir(parents=True, exist_ok=True)
    root = Path.cwd()
    assemblies = [
        load_assembly(entry)
        for entry in read_manifest(args.manifest, root)
    ]
    by_isolate = {assembly.entry.isolate: assembly for assembly in assemblies}
    windows = select_windows(
        by_isolate["HDE06"],
        by_isolate["HDE04"],
        args.seed,
    )
    spec = {
        item.name: item for item in build_specs()
    }[PRIMARY_VECTORIZER]
    error_rates = (ERROR_RATES[0],) if args.quick else ERROR_RATES
    replicates = 1 if args.quick else REPLICATES
    observations: list[dict] = []
    libraries_total = (
        2 * len(MINOR_COVERAGES) * len(error_rates) * replicates
    )
    library_index = 0
    for split_index, split in enumerate(("development", "heldout")):
        split_windows = [window for window in windows if window.split == split]
        for minor_coverage in MINOR_COVERAGES:
            for error_rate in error_rates:
                for replicate in range(replicates):
                    library_index += 1
                    run_seed = (
                        args.seed
                        + split_index * 100_000
                        + minor_coverage * 1_000
                        + round(error_rate * 100_000)
                        + replicate
                    )
                    library_id = (
                        f"{split}_T20_m{minor_coverage}_"
                        f"e{error_rate:g}_r{replicate}"
                    )
                    print(
                        f"[{library_index:02d}/{libraries_total}] "
                        f"{library_id}",
                        flush=True,
                    )
                    rng = np.random.default_rng(run_seed)
                    for window_index, window in enumerate(split_windows):
                        reads = simulate_library_window(
                            window,
                            TOTAL_COVERAGE,
                            minor_coverage,
                            error_rate,
                            rng,
                            library_id,
                        )
                        projected = project_sketch(
                            vectorize_reads(reads, spec),
                            128,
                            args.seed,
                        )
                        embeddings, graph_metrics = embed_all_configs(
                            projected,
                            reads,
                            run_seed + window_index,
                        )
                        for config in CONFIGS:
                            scores = detect_window(
                                reads,
                                embeddings[config.name],
                            )
                            observations.append(
                                {
                                    "library_id": library_id,
                                    "split": split,
                                    "window_id": window.window_id,
                                    "stratum": window.stratum,
                                    "method": config.name,
                                    "minor_coverage": minor_coverage,
                                    "error_rate": error_rate,
                                    "replicate": replicate,
                                    "seed": run_seed,
                                    "truth_positive": is_positive_truth(
                                        window.stratum,
                                        minor_coverage,
                                    ),
                                    "scores": scores,
                                    "diagnostics": graph_metrics[
                                        config.name
                                    ],
                                }
                            )

    rows_by_method = {
        config.name: [
            row
            for row in observations
            if row["method"] == config.name
        ]
        for config in CONFIGS
    }
    parameters = {
        name: calibrate_method(rows)
        for name, rows in rows_by_method.items()
    }
    development_summaries = {
        name: summarize_method(rows, parameters[name], "development")
        for name, rows in rows_by_method.items()
    }
    selected_name, selection = select_config(development_summaries)
    heldout_summaries = {
        name: summarize_method(rows, parameters[name], "heldout")
        for name, rows in rows_by_method.items()
    }
    gate = gate_result(
        heldout_summaries[selected_name],
        heldout_summaries["baseline"],
    )
    bootstrap = paired_bootstrap(
        observations,
        selected_name,
        parameters,
        args.seed,
    )
    payload = {
        "design": {
            "seed": args.seed,
            "total_coverage": TOTAL_COVERAGE,
            "minor_coverages": list(MINOR_COVERAGES),
            "error_rates": list(error_rates),
            "replicates": replicates,
            "libraries": libraries_total,
            "windows_per_split": 16,
            "vectorizer": PRIMARY_VECTORIZER,
            "configs": [asdict(config) for config in CONFIGS],
            "minimizer_kmer": MINIMIZER_KMER,
            "minimizer_window": MINIMIZER_WINDOW,
            "min_shared_minimizers": MIN_SHARED_MINIMIZERS,
            "knn_neighbors": KNN_NEIGHBORS,
            "adaptive_edge_weight": "self-tuned cosine kernel",
            "overlap_weight": OVERLAP_WEIGHT,
            "fragment_weight": FRAGMENT_WEIGHT,
            "diffusion_restart": DIFFUSION_RESTART,
            "detector_inputs": (
                "read sequences, read vectors, pair identifiers, and the "
                "existing ordered-bin oracle; source coordinates and strain "
                "labels are evaluation-only"
            ),
            "advancement_rule": (
                "Add unitig nodes and run the full matrix only if every "
                "held-out v1 gate criterion passes."
            ),
        },
        "selection_from_development_only": selection,
        "parameters": {
            name: asdict(value) for name, value in parameters.items()
        },
        "development_summaries": development_summaries,
        "heldout_summaries": heldout_summaries,
        "heldout_v1_gate": gate,
        "paired_library_bootstrap_95_ci": bootstrap,
        "unitig_stage": {
            "executed": False,
            "reason": (
                "v1 gate passed; unitig stage must run separately"
                if gate["all_v1_gate_criteria"]["passed"]
                else "v1 gate failed; unitig/full-matrix stage not entered"
            ),
        },
        "observations": observations,
        "elapsed_seconds": time.perf_counter() - started,
    }
    plot_results(
        args.outdir / "linkage_diffusion_metrics.png",
        heldout_summaries,
        selected_name,
        gate,
    )
    with (args.outdir / "linkage_diffusion_validation.json").open(
        "w"
    ) as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    print(
        json.dumps(
            {
                "selected": selected_name,
                "heldout": heldout_summaries[selected_name],
                "gate": gate,
                "unitig_stage": payload["unitig_stage"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
