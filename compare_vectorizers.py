#!/usr/bin/env python3
"""Compare fixed-cost read vectorizers on branch geometry."""

from __future__ import annotations

import json
import math
import time
from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import umap
from sklearn.neighbors import NearestNeighbors

from pilot import (
    ReadRecord,
    cosine_distance_rows,
    introduce_substitution_errors,
    load_single_genome,
    mutate_tract,
    project_sketch,
    quantile_dict,
    reverse_complement,
    simulate_mixture,
    tiled_probe_reads,
)
from vectorizers import VectorizerSpec, build_specs, vectorize_reads


SEED = 20260729
REGION_START = 1_000_000
REGION_LENGTH = 12_000
TRACT_START = 5_500
TRACT_LENGTH = 1_000
READ_LENGTH = 150
PROBE_STEP = 5
PROJECTION_DIMENSION = 128
ERROR_RATE = 0.002


def mutation_overlap_mask(
    reads: list[ReadRecord],
    positions: list[int],
) -> np.ndarray:
    mask = np.zeros(len(reads), dtype=bool)
    for index, read in enumerate(reads):
        mask[index] = any(
            read.start <= position < read.start + len(read.sequence)
            for position in positions
        )
    return mask


def probe_metrics(
    reads: list[ReadRecord],
    positions: list[int],
    sketch,
    projected: np.ndarray,
) -> dict:
    n = len(reads) // 2
    if n * 2 != len(reads):
        raise ValueError("Probe reads must contain two equal strain blocks")
    starts = np.array([read.start for read in reads[:n]])
    cross = cosine_distance_rows(sketch[:n], sketch[n:])
    within = np.concatenate(
        [
            cosine_distance_rows(sketch[: n - 1], sketch[1:n]),
            cosine_distance_rows(sketch[n : 2 * n - 1], sketch[n + 1 :]),
        ]
    )
    affected_first = mutation_overlap_mask(reads[:n], positions)
    affected = np.tile(affected_first, 2)
    labels = np.array([read.strain for read in reads])

    neighbors = NearestNeighbors(n_neighbors=11, metric="cosine", n_jobs=-1)
    neighbors.fit(projected)
    _, indices = neighbors.kneighbors(projected)
    indices = indices[:, 1:]
    purity = (labels[indices] == labels[:, None]).mean(axis=1)
    local_shift = float(np.median(within))
    branch_distance = float(np.median(cross[affected_first]))
    return {
        "n_affected_probe_starts": int(np.sum(affected_first)),
        "within_strain_step_distance": quantile_dict(within),
        "cross_strain_affected_distance": quantile_dict(
            cross[affected_first]
        ),
        "branch_to_local_shift_ratio": (
            branch_distance / max(local_shift, 1e-12)
        ),
        "knn_same_strain_fraction_affected": float(
            np.mean(purity[affected])
        ),
        "knn_same_strain_fraction_shared": float(
            np.mean(purity[~affected])
        ),
        "max_cross_distance_shared": float(
            np.max(cross[~affected_first])
        ),
        "starts": starts,
        "cross_distances": cross,
        "affected_first": affected_first,
    }


def random_mix_metrics(
    reads: list[ReadRecord],
    positions: list[int],
    projected: np.ndarray,
) -> dict:
    labels = np.array([read.strain for read in reads])
    affected = mutation_overlap_mask(reads, positions)
    neighbors = NearestNeighbors(n_neighbors=11, metric="cosine", n_jobs=-1)
    neighbors.fit(projected)
    _, indices = neighbors.kneighbors(projected)
    indices = indices[:, 1:]
    purity = (labels[indices] == labels[:, None]).mean(axis=1)
    strain_b_fraction = float(np.mean(labels))
    baseline = strain_b_fraction**2 + (1 - strain_b_fraction) ** 2
    branch_purity = float(np.mean(purity[affected]))
    return {
        "n_reads": len(reads),
        "n_affected_reads": int(np.sum(affected)),
        "knn_same_strain_fraction_affected": branch_purity,
        "knn_same_strain_fraction_shared": float(
            np.mean(purity[~affected])
        ),
        "random_mixture_baseline": baseline,
        "normalized_branch_separation": (
            (branch_purity - baseline) / max(1 - baseline, 1e-12)
        ),
    }


def make_remote_collision_reads(genome: str) -> list[ReadRecord]:
    reads: list[ReadRecord] = []
    block_starts = np.linspace(
        50_000,
        len(genome) - 55_000,
        num=12,
        dtype=int,
    )
    for block_index, block_start in enumerate(block_starts):
        for local_start in range(0, 4_000 - READ_LENGTH + 1, 10):
            absolute_start = int(block_start + local_start)
            sequence = genome[
                absolute_start : absolute_start + READ_LENGTH
            ]
            reads.append(
                ReadRecord(
                    name=f"remote_{block_index}_{absolute_start}",
                    sequence=sequence,
                    strain=0,
                    start=absolute_start,
                    midpoint=absolute_start + READ_LENGTH / 2,
                    mate=1,
                    overlaps_variant=False,
                )
            )
    return reads


def remote_collision_metrics(
    reads: list[ReadRecord],
    projected: np.ndarray,
) -> dict:
    coordinates = np.array([read.start for read in reads])
    neighbors = NearestNeighbors(n_neighbors=11, metric="cosine", n_jobs=-1)
    neighbors.fit(projected)
    _, indices = neighbors.kneighbors(projected)
    indices = indices[:, 1:]
    spans = np.abs(coordinates[indices] - coordinates[:, None])
    return {
        "n_reads": len(reads),
        "median_neighbor_coordinate_span_bp": float(np.median(spans)),
        "q90_neighbor_coordinate_span_bp": float(np.quantile(spans, 0.9)),
        "remote_collision_fraction_over_1kb": float(np.mean(spans > 1_000)),
        "remote_collision_fraction_over_10kb": float(
            np.mean(spans > 10_000)
        ),
    }


def reverse_complement_error(
    spec: VectorizerSpec,
    sequence: str,
) -> float:
    reads = [
        ReadRecord("forward", sequence, 0, 0, 75, 1, False),
        ReadRecord(
            "reverse",
            reverse_complement(sequence),
            0,
            0,
            75,
            1,
            False,
        ),
    ]
    sketch = vectorize_reads(reads, spec)
    return max(
        0.0,
        float(cosine_distance_rows(sketch[:1], sketch[1:])[0]),
    )


def error_perturbation_metrics(
    reads: list[ReadRecord],
    spec: VectorizerSpec,
    error_rate: float,
    seed: int,
) -> dict:
    rng = np.random.default_rng(seed)
    corrupted = [
        replace(
            read,
            sequence=introduce_substitution_errors(
                read.sequence,
                error_rate,
                rng,
            ),
        )
        for read in reads
    ]
    clean_sketch = vectorize_reads(reads, spec)
    corrupted_sketch = vectorize_reads(corrupted, spec)
    distances = cosine_distance_rows(clean_sketch, corrupted_sketch)
    changed = np.array(
        [
            clean.sequence != noisy.sequence
            for clean, noisy in zip(reads, corrupted, strict=True)
        ]
    )
    return {
        "error_rate": error_rate,
        "fraction_reads_with_error": float(np.mean(changed)),
        "all_read_error_distance": quantile_dict(distances),
        "changed_read_error_distance": quantile_dict(distances[changed]),
        "mean_changed_read_error_distance": float(
            np.mean(distances[changed])
        ),
    }


def json_ready_probe_metrics(metrics: dict) -> dict:
    return {
        key: value
        for key, value in metrics.items()
        if key not in {"starts", "cross_distances", "affected_first"}
    }


def plot_umaps(
    outpath: Path,
    embeddings: dict[str, np.ndarray],
    reads: list[ReadRecord],
    positions: list[int],
) -> None:
    labels = np.array([read.strain for read in reads])
    affected = mutation_overlap_mask(reads, positions)
    palette = np.array(["#2563EB", "#DC2626"])
    ncols = 2 if len(embeddings) > 3 else len(embeddings)
    nrows = math.ceil(len(embeddings) / ncols)
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(7 * ncols, 5.2 * nrows),
        constrained_layout=True,
    )
    flat_axes = np.atleast_1d(axes).ravel()
    for ax, (name, embedding) in zip(
        flat_axes,
        embeddings.items(),
        strict=False,
    ):
        ax.scatter(
            embedding[~affected, 0],
            embedding[~affected, 1],
            s=4,
            c="#CBD5E1",
            alpha=0.15,
            linewidths=0,
        )
        for strain in (0, 1):
            mask = affected & (labels == strain)
            ax.scatter(
                embedding[mask, 0],
                embedding[mask, 1],
                s=9,
                c=palette[strain],
                alpha=0.72,
                linewidths=0,
                label=f"strain {'AB'[strain]}",
            )
        ax.set_title(name)
        ax.set_xlabel("UMAP-1")
        ax.set_ylabel("UMAP-2")
        ax.legend(frameon=False, fontsize=8)
    for ax in flat_axes[len(embeddings) :]:
        ax.set_visible(False)
    fig.suptitle(
        "Same reads, same final dimensions: vectorizer comparison",
        fontsize=15,
    )
    fig.savefig(outpath, dpi=220)
    plt.close(fig)


def plot_metric_summary(outpath: Path, payload: dict) -> None:
    names = list(payload["vectorizers"])
    labels = {
        "single_k15": "single k=15",
        "k15_plus_order16_lite": "k=15 + order-lite",
        "multi_k11_15_21": "multi-k",
        "multi_k_plus_order": "multi-k + order",
    }
    display = [labels[name] for name in names]
    single_ratios = [
        payload["vectorizers"][name]["probe"]["single_snv"][
            "branch_to_local_shift_ratio"
        ]
        for name in names
    ]
    sparse_error = [
        payload["vectorizers"][name]["random_mix_with_error"]["sparse_10"][
            "normalized_branch_separation"
        ]
        for name in names
    ]
    remote = [
        payload["vectorizers"][name]["remote_collision"][
            "remote_collision_fraction_over_10kb"
        ]
        for name in names
    ]
    throughput = [
        payload["vectorizers"][name]["timing"][
            "probe_reads_per_second"
        ]
        for name in names
    ]

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
    panels = (
        (
            axes[0, 0],
            single_ratios,
            "Single-SNV branch / local-shift distance",
            False,
        ),
        (
            axes[0, 1],
            sparse_error,
            "10-SNV branch separation with 0.2% errors",
            False,
        ),
        (
            axes[1, 0],
            remote,
            "Remote-neighbor collision fraction (>10 kb)",
            False,
        ),
        (
            axes[1, 1],
            throughput,
            "Pure-Python vectorization throughput (reads/s)",
            True,
        ),
    )
    colors = ["#64748B", "#0EA5E9", "#2563EB", "#7C3AED"]
    for ax, values, title, log_scale in panels:
        ax.bar(display, values, color=colors)
        ax.set_title(title)
        ax.tick_params(axis="x", rotation=12)
        if log_scale:
            ax.set_yscale("log")
    fig.savefig(outpath, dpi=220)
    plt.close(fig)


def main() -> None:
    root = Path(__file__).resolve().parent
    genome_path = root / "data/GCF_025151535.1_genomic.fna.gz"
    outdir = root / "results"
    outdir.mkdir(exist_ok=True)
    _, genome = load_single_genome(genome_path)
    strain_a = genome[REGION_START : REGION_START + REGION_LENGTH]

    strong_b, strong_positions = mutate_tract(
        strain_a,
        TRACT_START,
        TRACT_LENGTH,
        0.05,
        np.random.default_rng(SEED),
    )
    sparse_b, sparse_positions = mutate_tract(
        strain_a,
        TRACT_START,
        TRACT_LENGTH,
        0.01,
        np.random.default_rng(SEED),
    )
    single_b, single_positions = mutate_tract(
        strain_a,
        TRACT_START + TRACT_LENGTH // 2,
        1,
        1.0,
        np.random.default_rng(SEED),
    )
    scenarios = {
        "single_snv": (single_b, single_positions),
        "sparse_10": (sparse_b, sparse_positions),
        "strong_50": (strong_b, strong_positions),
    }
    probe_sets = {
        name: tiled_probe_reads(
            strain_a,
            strain_b,
            READ_LENGTH,
            PROBE_STEP,
            TRACT_START,
            TRACT_START + TRACT_LENGTH,
        )
        for name, (strain_b, _) in scenarios.items()
    }
    strong_error_mix = simulate_mixture(
        strain_a,
        strong_b,
        coverage=100,
        strain_b_fraction=0.5,
        read_length=READ_LENGTH,
        fragment_mean=350,
        fragment_sd=30,
        variant_start=TRACT_START,
        variant_end=TRACT_START + TRACT_LENGTH,
        error_rate=ERROR_RATE,
        rng=np.random.default_rng(SEED + 1),
    )
    sparse_error_mix = simulate_mixture(
        strain_a,
        sparse_b,
        coverage=100,
        strain_b_fraction=0.5,
        read_length=READ_LENGTH,
        fragment_mean=350,
        fragment_sd=30,
        variant_start=TRACT_START,
        variant_end=TRACT_START + TRACT_LENGTH,
        error_rate=ERROR_RATE,
        rng=np.random.default_rng(SEED + 2),
    )
    remote_reads = make_remote_collision_reads(genome)

    payload = {
        "design": {
            "reference": "GCF_025151535.1",
            "read_length_bp": READ_LENGTH,
            "probe_step_bp": PROBE_STEP,
            "sketch_dimension": 8192,
            "projection_dimension": PROJECTION_DIMENSION,
            "sequencing_substitution_error_rate": ERROR_RATE,
            "scenario_snvs": {
                name: len(positions)
                for name, (_, positions) in scenarios.items()
            },
            "note": (
                "Coordinates and strain labels are evaluation-only. All "
                "vectorizers use one read at a time and no reference."
            ),
        },
        "vectorizers": {},
    }
    strong_umaps: dict[str, np.ndarray] = {}

    for spec in build_specs():
        spec_started = time.perf_counter()
        probe_results = {}
        strong_projected = None
        mapping_seconds = math.nan
        strong_nnz_per_read = math.nan
        strong_sparse_bytes_per_read = math.nan
        for scenario_name, reads in probe_sets.items():
            vector_started = time.perf_counter()
            sketch = vectorize_reads(reads, spec)
            elapsed = time.perf_counter() - vector_started
            projected = project_sketch(
                sketch,
                PROJECTION_DIMENSION,
                SEED,
            )
            if scenario_name == "strong_50":
                mapping_seconds = elapsed
                strong_projected = projected
                strong_nnz_per_read = sketch.nnz / len(reads)
                sparse_bytes = (
                    sketch.data.nbytes
                    + sketch.indices.nbytes
                    + sketch.indptr.nbytes
                )
                strong_sparse_bytes_per_read = sparse_bytes / len(reads)
            metrics = probe_metrics(
                reads,
                scenarios[scenario_name][1],
                sketch,
                projected,
            )
            probe_results[scenario_name] = json_ready_probe_metrics(metrics)

        error_mix_results = {}
        for scenario_name, reads, positions in (
            ("sparse_10", sparse_error_mix, sparse_positions),
            ("strong_50", strong_error_mix, strong_positions),
        ):
            sketch = vectorize_reads(reads, spec)
            projected = project_sketch(
                sketch,
                PROJECTION_DIMENSION,
                SEED,
            )
            error_mix_results[scenario_name] = random_mix_metrics(
                reads,
                positions,
                projected,
            )

        remote_started = time.perf_counter()
        remote_sketch = vectorize_reads(remote_reads, spec)
        remote_vector_seconds = time.perf_counter() - remote_started
        remote_projected = project_sketch(
            remote_sketch,
            PROJECTION_DIMENSION,
            SEED,
        )
        remote_metrics = remote_collision_metrics(
            remote_reads,
            remote_projected,
        )

        clean_error_probe = probe_sets["strong_50"][: len(
            probe_sets["strong_50"]
        ) // 2]
        noise_metrics = error_perturbation_metrics(
            clean_error_probe,
            spec,
            ERROR_RATE,
            SEED,
        )
        rc_error = reverse_complement_error(
            spec,
            strain_a[:READ_LENGTH],
        )

        if strong_projected is None:
            raise AssertionError("Missing strong projection")
        reducer = umap.UMAP(
            n_components=2,
            n_neighbors=20,
            min_dist=0.05,
            metric="cosine",
            random_state=SEED,
            n_jobs=1,
        )
        strong_umaps[spec.name] = reducer.fit_transform(strong_projected)

        payload["vectorizers"][spec.name] = {
            "channels": [
                {
                    "kind": channel.kind,
                    "kmer": channel.kmer,
                    "lag": channel.lag,
                    "dimension": channel.dimension,
                    "weight": channel.weight,
                }
                for channel in spec.channels
            ],
            "reverse_complement_cosine_error": rc_error,
            "probe": probe_results,
            "random_mix_with_error": error_mix_results,
            "error_perturbation": noise_metrics,
            "remote_collision": remote_metrics,
            "timing": {
                "probe_vectorization_seconds": mapping_seconds,
                "probe_reads_per_second": (
                    len(probe_sets["strong_50"]) / mapping_seconds
                ),
                "average_nonzero_features_per_probe_read": (
                    strong_nnz_per_read
                ),
                "sparse_bytes_per_probe_read": (
                    strong_sparse_bytes_per_read
                ),
                "remote_vectorization_seconds": remote_vector_seconds,
                "remote_reads_per_second": (
                    len(remote_reads) / remote_vector_seconds
                ),
                "total_vectorizer_benchmark_seconds": (
                    time.perf_counter() - spec_started
                ),
            },
        }

    with open(outdir / "vectorizer_comparison.json", "w") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")

    plot_umaps(
        outdir / "vectorizer_umap.png",
        strong_umaps,
        probe_sets["strong_50"],
        strong_positions,
    )
    plot_metric_summary(
        outdir / "vectorizer_metrics.png",
        payload,
    )
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
