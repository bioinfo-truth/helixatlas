#!/usr/bin/env python3
"""Minimal alignment-free read-manifold branching experiment.

The read embedding is a direct, reference-free function:

    read -> canonical k-mers -> fixed CountSketch vector

Genome coordinates and strain labels are retained only for evaluation and
plot coloring. They are never inputs to the embedding or the 2-D projection.
"""

from __future__ import annotations

import argparse
import gzip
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
import umap
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from scipy import sparse
from sklearn.neighbors import NearestNeighbors
from sklearn.random_projection import SparseRandomProjection


BASE_TO_BITS = np.full(256, 255, dtype=np.uint8)
for _base, _bits in zip(b"ACGT", range(4), strict=True):
    BASE_TO_BITS[_base] = _bits


@dataclass(frozen=True)
class ReadRecord:
    name: str
    sequence: str
    strain: int
    start: int
    midpoint: float
    mate: int
    overlaps_variant: bool


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--genome",
        type=Path,
        default=Path("data/GCF_025151535.1_genomic.fna.gz"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--datadir", type=Path, default=Path("data"))
    parser.add_argument("--region-start", type=int, default=1_000_000)
    parser.add_argument("--region-length", type=int, default=12_000)
    parser.add_argument("--variant-length", type=int, default=1_000)
    parser.add_argument("--variant-rate", type=float, default=0.05)
    parser.add_argument("--read-length", type=int, default=150)
    parser.add_argument("--fragment-mean", type=int, default=350)
    parser.add_argument("--fragment-sd", type=int, default=30)
    parser.add_argument("--coverage", type=float, default=100.0)
    parser.add_argument("--strain-b-fraction", type=float, default=0.5)
    parser.add_argument("--error-rate", type=float, default=0.0)
    parser.add_argument("--probe-step", type=int, default=5)
    parser.add_argument("--kmer", type=int, default=15)
    parser.add_argument("--sketch-dim", type=int, default=8192)
    parser.add_argument("--projection-dim", type=int, default=128)
    parser.add_argument("--seed", type=int, default=20260729)
    return parser.parse_args()


def reverse_complement(sequence: str) -> str:
    return str(Seq(sequence).reverse_complement())


def load_single_genome(path: Path) -> tuple[str, str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        records = list(SeqIO.parse(handle, "fasta"))
    if len(records) != 1:
        raise ValueError(f"Expected one genome record, found {len(records)}")
    sequence = str(records[0].seq).upper()
    if set(sequence) - set("ACGT"):
        raise ValueError("Genome contains ambiguous or non-DNA symbols")
    return records[0].id, sequence


def mutate_tract(
    sequence: str,
    tract_start: int,
    tract_length: int,
    mutation_rate: float,
    rng: np.random.Generator,
) -> tuple[str, list[int]]:
    mutable = list(sequence)
    n_mutations = max(1, round(tract_length * mutation_rate))
    positions = np.sort(
        rng.choice(
            np.arange(tract_start, tract_start + tract_length),
            size=n_mutations,
            replace=False,
        )
    )
    bases = np.array(list("ACGT"))
    for position in positions:
        current = mutable[int(position)]
        choices = bases[bases != current]
        mutable[int(position)] = str(rng.choice(choices))
    return "".join(mutable), [int(position) for position in positions]


def write_haplotypes(
    path: Path,
    strain_a: str,
    strain_b: str,
    source_id: str,
    region_start: int,
) -> None:
    records = [
        SeqRecord(
            Seq(strain_a),
            id="strain_A",
            description=f"{source_id}:{region_start}-{region_start + len(strain_a)}",
        ),
        SeqRecord(
            Seq(strain_b),
            id="strain_B",
            description="synthetic SNV-tract derivative",
        ),
    ]
    SeqIO.write(records, path, "fasta")


def simulate_pairs_for_strain(
    sequence: str,
    strain: int,
    n_pairs: int,
    read_length: int,
    fragment_mean: int,
    fragment_sd: int,
    variant_start: int,
    variant_end: int,
    error_rate: float,
    rng: np.random.Generator,
) -> list[ReadRecord]:
    reads: list[ReadRecord] = []
    max_start = len(sequence) - read_length
    for pair_index in range(n_pairs):
        fragment_length = int(round(rng.normal(fragment_mean, fragment_sd)))
        fragment_length = min(
            max(fragment_length, 2 * read_length),
            len(sequence),
        )
        fragment_start = int(rng.integers(0, len(sequence) - fragment_length + 1))
        r1_start = fragment_start
        r2_start = fragment_start + fragment_length - read_length
        r1 = sequence[r1_start : r1_start + read_length]
        r2 = reverse_complement(sequence[r2_start : r2_start + read_length])
        if error_rate:
            r1 = introduce_substitution_errors(r1, error_rate, rng)
            r2 = introduce_substitution_errors(r2, error_rate, rng)
        for mate, start, read_sequence in (
            (1, r1_start, r1),
            (2, r2_start, r2),
        ):
            midpoint = start + read_length / 2
            overlaps = start < variant_end and start + read_length > variant_start
            reads.append(
                ReadRecord(
                    name=f"S{strain}_P{pair_index:06d}/{mate}",
                    sequence=read_sequence,
                    strain=strain,
                    start=start,
                    midpoint=midpoint,
                    mate=mate,
                    overlaps_variant=overlaps,
                )
            )
    if any(read.start < 0 or read.start > max_start for read in reads):
        raise AssertionError("Simulated read outside haplotype")
    return reads


def introduce_substitution_errors(
    sequence: str,
    error_rate: float,
    rng: np.random.Generator,
) -> str:
    if not 0 <= error_rate < 1:
        raise ValueError("error_rate must be in [0, 1)")
    mutable = list(sequence)
    error_positions = np.flatnonzero(rng.random(len(sequence)) < error_rate)
    bases = np.array(list("ACGT"))
    for position in error_positions:
        choices = bases[bases != mutable[int(position)]]
        mutable[int(position)] = str(rng.choice(choices))
    return "".join(mutable)


def simulate_mixture(
    strain_a: str,
    strain_b: str,
    coverage: float,
    strain_b_fraction: float,
    read_length: int,
    fragment_mean: int,
    fragment_sd: int,
    variant_start: int,
    variant_end: int,
    error_rate: float,
    rng: np.random.Generator,
) -> list[ReadRecord]:
    total_pairs = round(coverage * len(strain_a) / (2 * read_length))
    pairs_b = round(total_pairs * strain_b_fraction)
    pairs_a = total_pairs - pairs_b
    reads = simulate_pairs_for_strain(
        strain_a,
        0,
        pairs_a,
        read_length,
        fragment_mean,
        fragment_sd,
        variant_start,
        variant_end,
        error_rate,
        rng,
    )
    reads.extend(
        simulate_pairs_for_strain(
            strain_b,
            1,
            pairs_b,
            read_length,
            fragment_mean,
            fragment_sd,
            variant_start,
            variant_end,
            error_rate,
            rng,
        )
    )
    rng.shuffle(reads)
    return reads


def write_fastq_pair(
    reads: list[ReadRecord],
    prefix: Path,
    error_rate: float,
) -> None:
    handles = {
        1: gzip.open(prefix.with_name(prefix.name + "_R1.fastq.gz"), "wt"),
        2: gzip.open(prefix.with_name(prefix.name + "_R2.fastq.gz"), "wt"),
    }
    phred = 40 if error_rate == 0 else min(40, round(-10 * math.log10(error_rate)))
    quality_character = chr(33 + phred)
    try:
        for read in sorted(reads, key=lambda item: (item.strain, item.name)):
            quality = quality_character * len(read.sequence)
            handles[read.mate].write(
                f"@{read.name} strain={read.strain} start={read.start}\n"
                f"{read.sequence}\n+\n{quality}\n"
            )
    finally:
        for handle in handles.values():
            handle.close()


def tiled_probe_reads(
    strain_a: str,
    strain_b: str,
    read_length: int,
    step: int,
    variant_start: int,
    variant_end: int,
) -> list[ReadRecord]:
    reads: list[ReadRecord] = []
    for strain, sequence in enumerate((strain_a, strain_b)):
        for start in range(0, len(sequence) - read_length + 1, step):
            read_sequence = sequence[start : start + read_length]
            reads.append(
                ReadRecord(
                    name=f"probe_S{strain}_{start}",
                    sequence=read_sequence,
                    strain=strain,
                    start=start,
                    midpoint=start + read_length / 2,
                    mate=1,
                    overlaps_variant=(
                        start < variant_end and start + read_length > variant_start
                    ),
                )
            )
    return reads


def splitmix64(value: int) -> int:
    value = (value + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return (value ^ (value >> 31)) & 0xFFFFFFFFFFFFFFFF


def canonical_kmer_codes(sequence: str, kmer: int):
    mask = (1 << (2 * kmer)) - 1
    forward = 0
    reverse = 0
    valid = 0
    for byte in sequence.encode("ascii"):
        bits = int(BASE_TO_BITS[byte])
        if bits > 3:
            forward = reverse = valid = 0
            continue
        forward = ((forward << 2) | bits) & mask
        reverse = (reverse >> 2) | ((3 - bits) << (2 * (kmer - 1)))
        valid += 1
        if valid >= kmer:
            yield min(forward, reverse)


def countsketch_reads(
    reads: list[ReadRecord],
    kmer: int,
    sketch_dim: int,
) -> sparse.csr_matrix:
    indptr = [0]
    indices: list[int] = []
    data: list[float] = []
    for read in reads:
        counts: dict[int, float] = defaultdict(float)
        for code in canonical_kmer_codes(read.sequence, kmer):
            hashed = splitmix64(code)
            column = hashed % sketch_dim
            sign = 1.0 if (hashed >> 63) == 0 else -1.0
            counts[column] += sign
        norm = math.sqrt(sum(value * value for value in counts.values()))
        if norm == 0:
            raise ValueError(f"No valid k-mers in {read.name}")
        for column, value in sorted(counts.items()):
            indices.append(column)
            data.append(value / norm)
        indptr.append(len(indices))
    return sparse.csr_matrix(
        (
            np.asarray(data, dtype=np.float32),
            np.asarray(indices, dtype=np.int32),
            np.asarray(indptr, dtype=np.int64),
        ),
        shape=(len(reads), sketch_dim),
    )


def project_sketch(
    sketch: sparse.csr_matrix,
    projection_dim: int,
    seed: int,
) -> np.ndarray:
    projector = SparseRandomProjection(
        n_components=projection_dim,
        dense_output=True,
        random_state=seed,
    )
    projected = projector.fit_transform(sketch).astype(np.float32, copy=False)
    norms = np.linalg.norm(projected, axis=1, keepdims=True)
    norms[norms == 0] = 1
    return projected / norms


def cosine_distance_rows(left: sparse.csr_matrix, right: sparse.csr_matrix) -> np.ndarray:
    similarities = np.asarray(left.multiply(right).sum(axis=1)).ravel()
    return 1.0 - similarities


def quantile_dict(values: np.ndarray) -> dict[str, float]:
    if len(values) == 0:
        return {"q25": math.nan, "median": math.nan, "q75": math.nan}
    q25, median, q75 = np.quantile(values, [0.25, 0.5, 0.75])
    return {"q25": float(q25), "median": float(median), "q75": float(q75)}


def probe_diagnostics(
    reads: list[ReadRecord],
    sketch: sparse.csr_matrix,
    projected: np.ndarray,
    read_length: int,
    variant_start: int,
    variant_end: int,
    step: int,
) -> tuple[dict, np.ndarray, np.ndarray]:
    n_per_strain = len(reads) // 2
    if len(reads) != 2 * n_per_strain:
        raise AssertionError("Probe rows must contain equal strain blocks")
    starts = np.array([read.start for read in reads[:n_per_strain]])
    labels = np.array([read.strain for read in reads])

    cross = cosine_distance_rows(
        sketch[:n_per_strain],
        sketch[n_per_strain:],
    )
    affected = (starts < variant_end) & (starts + read_length > variant_start)
    branch_core = (starts >= variant_start) & (
        starts + read_length <= variant_end
    )
    shared = ~affected

    within_shift_a = cosine_distance_rows(
        sketch[: n_per_strain - 1],
        sketch[1:n_per_strain],
    )
    within_shift_b = cosine_distance_rows(
        sketch[n_per_strain : 2 * n_per_strain - 1],
        sketch[n_per_strain + 1 :],
    )
    within_shift = np.concatenate([within_shift_a, within_shift_b])

    neighbors = NearestNeighbors(n_neighbors=11, metric="cosine", n_jobs=-1)
    neighbors.fit(projected)
    _, neighbor_indices = neighbors.kneighbors(projected)
    neighbor_indices = neighbor_indices[:, 1:]
    purity = (labels[neighbor_indices] == labels[:, None]).mean(axis=1)
    all_starts = np.array([read.start for read in reads])
    neighbor_span = np.median(
        np.abs(all_starts[neighbor_indices] - all_starts[:, None]),
        axis=1,
    )
    all_shared = np.tile(shared, 2)
    all_branch_core = np.tile(branch_core, 2)

    local_shift_median = float(np.median(within_shift))
    branch_cross_median = float(np.median(cross[branch_core]))
    separation_ratio = branch_cross_median / max(local_shift_median, 1e-12)

    metrics = {
        "probe_step_bp": step,
        "n_probe_reads": len(reads),
        "cross_strain_distance_shared": quantile_dict(cross[shared]),
        "cross_strain_distance_variant_overlap": quantile_dict(cross[affected]),
        "cross_strain_distance_branch_core": quantile_dict(cross[branch_core]),
        "within_strain_adjacent_probe_distance": quantile_dict(within_shift),
        "branch_to_local_shift_distance_ratio": separation_ratio,
        "knn_same_strain_fraction_shared": float(np.mean(purity[all_shared])),
        "knn_same_strain_fraction_branch_core": float(
            np.mean(purity[all_branch_core])
        ),
        "knn_median_coordinate_span_bp": float(np.median(neighbor_span)),
        "knn_q90_coordinate_span_bp": float(np.quantile(neighbor_span, 0.9)),
    }
    return metrics, starts, cross


def flow_diagnostics(
    reads: list[ReadRecord],
    variant_start: int,
    variant_end: int,
    expected_b_fraction: float,
) -> dict:
    branch_margin = min(100, max(0, (variant_end - variant_start) // 5))
    branch_left = variant_start + branch_margin
    branch_right = variant_end - branch_margin
    branch_length = branch_right - branch_left
    parent_right = variant_start - 250
    parent_left = max(0, parent_right - branch_length)

    parent = [
        read
        for read in reads
        if parent_left <= read.midpoint < parent_right
    ]
    branch = [
        read
        for read in reads
        if branch_left <= read.midpoint < branch_right
    ]
    parent_flow = len(parent) / max(parent_right - parent_left, 1)
    branch_flows = {
        strain: sum(read.strain == strain for read in branch) / branch_length
        for strain in (0, 1)
    }
    branch_total = sum(branch_flows.values())
    flow_error = abs(parent_flow - branch_total) / max(parent_flow, 1e-12)
    estimated_b_fraction = branch_flows[1] / max(branch_total, 1e-12)
    return {
        "parent_interval": [parent_left, parent_right],
        "branch_interval": [branch_left, branch_right],
        "parent_flow_reads_per_bp": parent_flow,
        "branch_A_flow_reads_per_bp": branch_flows[0],
        "branch_B_flow_reads_per_bp": branch_flows[1],
        "branch_sum_flow_reads_per_bp": branch_total,
        "relative_flow_conservation_error": flow_error,
        "expected_strain_B_fraction": expected_b_fraction,
        "estimated_strain_B_fraction": estimated_b_fraction,
        "absolute_abundance_error": abs(
            estimated_b_fraction - expected_b_fraction
        ),
    }


def paired_link_diagnostic(
    reads: list[ReadRecord],
    projected: np.ndarray,
) -> dict:
    by_pair: dict[str, list[int]] = defaultdict(list)
    for index, read in enumerate(reads):
        pair_id = read.name.rsplit("/", 1)[0]
        by_pair[pair_id].append(index)
    distances: list[float] = []
    for indices in by_pair.values():
        if len(indices) != 2:
            continue
        left, right = projected[indices]
        distances.append(float(1.0 - np.dot(left, right)))
    return {
        "n_pairs": len(distances),
        "mate_cosine_distance": quantile_dict(np.asarray(distances)),
    }


def random_read_diagnostics(
    reads: list[ReadRecord],
    projected: np.ndarray,
    variant_start: int,
    variant_end: int,
) -> dict:
    labels = np.array([read.strain for read in reads])
    starts = np.array([read.start for read in reads])
    midpoints = np.array([read.midpoint for read in reads])
    shared = np.array([not read.overlaps_variant for read in reads])
    branch_margin = min(100, max(0, (variant_end - variant_start) // 5))
    branch_core = (midpoints >= variant_start + branch_margin) & (
        midpoints < variant_end - branch_margin
    )

    neighbors = NearestNeighbors(n_neighbors=11, metric="cosine", n_jobs=-1)
    neighbors.fit(projected)
    _, neighbor_indices = neighbors.kneighbors(projected)
    neighbor_indices = neighbor_indices[:, 1:]
    purity = (labels[neighbor_indices] == labels[:, None]).mean(axis=1)
    neighbor_span = np.median(
        np.abs(starts[neighbor_indices] - starts[:, None]),
        axis=1,
    )
    strain_b_fraction = float(np.mean(labels))
    random_purity = strain_b_fraction**2 + (1 - strain_b_fraction) ** 2
    branch_purity = float(np.mean(purity[branch_core]))
    return {
        "n_shared_reads": int(np.sum(shared)),
        "n_branch_core_reads": int(np.sum(branch_core)),
        "knn_same_strain_fraction_shared": float(np.mean(purity[shared])),
        "knn_same_strain_fraction_branch_core": branch_purity,
        "random_mixture_expected_same_strain_fraction": random_purity,
        "normalized_branch_separation": (
            (branch_purity - random_purity) / max(1 - random_purity, 1e-12)
        ),
        "knn_median_coordinate_span_bp": float(np.median(neighbor_span)),
        "knn_q90_coordinate_span_bp": float(np.quantile(neighbor_span, 0.9)),
    }


def plot_random_mixture(
    outpath: Path,
    embedding_2d: np.ndarray,
    reads: list[ReadRecord],
    random_metrics: dict,
    flow: dict,
) -> None:
    labels = np.array([read.strain for read in reads])
    coordinates = np.array([read.start for read in reads])
    affected = np.array([read.overlaps_variant for read in reads])
    palette = np.array(["#2563EB", "#DC2626"])

    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5), constrained_layout=True)
    ax = axes[0]
    ax.scatter(
        embedding_2d[~affected, 0],
        embedding_2d[~affected, 1],
        s=4,
        c="#CBD5E1",
        alpha=0.16,
        linewidths=0,
        label="shared",
    )
    for strain in (0, 1):
        mask = affected & (labels == strain)
        ax.scatter(
            embedding_2d[mask, 0],
            embedding_2d[mask, 1],
            s=10,
            c=palette[strain],
            alpha=0.72,
            linewidths=0,
            label=f"strain {'AB'[strain]}: variant-overlap",
        )
    ax.set_title("Random paired-end mixture")
    ax.set_xlabel("UMAP-1")
    ax.set_ylabel("UMAP-2")
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    scatter = ax.scatter(
        embedding_2d[:, 0],
        embedding_2d[:, 1],
        s=5,
        c=coordinates,
        cmap="viridis",
        alpha=0.35,
        linewidths=0,
    )
    ax.set_title("Validation coordinate (not an input)")
    ax.set_xlabel("UMAP-1")
    ax.set_ylabel("UMAP-2")
    fig.colorbar(scatter, ax=ax, label="read start (bp)")

    ax = axes[2]
    names = ["shared", "branch core"]
    values = [
        random_metrics["knn_same_strain_fraction_shared"],
        random_metrics["knn_same_strain_fraction_branch_core"],
    ]
    ax.bar(names, values, color=["#94A3B8", "#7C3AED"])
    ax.axhline(
        random_metrics["random_mixture_expected_same_strain_fraction"],
        color="#475569",
        linestyle="--",
        linewidth=1,
        label="random-mixture baseline",
    )
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("same-strain fraction among 10 nearest neighbors")
    ax.set_title(
        "Unlabeled local separation\n"
        f"flow error={flow['relative_flow_conservation_error']:.3f}, "
        f"B estimate={flow['estimated_strain_B_fraction']:.3f}"
    )
    ax.legend(frameon=False, fontsize=8)

    fig.suptitle(
        "Actual random read cloud: no alignment used for embedding",
        fontsize=15,
    )
    fig.savefig(outpath, dpi=220)
    plt.close(fig)


def plot_results(
    outpath: Path,
    embedding_2d: np.ndarray,
    probe_reads: list[ReadRecord],
    starts: np.ndarray,
    cross_distances: np.ndarray,
    variant_start: int,
    variant_end: int,
    flow: dict,
) -> None:
    labels = np.array([read.strain for read in probe_reads])
    coordinates = np.array([read.start for read in probe_reads])
    affected = np.array([read.overlaps_variant for read in probe_reads])

    fig, axes = plt.subplots(2, 2, figsize=(13, 10), constrained_layout=True)

    ax = axes[0, 0]
    palette = np.array(["#2563EB", "#DC2626"])
    ax.scatter(
        embedding_2d[~affected, 0],
        embedding_2d[~affected, 1],
        s=5,
        c="#CBD5E1",
        alpha=0.20,
        linewidths=0,
        label="shared",
    )
    for strain in (0, 1):
        mask = affected & (labels == strain)
        ax.scatter(
            embedding_2d[mask, 0],
            embedding_2d[mask, 1],
            s=10,
            c=palette[strain],
            alpha=0.75,
            linewidths=0,
            label=f"strain {'AB'[strain]}: variant-overlap",
        )
    ax.set_title("Alignment-free 2-D read manifold")
    ax.set_xlabel("UMAP-1")
    ax.set_ylabel("UMAP-2")
    ax.legend(frameon=False, fontsize=8)

    ax = axes[0, 1]
    scatter = ax.scatter(
        embedding_2d[:, 0],
        embedding_2d[:, 1],
        s=6,
        c=coordinates,
        cmap="viridis",
        alpha=0.45,
        linewidths=0,
    )
    ax.set_title("Validation coloring by hidden genome coordinate")
    ax.set_xlabel("UMAP-1")
    ax.set_ylabel("UMAP-2")
    fig.colorbar(scatter, ax=ax, label="read start (bp)")

    ax = axes[1, 0]
    ax.plot(starts, cross_distances, color="#7C3AED", linewidth=1.2)
    ax.axvspan(
        variant_start,
        variant_end,
        color="#F59E0B",
        alpha=0.18,
        label="engineered variant tract",
    )
    ax.set_title("Distance between same-start reads from strains A and B")
    ax.set_xlabel("read start (bp)")
    ax.set_ylabel("CountSketch cosine distance")
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1, 1]
    names = ["parent", "branch A", "branch B", "A + B"]
    values = [
        flow["parent_flow_reads_per_bp"],
        flow["branch_A_flow_reads_per_bp"],
        flow["branch_B_flow_reads_per_bp"],
        flow["branch_sum_flow_reads_per_bp"],
    ]
    ax.bar(
        names,
        values,
        color=["#64748B", "#2563EB", "#DC2626", "#7C3AED"],
    )
    ax.set_title(
        "Read-flow conservation "
        f"(relative error {flow['relative_flow_conservation_error']:.3f})"
    )
    ax.set_ylabel("read midpoints per bp")

    fig.suptitle(
        "Synthetic strain branch pilot: no alignment used for embedding",
        fontsize=15,
    )
    fig.savefig(outpath, dpi=220)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    args.datadir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    started = time.perf_counter()

    source_id, genome = load_single_genome(args.genome)
    region_end = args.region_start + args.region_length
    if region_end > len(genome):
        raise ValueError("Requested region exceeds genome length")
    strain_a = genome[args.region_start:region_end]
    variant_start = (args.region_length - args.variant_length) // 2
    variant_end = variant_start + args.variant_length
    strain_b, mutations = mutate_tract(
        strain_a,
        variant_start,
        args.variant_length,
        args.variant_rate,
        rng,
    )

    haplotype_path = args.datadir / "segatella_synthetic_haplotypes.fasta"
    write_haplotypes(
        haplotype_path,
        strain_a,
        strain_b,
        source_id,
        args.region_start,
    )

    mixed_reads = simulate_mixture(
        strain_a,
        strain_b,
        args.coverage,
        args.strain_b_fraction,
        args.read_length,
        args.fragment_mean,
        args.fragment_sd,
        variant_start,
        variant_end,
        args.error_rate,
        rng,
    )
    write_fastq_pair(
        mixed_reads,
        args.datadir / "segatella_mix",
        args.error_rate,
    )

    probe_reads = tiled_probe_reads(
        strain_a,
        strain_b,
        args.read_length,
        args.probe_step,
        variant_start,
        variant_end,
    )

    sketch_started = time.perf_counter()
    probe_sketch = countsketch_reads(
        probe_reads,
        args.kmer,
        args.sketch_dim,
    )
    probe_projected = project_sketch(
        probe_sketch,
        args.projection_dim,
        args.seed,
    )
    sketch_seconds = time.perf_counter() - sketch_started

    diagnostics, starts, cross_distances = probe_diagnostics(
        probe_reads,
        probe_sketch,
        probe_projected,
        args.read_length,
        variant_start,
        variant_end,
        args.probe_step,
    )

    random_sketch_started = time.perf_counter()
    mixed_sketch = countsketch_reads(
        mixed_reads,
        args.kmer,
        args.sketch_dim,
    )
    mixed_projected = project_sketch(
        mixed_sketch,
        args.projection_dim,
        args.seed,
    )
    mixed_sketch_seconds = time.perf_counter() - random_sketch_started
    flow = flow_diagnostics(
        mixed_reads,
        variant_start,
        variant_end,
        args.strain_b_fraction,
    )
    mate = paired_link_diagnostic(mixed_reads, mixed_projected)
    random_metrics = random_read_diagnostics(
        mixed_reads,
        mixed_projected,
        variant_start,
        variant_end,
    )

    umap_started = time.perf_counter()
    reducer = umap.UMAP(
        n_components=2,
        n_neighbors=20,
        min_dist=0.05,
        metric="cosine",
        random_state=args.seed,
        n_jobs=1,
    )
    embedding_2d = reducer.fit_transform(probe_projected)
    probe_umap_seconds = time.perf_counter() - umap_started

    random_umap_started = time.perf_counter()
    random_reducer = umap.UMAP(
        n_components=2,
        n_neighbors=20,
        min_dist=0.05,
        metric="cosine",
        random_state=args.seed,
        n_jobs=1,
    )
    random_embedding_2d = random_reducer.fit_transform(mixed_projected)
    random_umap_seconds = time.perf_counter() - random_umap_started

    plot_results(
        args.outdir / "branch_pilot.png",
        embedding_2d,
        probe_reads,
        starts,
        cross_distances,
        variant_start,
        variant_end,
        flow,
    )
    plot_random_mixture(
        args.outdir / "random_mix_manifold.png",
        random_embedding_2d,
        mixed_reads,
        random_metrics,
        flow,
    )

    summary = {
        "experiment": {
            "reference_accession": "GCF_025151535.1",
            "reference_record": source_id,
            "genome_length_bp": len(genome),
            "region_start_bp": args.region_start,
            "region_length_bp": args.region_length,
            "variant_interval_local_bp": [variant_start, variant_end],
            "variant_rate": args.variant_rate,
            "n_engineered_snvs": len(mutations),
            "engineered_snv_positions_local": mutations,
            "read_length_bp": args.read_length,
            "fragment_mean_bp": args.fragment_mean,
            "fragment_sd_bp": args.fragment_sd,
            "coverage": args.coverage,
            "strain_B_fraction": args.strain_b_fraction,
            "substitution_error_rate": args.error_rate,
            "n_mixed_reads": len(mixed_reads),
            "kmer": args.kmer,
            "sketch_dimension": args.sketch_dim,
            "projection_dimension": args.projection_dim,
            "seed": args.seed,
        },
        "embedding_note": (
            "Genome coordinates and labels were used only for evaluation and "
            "plot coloring, not for CountSketch, random projection, or UMAP."
        ),
        "probe_diagnostics": diagnostics,
        "random_read_diagnostics": random_metrics,
        "flow_diagnostics": flow,
        "paired_end_diagnostic": mate,
        "timing_seconds": {
            "probe_sketch_and_projection": sketch_seconds,
            "mixed_read_sketch_and_projection": mixed_sketch_seconds,
            "probe_umap": probe_umap_seconds,
            "random_mix_umap": random_umap_seconds,
            "total": time.perf_counter() - started,
        },
    }
    with open(args.outdir / "summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
