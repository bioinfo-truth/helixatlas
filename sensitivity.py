#!/usr/bin/env python3
"""Sensitivity sweep for alignment-free branching versus SNV count."""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.neighbors import NearestNeighbors

from pilot import (
    cosine_distance_rows,
    countsketch_reads,
    load_single_genome,
    project_sketch,
    quantile_dict,
    tiled_probe_reads,
)


SEED = 20260729
REGION_START = 1_000_000
REGION_LENGTH = 12_000
READ_LENGTH = 150
TRACT_START = 5_500
TRACT_LENGTH = 1_000
PROBE_STEP = 5
KMER = 15
SKETCH_DIM = 8_192
PROJECTION_DIM = 128
SNV_COUNTS = [0, 1, 2, 5, 10, 20, 50]


def mutate_positions(
    sequence: str,
    positions: list[int],
    rng: np.random.Generator,
) -> str:
    mutable = list(sequence)
    bases = np.array(list("ACGT"))
    for position in positions:
        choices = bases[bases != mutable[position]]
        mutable[position] = str(rng.choice(choices))
    return "".join(mutable)


def evaluate_count(
    strain_a: str,
    positions: list[int],
    seed: int,
) -> dict:
    rng = np.random.default_rng(seed)
    strain_b = mutate_positions(strain_a, positions, rng)
    reads = tiled_probe_reads(
        strain_a,
        strain_b,
        READ_LENGTH,
        PROBE_STEP,
        TRACT_START,
        TRACT_START + TRACT_LENGTH,
    )
    sketch = countsketch_reads(reads, KMER, SKETCH_DIM)
    projected = project_sketch(sketch, PROJECTION_DIM, seed)
    n = len(reads) // 2
    starts = np.array([read.start for read in reads[:n]])
    labels = np.array([read.strain for read in reads])
    cross = cosine_distance_rows(sketch[:n], sketch[n:])
    within = np.concatenate(
        [
            cosine_distance_rows(sketch[: n - 1], sketch[1:n]),
            cosine_distance_rows(sketch[n : 2 * n - 1], sketch[n + 1 :]),
        ]
    )

    affected = np.zeros(n, dtype=bool)
    for position in positions:
        affected |= (starts <= position) & (starts + READ_LENGTH > position)
    shared = ~affected

    neighbors = NearestNeighbors(n_neighbors=11, metric="cosine", n_jobs=-1)
    neighbors.fit(projected)
    _, indices = neighbors.kneighbors(projected)
    indices = indices[:, 1:]
    purity = (labels[indices] == labels[:, None]).mean(axis=1)
    affected_both = np.tile(affected, 2)
    shared_both = np.tile(shared, 2)

    local_shift = float(np.median(within))
    affected_cross = cross[affected]
    if len(affected_cross):
        affected_median = float(np.median(affected_cross))
        ratio = affected_median / max(local_shift, 1e-12)
        affected_purity = float(np.mean(purity[affected_both]))
    else:
        affected_median = 0.0
        ratio = 0.0
        affected_purity = float("nan")

    return {
        "n_snvs": len(positions),
        "positions": [int(position) for position in positions],
        "n_affected_probe_starts": int(np.sum(affected)),
        "affected_cross_distance": quantile_dict(affected_cross),
        "median_within_strain_step_distance": local_shift,
        "branch_to_local_shift_ratio": ratio,
        "knn_same_strain_fraction_affected": affected_purity,
        "knn_same_strain_fraction_shared": float(np.mean(purity[shared_both])),
        "max_cross_distance_shared": float(np.max(cross[shared])),
    }


def main() -> None:
    root = Path(__file__).resolve().parent
    genome_path = root / "data/GCF_025151535.1_genomic.fna.gz"
    outdir = root / "results"
    outdir.mkdir(exist_ok=True)
    _, genome = load_single_genome(genome_path)
    strain_a = genome[REGION_START : REGION_START + REGION_LENGTH]

    # Nested positions keep each harder scenario as a strict superset of the
    # preceding scenario. The first SNV is centered in the tract.
    rng = np.random.default_rng(SEED)
    candidates = np.arange(TRACT_START, TRACT_START + TRACT_LENGTH)
    candidates = candidates[candidates != TRACT_START + TRACT_LENGTH // 2]
    randomized = list(rng.permutation(candidates))
    ordered_positions = [TRACT_START + TRACT_LENGTH // 2] + randomized

    started = time.perf_counter()
    results = []
    for index, count in enumerate(SNV_COUNTS):
        positions = sorted(int(position) for position in ordered_positions[:count])
        results.append(evaluate_count(strain_a, positions, SEED + index))

    payload = {
        "design": {
            "snv_counts": SNV_COUNTS,
            "read_length_bp": READ_LENGTH,
            "probe_step_bp": PROBE_STEP,
            "variant_tract_bp": [TRACT_START, TRACT_START + TRACT_LENGTH],
            "kmer": KMER,
            "sketch_dimension": SKETCH_DIM,
            "projection_dimension": PROJECTION_DIM,
            "seed": SEED,
        },
        "results": results,
        "elapsed_seconds": time.perf_counter() - started,
    }
    with open(outdir / "sensitivity.json", "w") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")

    x = np.array(SNV_COUNTS[1:])
    ratios = np.array(
        [item["branch_to_local_shift_ratio"] for item in results[1:]]
    )
    purities = np.array(
        [item["knn_same_strain_fraction_affected"] for item in results[1:]]
    )
    fig, left = plt.subplots(figsize=(8.5, 5.5), constrained_layout=True)
    left.plot(x, ratios, "o-", color="#7C3AED", label="separation / local shift")
    left.axhline(1.0, color="#64748B", linestyle="--", linewidth=1)
    left.set_xscale("log")
    left.set_xlabel("engineered SNVs in 1 kb tract")
    left.set_ylabel("median distance ratio", color="#7C3AED")
    left.tick_params(axis="y", labelcolor="#7C3AED")
    left.set_xticks(x, labels=[str(value) for value in x])

    right = left.twinx()
    right.plot(x, purities, "s-", color="#DC2626", label="local strain purity")
    right.axhline(0.5, color="#64748B", linestyle=":", linewidth=1)
    right.set_ylim(0.45, 1.02)
    right.set_ylabel(
        "same-strain fraction among 10 nearest neighbors",
        color="#DC2626",
    )
    right.tick_params(axis="y", labelcolor="#DC2626")
    left.set_title("Alignment-free branch sensitivity to local SNV count")
    fig.savefig(outdir / "sensitivity.png", dpi=220)
    plt.close(fig)
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
