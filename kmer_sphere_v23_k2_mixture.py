"""V23 K>=2 two-genome mixture test (frozen spec: docs/v23-k2-mixture-spec.md).

Builds two synthetic genomes sharing a backbone with a single-nucleotide
difference, materializes reads at a known abundance ratio, and measures whether
the two alleles' occurrence-count flow ratio recovers that ratio (=> K=2, two
genomes) rather than collapsing to 1:1 (=> K=1 + copy=2, one genome).
"""

from __future__ import annotations

import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.occurrence_index import KMER

RESULT = Path("results/kmer_sphere_v23_k2_mixture.json")
GENOME_LEN = 2000
SNV_POS = 1000
DEPTH = 20
READ_LENGTH = 100
SEEDS = 8


def _count_occurrences(read: str, kmer: str) -> int:
    return sum(1 for i in range(len(read) - len(kmer) + 1) if read[i : i + len(kmer)] == kmer)


def _measure_ratio(genome_a: str, genome_b: str, a_kmer: str, b_kmer: str, r: float) -> list[float]:
    ratios = []
    for seed in range(SEEDS):
        srng = np.random.default_rng(seed)
        n_reads = int(DEPTH * GENOME_LEN / READ_LENGTH)
        flow = Counter()
        for _ in range(n_reads):
            use_a = srng.random() < r / (r + 1.0)
            g = genome_a if use_a else genome_b
            s = int(srng.integers(0, GENOME_LEN - READ_LENGTH + 1))
            read = g[s : s + READ_LENGTH]
            flow[a_kmer] += _count_occurrences(read, a_kmer)
            flow[b_kmer] += _count_occurrences(read, b_kmer)
        ratios.append(flow[a_kmer] / max(1, flow[b_kmer]))
    return ratios


def run() -> dict:
    rng = np.random.default_rng(2026)
    genome_a = "".join(rng.choice(list("ACGT"), GENOME_LEN))
    alt = [b for b in "ACGT" if b != genome_a[SNV_POS]][0]
    genome_b = genome_a[:SNV_POS] + alt + genome_a[SNV_POS + 1 :]

    a_kmer = genome_a[SNV_POS - 10 : SNV_POS + 10]
    b_kmer = genome_b[SNV_POS - 10 : SNV_POS + 10]

    arms = {}
    for r in (1, 3):
        ratios = _measure_ratio(genome_a, genome_b, a_kmer, b_kmer, r)
        mean_ratio = float(np.mean(ratios))
        # |log2(measured) - log2(expected)| <= 0.5 => attributed K=2 at ratio r
        k2 = abs(math.log2(mean_ratio) - math.log2(r)) <= 0.5
        arms[f"r{r}"] = {
            "expected_ratio": r,
            "measured_ratio": round(mean_ratio, 3),
            "per_seed_ratios": [round(x, 3) for x in ratios],
            "attributed": "K=2" if k2 else "ambiguous_or_K1_copy",
        }
    payload = {
        "experiment": "v23_k2_two_genome_mixture",
        "qualification_claimed": False,
        "note": (
            "abundance-ratio discriminator: K=2 (two genomes) recovers the mix "
            "ratio r; K=1+copy=2 always gives 1:1. r=3 recovers ~3 => K=2; "
            "r=1 is the irreducible ambiguity (K=2 at 1:1 equals K=1+copy)."
        ),
        "arms": arms,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    started = time.perf_counter()
    payload = run()
    print(f"elapsed {time.perf_counter() - started:.1f}s")
    for name, arm in payload["arms"].items():
        print(f"{name}: measured_ratio={arm['measured_ratio']} -> {arm['attributed']}")


if __name__ == "__main__":
    main()
