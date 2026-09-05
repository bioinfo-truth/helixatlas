"""V23 weighted sphere — K>=2 two-genome mixture (frozen spec: v23-k2-mixture-spec.md).

Ports the frozen K>=2 abundance-ratio discriminator onto the unified weighted
sphere: instead of a raw occurrence Counter, the two alleles' flow ratio is read
straight off ``WeightedSphere`` weights — the same graph that carries copy number
and placement.  Two synthetic genomes share a backbone with one SNV; reads are
materialized at ratio ``r:1``.  Under K=2 the two SNV-spanning k-mers' flow ratio
tracks ``r``; under K=1+copy=2 it is stuck at 1:1.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_v23_weighted_k2_mixture.json")

KMER = 20
GENOME_LEN = 2000
SNV_POS = 1000
DEPTH = 20
READ_LENGTH = 100
SEEDS = 8


def _measure_ratio(genome_a: str, genome_b: str, a_kmer: str, b_kmer: str, r: float) -> list[float]:
    ratios = []
    for seed in range(SEEDS):
        srng = np.random.default_rng(seed)
        n_reads = int(DEPTH * GENOME_LEN / READ_LENGTH)
        g = WeightedSphere(k=KMER)
        for _ in range(n_reads):
            use_a = srng.random() < r / (r + 1.0)
            genome = genome_a if use_a else genome_b
            s = int(srng.integers(0, GENOME_LEN - READ_LENGTH + 1))
            read = genome[s : s + READ_LENGTH]
            g.add_walk([read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)])
        ratios.append(g.flow_ratio(a_kmer, b_kmer))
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
        # frozen threshold: |log2(measured) - log2(r)| <= 0.5 => K=2
        k2 = abs(math.log2(mean_ratio) - math.log2(r)) <= 0.5
        attribution = "K=2" if k2 else "ambiguous_or_K1_copy"
        arms[f"r{r}"] = {
            "expected_ratio": r,
            "measured_ratio": round(mean_ratio, 3),
            "per_seed_ratios": [round(x, 3) for x in ratios],
            "attribution": attribution,
        }

    checks = {
        "G1_r3_recovers_ratio_is_K2": arms["r3"]["attribution"] == "K=2",
        "G2_r1_discriminator_abstains": arms["r1"]["attribution"] == "ambiguous_or_K1_copy",
    }
    payload = {
        "experiment": "v23_weighted_sphere_k2_mixture",
        "qualification_claimed": False,
        "frozen_spec": "docs/v23-k2-mixture-spec.md",
        "note": (
            "abundance-ratio discriminator read off WeightedSphere weights: "
            "K=2 recovers mix ratio r; K=1+copy=2 is stuck at 1:1."
        ),
        "arms": arms,
        "checks": checks,
        "passed": all(checks.values()),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
