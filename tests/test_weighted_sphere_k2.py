from __future__ import annotations

import math
import unittest

import numpy as np

from helixatlas_path.weighted_sphere import WeightedSphere

KMER = 20
GENOME_LEN = 2000
SNV_POS = 1000
DEPTH = 20
READ_LENGTH = 100
SEEDS = 8


def _measure_ratio(genome_a, genome_b, a_kmer, b_kmer, r):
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
    return float(np.mean(ratios))


class WeightedSphereK2Tests(unittest.TestCase):
    def test_abundance_ratio_discriminates_k2_from_copy(self):
        rng = np.random.default_rng(2026)
        genome_a = "".join(rng.choice(list("ACGT"), GENOME_LEN))
        alt = [b for b in "ACGT" if b != genome_a[SNV_POS]][0]
        genome_b = genome_a[:SNV_POS] + alt + genome_a[SNV_POS + 1 :]
        a_kmer = genome_a[SNV_POS - 10 : SNV_POS + 10]
        b_kmer = genome_b[SNV_POS - 10 : SNV_POS + 10]

        # frozen threshold: |log2(measured) - log2(r)| <= 0.5 => K=2
        def k2(measured, r):
            return abs(math.log2(measured) - math.log2(r)) <= 0.5

        r3 = _measure_ratio(genome_a, genome_b, a_kmer, b_kmer, 3.0)
        r1 = _measure_ratio(genome_a, genome_b, a_kmer, b_kmer, 1.0)
        # r=3 tracks the mix ratio -> K=2 (two genomes), not stuck at 1:1.
        self.assertTrue(k2(r3, 3.0))
        self.assertGreater(r3, 1.5)
        # r=1 is the irreducible ambiguity: the discriminator does NOT claim K=2.
        self.assertFalse(k2(r1, 1.0))
        # the ratio must track r (K=2), not collapse to 1:1 (K=1+copy).
        self.assertGreater(r3, r1)


if __name__ == "__main__":
    unittest.main()
