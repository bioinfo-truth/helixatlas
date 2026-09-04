from __future__ import annotations

import unittest

import numpy as np

from helixatlas_path.weighted_sphere import WeightedSphere

KMER = 20
READ_LENGTH = 100
INSERT = 210
FLANK_LEN = 150
REPEAT_LEN = 150
COPIES = 2


def _tandem(seed: int = 7) -> tuple[str, str]:
    rng = np.random.default_rng(seed)
    bases = "ACGT"

    def rand(n):
        return "".join(rng.choice(list(bases), n))

    x = rand(REPEAT_LEN)
    return rand(FLANK_LEN) + x * COPIES + rand(FLANK_LEN), x


def _reference_kmers(genome: str) -> set[str]:
    return {genome[i : i + KMER] for i in range(READ_LENGTH - KMER, FLANK_LEN - KMER + 1)}


def _repeat_kmers(x: str) -> set[str]:
    return {x[i : i + KMER] for i in range(REPEAT_LEN - KMER + 1)}


def _simulate(genome: str, rng, depth: int, with_pairs: bool) -> WeightedSphere:
    g = WeightedSphere(k=KMER)
    for _ in range(max(1, depth * len(genome) // READ_LENGTH)):
        s = int(rng.integers(0, len(genome) - READ_LENGTH + 1))
        read = genome[s : s + READ_LENGTH]
        g.add_walk([read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)])
    if with_pairs:
        for _ in range(max(0, depth * len(genome) // INSERT)):
            s = int(rng.integers(0, len(genome) - INSERT + 1))
            g.add_paired_link(genome[s : s + KMER], genome[s + 110 : s + 110 + KMER])
    return g


def _crossings(g: WeightedSphere, flank1, x_kmers, flank2):
    left = right = 0
    for src, dsts in g.long.items():
        for dst in dsts:
            if src in flank1 and dst in x_kmers:
                left += 1
            elif src in x_kmers and dst in flank2:
                right += 1
    return left, right


class WeightedSphereClosedLoopTests(unittest.TestCase):
    def test_flow_ratio_is_copy_number_from_reference_walk(self):
        genome, x = _tandem()
        g = WeightedSphere(k=KMER)
        g.add_walk([genome[i : i + KMER] for i in range(len(genome) - KMER + 1)])
        # interior unique flank k-mer (1x) vs interior repeat k-mer (2x)
        ref = genome[80:100]
        rep = x[50:70]
        self.assertEqual(g.flow_ratio(rep, ref), 2.0)

    def test_flow_ratio_converges_to_copy_number_from_reads(self):
        genome, x = _tandem()
        reference = _reference_kmers(genome)
        repeat = _repeat_kmers(x)
        ratios = []
        for seed in range(5):
            g = _simulate(genome, np.random.default_rng(1000 + seed), 32, True)
            ref = float(np.mean([g.weight[k] for k in reference]))
            rep = float(np.mean([g.weight[k] for k in repeat]))
            ratios.append(rep / ref)
        self.assertAlmostEqual(float(np.mean(ratios)), 2.0, delta=0.5)

    def test_paired_links_cross_repeat_boundaries_singles_do_not(self):
        genome, x = _tandem()
        flank1 = {genome[i : i + KMER] for i in range(FLANK_LEN - KMER)}
        x_kmers = _repeat_kmers(x)
        flank2 = {
            genome[FLANK_LEN + REPEAT_LEN * COPIES + i : FLANK_LEN + REPEAT_LEN * COPIES + i + KMER]
            for i in range(FLANK_LEN - KMER)
        }
        singles = _simulate(genome, np.random.default_rng(42), 32, False)
        both = _simulate(genome, np.random.default_rng(42), 32, True)
        self.assertEqual(singles.long_edge_count(), 0)
        self.assertEqual(_crossings(singles, flank1, x_kmers, flank2), (0, 0))
        left, right = _crossings(both, flank1, x_kmers, flank2)
        self.assertGreater(left, 0)
        self.assertGreater(right, 0)


if __name__ == "__main__":
    unittest.main()
