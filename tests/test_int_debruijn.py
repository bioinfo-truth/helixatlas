"""Tests for the int-keyed de Bruijn unitig extraction."""

from __future__ import annotations

import unittest

import numpy as np

from helixatlas_path.int_debruijn import int_unitigs
from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_path.weighted_sphere import WeightedSphere, unitigs

K = 20


def _random_reads(seed: int = 7, n: int = 400, length: int = 2000) -> list[str]:
    rng = np.random.default_rng(seed)
    genome = "".join(rng.choice(list("ACGT"), size=length))
    return [genome[int(rng.integers(0, length - 100 + 1)) :][:100] for _ in range(n)]


class IntUnitigsTests(unittest.TestCase):
    def test_matches_weighted_sphere_unitigs(self):
        reads = _random_reads()

        def kw(s):
            return [s[i : i + K] for i in range(len(s) - K + 1)]

        sphere = WeightedSphere(k=K)
        for r in reads:
            sphere.add_walk(kw(r))
            sphere.add_walk(kw(reverse_complement(r)))
        string_units = set(unitigs(sphere, min_support=2))
        int_units = set(int_unitigs(reads, k=K, min_support=2, min_len=0))
        self.assertEqual(string_units, int_units)

    def test_min_len_filters(self):
        reads = _random_reads()
        all_units = int_unitigs(reads, k=K, min_support=2, min_len=0)
        long_units = int_unitigs(reads, k=K, min_support=2, min_len=500)
        self.assertTrue(all(len(u) >= 500 for u in long_units))
        self.assertLessEqual(len(long_units), len(all_units))


if __name__ == "__main__":
    unittest.main()
