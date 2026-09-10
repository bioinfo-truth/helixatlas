"""Tests for the strand-symmetric tetranucleotide-frequency composition signal."""

from __future__ import annotations

import unittest

import numpy as np

from helixatlas_path.composition import (
    _N_DIM,
    tetranucleotide_frequency,
    tnf_distance,
    tnf_matrix,
)
from helixatlas_path.occurrence_index import reverse_complement


class TestTetranucleotideFrequency(unittest.TestCase):
    def test_canonical_dimension_is_136(self):
        self.assertEqual(_N_DIM, 136)

    def test_l1_normalized(self):
        v = tetranucleotide_frequency("ACGTACGTACGTACGT" * 4)
        self.assertAlmostEqual(float(v.sum()), 1.0, places=6)

    def test_strand_symmetric(self):
        seq = "AACCGGTTAACCGGTT" * 8
        fwd = tetranucleotide_frequency(seq)
        rc = tetranucleotide_frequency(reverse_complement(seq))
        np.testing.assert_allclose(fwd, rc, atol=1e-12)

    def test_short_sequence_is_zero(self):
        self.assertEqual(tetranucleotide_frequency("AC").sum(), 0.0)
        self.assertEqual(tetranucleotide_frequency("").sum(), 0.0)

    def test_n_bases_are_skipped(self):
        # "ACGTNNNNACGT" counts the ACGT words and skips windows containing N
        v = tetranucleotide_frequency("ACGTNNNNACGT")
        self.assertGreater(float(v.sum()), 0.0)
        self.assertLessEqual(float(v.sum()), 1.0)

    def test_self_distance_is_zero_and_symmetric(self):
        a = tetranucleotide_frequency("AACCGGTTAACCGGTT" * 8)
        b = tetranucleotide_frequency("GATTACAGATTACA" * 8)
        self.assertAlmostEqual(tnf_distance(a, a), 0.0, places=12)
        self.assertAlmostEqual(tnf_distance(a, b), tnf_distance(b, a), places=12)

    def test_matrix_diagonal_zero(self):
        vecs = [
            tetranucleotide_frequency(s)
            for s in ("AACCGGTTAACCGGTT" * 8, "GATTACAGATTACA" * 8, "ACGTACGTACGTACGT" * 8)
        ]
        m = tnf_matrix(vecs)
        self.assertEqual(m.shape, (3, 3))
        for i in range(3):
            self.assertAlmostEqual(float(m[i, i]), 0.0, places=12)


if __name__ == "__main__":
    unittest.main()
