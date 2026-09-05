from __future__ import annotations

import unittest

import numpy as np

from helixatlas_path.read_errors import apply_read_errors, illumina_q_profile

READ = "ACGT" * 25  # 100 bp


class ReadErrorsTests(unittest.TestCase):
    def test_illumina_q_profile(self):
        prof = illumina_q_profile(100)
        self.assertEqual(len(prof), 100)
        self.assertEqual(prof[0], 40)
        self.assertEqual(prof[79], 40)
        self.assertEqual(prof[80], 30)
        self.assertEqual(prof[99], 30)

    def test_substitution_only_preserves_length(self):
        rng = np.random.default_rng(1)
        # high error rate, no indels -> substitutions only, length unchanged
        out = apply_read_errors(READ, rng, [20] * 100, eps_insert=0.0, eps_delete=0.0)
        self.assertEqual(len(out), len(READ))

    def test_indels_change_length(self):
        rng = np.random.default_rng(2)
        # no substitution (very high Q), insertions only -> length grows
        out = apply_read_errors(READ, rng, [1000] * 100, eps_insert=0.3, eps_delete=0.0)
        self.assertGreater(len(out), len(READ))

    def test_high_q_zero_indel_is_identity(self):
        rng = np.random.default_rng(3)
        out = apply_read_errors(READ, rng, [1000] * 100, eps_insert=0.0, eps_delete=0.0)
        self.assertEqual(out, READ)

    def test_deterministic_given_seed(self):
        a = apply_read_errors(READ, np.random.default_rng(7))
        b = apply_read_errors(READ, np.random.default_rng(7))
        self.assertEqual(a, b)


if __name__ == "__main__":
    unittest.main()
