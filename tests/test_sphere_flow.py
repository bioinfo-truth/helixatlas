from __future__ import annotations

import unittest

from helixatlas_path.sphere_flow import round_unambiguous


class RoundUnambiguousTests(unittest.TestCase):
    def test_commits_when_unique_integer_within_tolerance(self):
        self.assertEqual(round_unambiguous(2.05, 0.1), 2)
        self.assertEqual(round_unambiguous(0.98, 0.05), 1)
        self.assertEqual(round_unambiguous(3.2, 0.2), 3)

    def test_abstains_when_competing_integer_within_tolerance(self):
        # R close to the 2/3 boundary with wide std -> both 2 and 3 plausible.
        self.assertIsNone(round_unambiguous(2.45, 0.3))
        self.assertIsNone(round_unambiguous(3.52, 1.1))

    def test_abstains_on_non_finite(self):
        self.assertIsNone(round_unambiguous(float("nan"), 0.1))
        self.assertIsNone(round_unambiguous(2.0, float("inf")))

    def test_rejects_negative_std(self):
        with self.assertRaises(ValueError):
            round_unambiguous(2.0, -0.1)

    def test_zero_std_commits_exact_integer(self):
        self.assertEqual(round_unambiguous(2.0, 0.0), 2)


if __name__ == "__main__":
    unittest.main()
