from __future__ import annotations

import unittest

from helixatlas_path.factor_graph import (
    abundance_factor_graph,
    decide,
    decide_K2,
    k2_mass,
)


class FactorGraphTests(unittest.TestCase):
    def test_posterior_normalized(self):
        hyps = abundance_factor_graph(3000, 1000, 50, 50)
        self.assertAlmostEqual(sum(h.mass for h in hyps), 1.0, places=9)

    def test_r3_commits_k2(self):
        # A flow >> B flow => non-1:1 => K=2
        hyps = abundance_factor_graph(3000, 1000, 50, 50)
        top, committed = decide(hyps, 0.95)
        self.assertEqual(top.r, 3.0)
        self.assertTrue(committed)
        mass, committed_k2 = decide_K2(hyps, 0.95)
        self.assertGreaterEqual(mass, 0.95)
        self.assertTrue(committed_k2)

    def test_r1_abstains_on_k2(self):
        # equal flow => 1:1 => K ambiguous (abstain on K=2)
        hyps = abundance_factor_graph(1000, 1000, 50, 50)
        top, _ = decide(hyps, 0.95)
        self.assertEqual(top.r, 1.0)
        mass, committed_k2 = decide_K2(hyps, 0.95)
        self.assertLess(mass, 0.95)
        self.assertFalse(committed_k2)

    def test_k2_mass_is_non_unity_mass(self):
        hyps = abundance_factor_graph(3000, 1000, 50, 50)
        self.assertAlmostEqual(k2_mass(hyps), 1.0 - next(h.mass for h in hyps if h.r == 1.0), places=9)

    def test_empty_observation(self):
        self.assertEqual(abundance_factor_graph(0, 0, 50, 50), [])

    def test_read_count_model_commits_k2_at_r3(self):
        # read-count observation (n_A=n_B=1 -> p = r/(r+1))
        hyps = abundance_factor_graph(1200, 400, 1, 1)
        mass, committed = decide_K2(hyps, 0.95)
        self.assertGreaterEqual(mass, 0.95)
        self.assertTrue(committed)

    def test_read_count_model_abstains_at_weak_signal(self):
        # ratio ~1.2 is too close to 1:1 -> abstain on K=2
        hyps = abundance_factor_graph(880, 720, 1, 1)
        mass, committed = decide_K2(hyps, 0.95)
        self.assertLess(mass, 0.95)
        self.assertFalse(committed)


if __name__ == "__main__":
    unittest.main()
