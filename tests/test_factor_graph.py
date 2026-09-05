from __future__ import annotations

import unittest

from helixatlas_path.factor_graph import (
    abundance_factor_graph,
    decide,
    decide_K,
    decide_K2,
    k2_mass,
    multinomial_factor_graph,
    simplex_grid,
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

    def test_multinomial_three_genome(self):
        grid = simplex_grid(3)
        self.assertEqual(len(grid), 13)
        hyps = multinomial_factor_graph([500, 500, 500], grid)
        self.assertAlmostEqual(sum(h.mass for h in hyps), 1.0, places=9)
        top = hyps[0]
        self.assertEqual(top.K, 3)
        for got, want in zip(top.fractions, (1 / 3, 1 / 3, 1 / 3)):
            self.assertAlmostEqual(got, want, places=6)
        K, mass, committed = decide_K(hyps, 0.95)
        self.assertEqual(K, 3)
        self.assertTrue(committed)

    def test_multinomial_two_genome_subset(self):
        grid = simplex_grid(3)
        hyps = multinomial_factor_graph([750, 750, 0], grid)
        top = hyps[0]
        self.assertEqual(top.K, 2)
        for got, want in zip(top.fractions, (0.5, 0.5, 0.0)):
            self.assertAlmostEqual(got, want, places=6)
        K, _, committed = decide_K(hyps, 0.95)
        self.assertEqual(K, 2)
        self.assertTrue(committed)


if __name__ == "__main__":
    unittest.main()
