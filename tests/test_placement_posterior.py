from __future__ import annotations

import unittest

import numpy as np

from helixatlas_path.placement_posterior import (
    decide_placement,
    fragment_placement_posterior,
    local_multiplicity,
    placement_posterior,
    quality_log_likelihood,
    soft_placement_posterior,
)


def _synthetic_major(seed: int = 7) -> tuple[str, int, int]:
    rng = np.random.default_rng(seed)
    bases = "ACGT"

    def rand(n: int) -> str:
        return "".join(rng.choice(list(bases), n))

    repeat = rand(150)
    major = rand(100) + repeat + rand(80) + repeat + rand(100)
    copy2_end = 100 + 150 + 80 + 150  # 480
    return major, copy2_end, 150


class PlacementPosteriorTests(unittest.TestCase):
    def test_unique_read_commits_to_single_offset(self):
        major, _, _ = _synthetic_major()
        local_mu = local_multiplicity(major, k=20)
        read = major[480:580]  # unique flank
        offsets, masses = placement_posterior(read, major, local_mu, k=20)
        self.assertEqual(offsets, [480])
        self.assertEqual(masses, [1.0])
        dec = decide_placement(offsets, masses)
        self.assertEqual(dec.committed_offset, 480)
        self.assertTrue(dec.commit_bayes)
        self.assertTrue(dec.commit_mass)

    def test_repeat_read_abstains(self):
        major, copy2_end, repeat = _synthetic_major()
        local_mu = local_multiplicity(major, k=20)
        read = major[100:200]  # inside copy1; same 100 bp exist in copy2
        offsets, masses = placement_posterior(read, major, local_mu, k=20)
        self.assertEqual(offsets, [])
        dec = decide_placement(offsets, masses)
        self.assertIsNone(dec.committed_offset)
        self.assertFalse(dec.commit_bayes)

    def test_fragment_r1_in_copy_r2_in_flank_commits_to_correct_copy(self):
        major, copy2_end, repeat = _synthetic_major()
        local_mu = local_multiplicity(major, k=20)
        r1 = major[copy2_end - 110 : copy2_end - 10]  # in copy2
        r2 = major[copy2_end : copy2_end + 100]  # in unique flank
        offsets, masses = fragment_placement_posterior(r1, r2, 110, major, local_mu, k=20)
        self.assertEqual(offsets, [copy2_end - 110])
        dec = decide_placement(offsets, masses)
        self.assertEqual(dec.committed_offset, copy2_end - 110)
        self.assertGreaterEqual(dec.bayes_factor, 20.0)

    def test_bayes_and_mass_agree_on_decisive(self):
        major, _, _ = _synthetic_major()
        local_mu = local_multiplicity(major, k=20)
        offsets, masses = placement_posterior(major[480:580], major, local_mu, k=20)
        dec = decide_placement(offsets, masses)
        self.assertEqual(dec.commit_bayes, dec.commit_mass)

    def test_quality_log_likelihood_prefers_match(self):
        major = "A" * 100
        self.assertGreater(
            quality_log_likelihood("A" * 100, major, 0, 20),
            quality_log_likelihood("C" * 100, major, 0, 20),
        )

    def test_soft_posterior_places_unique_read(self):
        rng = np.random.default_rng(3)
        major = "".join(rng.choice(list("ACGT"), 500))
        read = major[200:300]
        offsets, masses = soft_placement_posterior(read, major, 40)
        self.assertEqual(offsets[0], 200)
        self.assertGreater(masses[0], 0.99)


if __name__ == "__main__":
    unittest.main()
