"""Threshold-free naming: support_profile + classify_tiers + panel_noise_floor."""
from __future__ import annotations

import unittest

from helixatlas_path.naming import classify_tiers, panel_noise_floor
from helixatlas_path.reference_sphere import ReferenceSphere
from helixatlas_path.sharded_reference_sphere import ShardedReferenceSphere


class TestSupportProfile(unittest.TestCase):
    def test_single_sphere_profile(self):
        sphere = ReferenceSphere(20)
        sphere.add_genome("A" * 100, "gA", 1)
        sphere.add_genome("C" * 100, "gC", 1)

        matched, profile = sphere.support_profile("A" * 50)
        self.assertEqual(matched, 31)  # 50-20+1 occurrences of A*20
        self.assertEqual(profile, {"gA": 1.0})

    def test_shared_kmer_credits_both_owners(self):
        shared = "ACGTTGCATGCTAGCTAGCT"  # 20 bp, non-palindromic
        sphere = ReferenceSphere(20)
        sphere.add_genome("G" * 100 + shared + "C" * 100, "g0", 1)
        sphere.add_genome("T" * 100 + shared + "A" * 100, "g1", 1)

        matched, profile = sphere.support_profile(shared)
        self.assertEqual(matched, 1)
        self.assertEqual(profile, {"g0": 1.0, "g1": 1.0})

    def test_sharded_matches_single(self):
        g0 = "A" * 200 + "C" * 200
        g1 = "G" * 200 + "T" * 200
        single = ReferenceSphere(20)
        single.add_genome(g0, "g0", 1)
        single.add_genome(g1, "g1", 1)

        sharded = ShardedReferenceSphere(20)
        sharded.add_shard([("g0", g0)], 1)
        sharded.add_shard([("g1", g1)], 1)

        for contig in ("A" * 50, "C" * 50, "G" * 50, "A" * 20 + "C" * 20):
            sm, sp = single.support_profile(contig)
            mm, mp = sharded.support_profile(contig)
            self.assertEqual(mm, sm)
            self.assertEqual(mp, sp)


class TestClassifyTiers(unittest.TestCase):
    def test_exact(self):
        self.assertEqual(classify_tiers(100, {"g0": 1.0}), ("exact", ["g0"]))

    def test_exact_tie(self):
        self.assertEqual(
            classify_tiers(100, {"g0": 0.96, "g1": 0.96}),
            ("exact", ["g0", "g1"]),
        )

    def test_near(self):
        self.assertEqual(classify_tiers(100, {"g0": 0.80}), ("near", ["g0"]))

    def test_unknown_low_support(self):
        self.assertEqual(classify_tiers(100, {"g0": 0.40}), ("unknown", ["g0"]))

    def test_unknown_low_matched(self):
        self.assertEqual(classify_tiers(5, {"g0": 1.0}), ("unknown", []))

    def test_unknown_empty(self):
        self.assertEqual(classify_tiers(100, {}), ("unknown", []))

    def test_candidates_top_k(self):
        profile = {"g0": 0.30, "g1": 0.25, "g2": 0.20}
        tier, cands = classify_tiers(100, profile, top_k=2)
        self.assertEqual(tier, "unknown")
        self.assertEqual(cands, ["g0", "g1"])

    def test_custom_thresholds(self):
        self.assertEqual(
            classify_tiers(100, {"g0": 0.90}, exact=0.95, near=0.85),
            ("near", ["g0"]),
        )


class TestPanelNoiseFloor(unittest.TestCase):
    def test_noise_floor_is_max_offdiag_jaccard(self):
        # g0 and g1 share a long common prefix (high Jaccard); g2 is unrelated.
        common = "ACGTTGCATGCTAGCTAGCT" * 5  # 100 bp
        sphere = ReferenceSphere(20)
        sphere.add_genome(common + "A" * 50, "g0", 1)
        sphere.add_genome(common + "C" * 50, "g1", 1)
        sphere.add_genome("G" * 150, "g2", 1)
        mat = sphere.pairwise_jaccards()
        n = len(mat)
        expected = max(mat[i][j] for i in range(n) for j in range(i + 1, n))
        self.assertEqual(panel_noise_floor(sphere), expected)
        # the max is between the two genomes that share the common prefix
        self.assertGreater(mat[0][1], mat[0][2])
        self.assertGreater(mat[0][1], mat[1][2])


if __name__ == "__main__":
    unittest.main()
