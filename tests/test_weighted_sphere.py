from __future__ import annotations

import unittest

import numpy as np

from helixatlas_path.weighted_sphere import WeightedSphere, major_paths, unique_path, unitigs


def _tandem_genome(seed: int = 7) -> tuple[str, str]:
    rng = np.random.default_rng(seed)
    bases = "ACGT"

    def rand(n):
        return "".join(rng.choice(list(bases), n))

    x = rand(150)
    return rand(100) + x + x + rand(100), x


class WeightedSphereTests(unittest.TestCase):
    def test_loop_weight_is_copy_number(self):
        genome, x = _tandem_genome()
        g = WeightedSphere(k=20)
        g.add_walk([genome[i : i + 20] for i in range(len(genome) - 19)])
        x_kmer = x[50:70]
        self.assertEqual(g.loop_weight(x_kmer), 2)  # X appears twice

    def test_paired_link_adds_long_edge(self):
        g = WeightedSphere(k=20)
        g.add_paired_link("ACGT" * 5, "TGCA" * 5)
        self.assertIn("TGCA" * 5, g.long["ACGT" * 5])
        self.assertEqual(g.long_edge_count(), 1)

    def test_unique_path_commits_and_ambiguous_abstains(self):
        g = WeightedSphere(k=20)
        # a -> b -> c : unique path
        g.short["a"].add("b")
        g.short["b"].add("c")
        path, count = unique_path(g, "a", "c")
        self.assertEqual(path, ["a", "b", "c"])
        self.assertEqual(count, 1)
        # a -> b -> c and a -> d -> c : ambiguous
        g.short["a"].add("d")
        g.short["d"].add("c")
        path2, count2 = unique_path(g, "a", "c")
        self.assertIsNone(path2)
        self.assertEqual(count2, 2)


class UnitigTests(unittest.TestCase):
    def test_linear_path_is_one_unitig(self):
        g = WeightedSphere(k=4)
        g.add_walk(["AAAA", "AAAC", "AACC"])
        self.assertEqual(unitigs(g), ["AAAACC"])

    def test_branch_splits_into_two_unitigs(self):
        g = WeightedSphere(k=4)
        g.add_walk(["AAAA", "AAAC", "AACC"])  # branch 1
        g.add_walk(["AAAA", "AAAG", "AAGG"])  # branch 2
        self.assertEqual(sorted(unitigs(g)), ["AAAACC", "AAAAGG"])

    def test_min_support_filters_singleton(self):
        g = WeightedSphere(k=4)
        g.add_walk(["AAAA", "AAAC", "AACC"])
        g.add_walk(["AAAA", "AAAC", "AACC"])  # support 2
        g.add_walk(["TTTT"])  # singleton, should be dropped
        self.assertEqual(unitigs(g, min_support=2), ["AAAACC"])


class MajorPathTests(unittest.TestCase):
    def test_follows_heavier_branch(self):
        g = WeightedSphere(k=4)
        g.add_walk(["AAAA", "AAAC", "AACC", "ACCC"])
        g.add_walk(["AAAA", "AAAC", "AACC", "ACCC"])  # major branch (weight 2)
        g.add_walk(["AAAA", "AAAG", "AAGG", "AGGG"])  # minor branch (weight 1)
        contigs = major_paths(g, min_support=1, min_len=0)
        # major walk AAAA->AAAC->AACC->ACCC decodes to "AAAACCC"
        self.assertIn("AAAACCC", contigs)

    def test_linear_path_single_contig(self):
        g = WeightedSphere(k=4)
        g.add_walk(["AAAA", "AAAC", "AACC", "ACCC"])
        contigs = major_paths(g, min_support=1, min_len=0)
        self.assertEqual(contigs, ["AAAACCC"])


if __name__ == "__main__":
    unittest.main()
