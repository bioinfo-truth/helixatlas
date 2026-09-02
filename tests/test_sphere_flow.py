from __future__ import annotations

import unittest
from collections import Counter

import numpy as np

from helixatlas_path.sphere_flow import (
    genome_multiplicity,
    infer_copy_number,
    interior_unique_kmers,
    local_multiplicity,
    round_unambiguous,
    simulate_flow,
)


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


class FlowHelpersTests(unittest.TestCase):
    def test_local_multiplicity_counts_occurrences(self):
        # "ACGT" occurs twice in "ACGTACGT" (k=4).
        self.assertEqual(local_multiplicity("ACGTACGT", k=4)["ACGT"], 2)
        self.assertEqual(local_multiplicity("ACGTACGT", k=4)["CGTA"], 1)

    def test_genome_multiplicity_caps(self):
        contig = "AAAAA"
        counts = genome_multiplicity([contig], k=2, cap=3)
        self.assertEqual(counts["AA"], 3)

    def test_simulate_flow_is_deterministic_and_collapses(self):
        contig = "A" * 400  # one distinct 20-mer, collapsed traversal
        cs, cl = 100, 200
        f1 = simulate_flow(contig, cs, cl, depth=10, seed=1)
        f2 = simulate_flow(contig, cs, cl, depth=10, seed=1)
        self.assertEqual(f1, f2)
        # every read contains the single distinct k-mer, so flow == n_reads
        self.assertEqual(f1["A" * 20], int(10 * cl / 100))

    def test_interior_unique_kmers_excludes_genome_wide_repeat(self):
        shared = "A" * 20
        context = "G" * 30 + shared
        other = "C" * 30 + shared  # "A"*20 occurs in a second contig -> genome mu=2
        local_mu = local_multiplicity(context, k=20)
        genome_mu = genome_multiplicity([context, other], k=20)
        uniq = interior_unique_kmers(context, local_mu, genome_mu, k=20)
        self.assertNotIn(shared, uniq)  # genome-wide repeat excluded
        self.assertIn("G" * 19 + "A", uniq)  # locally+genome unique, included


class InferCopyNumberTests(unittest.TestCase):
    @staticmethod
    def _dup_contig(seed: int = 7) -> tuple[list[str], int, int, int]:
        rng = np.random.default_rng(seed)
        bases = "ACGT"

        def rand(n: int) -> str:
            return "".join(rng.choice(list(bases), n))

        motif = rand(60)
        left, mid, right = rand(120), rand(80), rand(120)
        contig = left + motif + mid + motif + right
        cs = len(left) - 20
        cl = 20 + len(motif) + len(mid) + len(motif) + 20
        return [contig], 0, cs, cl

    def test_recovers_duplicate_motif_copy_number_2(self):
        contigs, ci, cs, cl = self._dup_contig()
        results = infer_copy_number(
            contigs, ci, cs, cl, depth=20, seeds=list(range(8))
        )
        twos = [r for r in results if r.local_multiplicity == 2]
        self.assertTrue(twos, "no multiplicity-2 segment found")
        for seg in twos:
            self.assertEqual(seg.m_hat, 2)
            self.assertTrue(seg.committed)


if __name__ == "__main__":
    unittest.main()
