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

    def test_simulate_flow_is_deterministic_and_counts_occurrences(self):
        contig = "A" * 400
        cs, cl = 100, 200
        f1 = simulate_flow(contig, cs, cl, depth=10, seed=1)
        f2 = simulate_flow(contig, cs, cl, depth=10, seed=1)
        self.assertEqual(f1, f2)
        # multiset (occurrence count): the homopolymer k-mer is counted once per
        # in-context occurrence, far above the one-per-read dedup of the old code.
        self.assertGreater(f1["A" * 20], int(10 * cl / 100))

    def test_simulate_flow_counts_close_copies(self):
        # a 25bp motif repeated twice, 25bp apart: a read can span both copies.
        # The multiset flow must count both (ratio ~2), not dedup them (~1).
        rng = np.random.default_rng(5)

        def rand(n):
            return "".join(rng.choice(list("ACGT"), n))

        motif = rand(25)
        contig = rand(120) + motif + rand(25) + motif + rand(120)
        cs, cl = 100, 200  # motif copies at 120-145 and 170-195, both in-context
        motif_kmer = motif[:20]
        ref_kmer = contig[225:245]  # in flank2, unique
        ratios = []
        for seed in range(8):
            f = simulate_flow(contig, cs, cl, depth=20, seed=seed)
            ratios.append(f[motif_kmer] / max(1, f[ref_kmer]))
        self.assertGreater(float(np.mean(ratios)), 1.5)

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
