from __future__ import annotations

import json
import unittest
from pathlib import Path


RESULT = Path("results/kmer_sphere_v21f6f_independent_factor_sets.json")


class V21f6fIndependentFactorSetResultTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.result = json.loads(RESULT.read_text())

    def test_all_frozen_checks_pass(self) -> None:
        self.assertTrue(self.result["passed"])
        self.assertTrue(all(self.result["checks"].values()))

    def test_all_matching_alternatives_retain_truth_and_contract(self) -> None:
        rows = self.result["positive"]["alternatives"]
        self.assertEqual(len(rows), 3)
        for row in rows:
            self.assertTrue(row["truth_accepted"])
            self.assertFalse(row["major_accepted"])
            self.assertTrue(row["contracted"])
            self.assertLess(row["contraction_ratio"], 0.1)
            self.assertEqual(len(row["source_ids"]), 4)
            self.assertEqual(row["unique_source_count"], 4)

    def test_reuse_disjoint_and_resource_controls_abstain(self) -> None:
        controls = self.result["controls"]
        self.assertEqual(
            controls["molecule_reuse_triangle"]["factor_set_count"], 0
        )
        self.assertEqual(
            controls["disjoint_intervals"]["maximal_factor_sets"], 0
        )
        self.assertEqual(
            controls["resource_overflow"]["status"],
            "resource_bound_exceeded",
        )

    def test_no_unique_rank_reference_or_hardening(self) -> None:
        for row in self.result["positive"]["alternatives"]:
            self.assertFalse(row["exact_sequence_emitted"])
            self.assertFalse(row["rank_pruning_used"])
            self.assertFalse(row["membership_changed"])
            self.assertEqual(row["reference_candidate_count"], 0)
        self.assertEqual(self.result["boundaries"]["hardening"], "none")
        self.assertEqual(self.result["boundaries"]["presence_call"], "none")


if __name__ == "__main__":
    unittest.main()
