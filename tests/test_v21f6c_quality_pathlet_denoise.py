from __future__ import annotations

import json
import unittest

import kmer_sphere_v21f6c_quality_pathlet_denoise as v21f6c


class V21f6cDevelopmentResultTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.result = json.loads(v21f6c.RESULT.read_text())

    def test_all_frozen_checks_pass(self) -> None:
        self.assertTrue(self.result["passed"])
        self.assertTrue(all(self.result["checks"].values()))

    def test_four_targets_favor_truth_and_controls_abstain(self) -> None:
        summary = self.result["summary"]
        self.assertEqual(summary["frozen_miss_positive_margin_cells"], 4)
        self.assertGreater(summary["minimum_truth_minus_major_log_weight"], 0)
        self.assertEqual(summary["control_cells"], 48)
        self.assertEqual(summary["control_factor_cells"], 0)

    def test_boundary_is_soft_candidate_free_and_non_unique(self) -> None:
        summary = self.result["summary"]
        boundary = self.result["decision_boundary"]
        self.assertEqual(boundary["membership_effect"], "none")
        self.assertEqual(boundary["presence_call_effect"], "none in V21f6c")
        self.assertEqual(summary["hard_constraints"], 0)
        self.assertEqual(summary["unique_identities"], 0)
        self.assertEqual(summary["reference_candidate_count"], 0)


if __name__ == "__main__":
    unittest.main()
