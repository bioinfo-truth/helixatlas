from __future__ import annotations

import json
import unittest

import kmer_sphere_v21f6d_joint_path_equivalence as v21f6d


class V21f6dDevelopmentResultTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.result = json.loads(v21f6d.RESULT.read_text())

    def test_all_development_checks_pass(self) -> None:
        self.assertTrue(self.result["passed"])
        self.assertTrue(all(self.result["checks"].values()))

    def test_targets_retain_truth_exclude_major_and_keep_equivalence(self) -> None:
        summary = self.result["summary"]
        self.assertEqual(summary["target_truth_accepted"], 4)
        self.assertEqual(summary["target_major_accepted"], 0)
        self.assertEqual(summary["unique_identities"], 0)
        self.assertTrue(all(
            count > 1 for count in summary["target_factorized_state_counts"]
        ))

    def test_controls_and_architecture_boundary_remain_safe(self) -> None:
        summary = self.result["summary"]
        boundary = self.result["inference_boundary"]
        self.assertEqual(summary["control_uninformative"], 48)
        self.assertEqual(summary["hard_constraints"], 0)
        self.assertEqual(summary["rank_pruned_cells"], 0)
        self.assertEqual(boundary["presence_effect"], "none")
        self.assertEqual(boundary["hardening"], "none")


if __name__ == "__main__":
    unittest.main()
