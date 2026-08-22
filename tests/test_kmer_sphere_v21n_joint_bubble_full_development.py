from __future__ import annotations

import json
import unittest
from pathlib import Path


class V21NJointBubbleFullDevelopmentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(
            Path("results/kmer_sphere_v21n_joint_bubble_full_development.json").read_text()
        )

    def test_frozen_algorithm_failure_is_preserved(self) -> None:
        self.assertFalse(self.payload["passed"])
        failed = {key for key, value in self.payload["checks"].items() if not value}
        self.assertEqual(
            failed,
            {
                "baseline_recovery_nonregression",
                "narrow_correct_recovery_nonregression",
                "narrow_pairing_delta_nonregression",
                "no_resource_unresolved",
                "wide_correct_recovery_nonregression",
                "wide_pairing_delta_nonregression",
                "zero_compatible_factor_extraction_abstentions",
            },
        )
        self.assertEqual(
            self.payload["decision"],
            "stop_automatic_issue_chain_and_discuss_anomaly",
        )

    def test_path_stack_and_safety_are_unchanged(self) -> None:
        checks = self.payload["checks"]
        self.assertTrue(checks["path_decision_equivalence"])
        self.assertTrue(checks["path_state_unchanged"])
        self.assertTrue(checks["no_target_safety"])
        self.assertTrue(checks["chimera_safety"])
        self.assertTrue(checks["no_paths_materialized"])
        self.assertTrue(checks["correct_broken_local_semantics_equal"])

    def test_failure_is_local_extraction_not_state_explosion(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["compatible_factor_extraction_abstentions"], 30)
        self.assertEqual(len(summary["lost_baseline_recovered_arm_ids"]), 18)
        self.assertEqual(summary["maximum_events_per_arm"], 3)
        self.assertEqual(summary["maximum_relations_per_arm"], 2)
        self.assertEqual(summary["maximum_observation_states_per_arm"], 24)
        self.assertLess(summary["maximum_cell_runtime_seconds"], 10)
        self.assertLess(summary["peak_rss_gib"], 2)

    def test_recovery_regression_is_reported_exactly(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(len(summary["recovered_arm_ids"]), 16)
        self.assertAlmostEqual(summary["narrow"]["correct_recovery"], 1 / 6)
        self.assertAlmostEqual(summary["wide"]["correct_recovery"], 7 / 18)
        self.assertEqual(summary["narrow"]["no_target_h1_rate"], 0)
        self.assertEqual(summary["wide"]["no_target_h1_rate"], 0)


if __name__ == "__main__":
    unittest.main()
