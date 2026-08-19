from __future__ import annotations

import json
import unittest
from pathlib import Path


class V21J3FullDevelopmentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(
            Path("results/kmer_sphere_v21j3_full_development.json").read_text()
        )

    def test_frozen_replay_fails_only_cumulative_filter_work_gate(self) -> None:
        failed = {name for name, passed in self.payload["checks"].items() if not passed}
        self.assertEqual(failed, {"filter_state_bound"})
        self.assertFalse(self.payload["passed"])
        self.assertFalse(self.payload["reserved_heldout_opened"])

    def test_functional_and_safety_boundaries(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["cells"], 72)
        self.assertEqual(summary["rows"], 144)
        self.assertEqual(summary["e0_truth_observable_cells"], 25)
        self.assertEqual(summary["resource_unresolved_arms"], 0)
        self.assertEqual(summary["narrow"]["no_target_h1_rate"], 0.0)
        self.assertEqual(summary["wide"]["no_target_h1_rate"], 0.0)
        self.assertEqual(summary["narrow"]["chimera_h1_rate"], 0.0)
        self.assertEqual(summary["wide"]["chimera_h1_rate"], 0.0)
        self.assertEqual(summary["narrow"]["observable_correct_recovery"], 1.0)
        self.assertEqual(summary["wide"]["observable_correct_recovery"], 1.0)

    def test_pairing_margins_and_resource_shape(self) -> None:
        summary = self.payload["summary"]
        self.assertAlmostEqual(summary["narrow"]["correct_recovery"], 13 / 18)
        self.assertAlmostEqual(summary["narrow"]["broken_recovery"], 3 / 18)
        self.assertAlmostEqual(summary["narrow"]["delta"], 10 / 18)
        self.assertAlmostEqual(summary["wide"]["correct_recovery"], 12 / 18)
        self.assertAlmostEqual(summary["wide"]["broken_recovery"], 6 / 18)
        self.assertAlmostEqual(summary["wide"]["delta"], 6 / 18)
        self.assertEqual(summary["maximum_stored_state_count"], 4_879)
        self.assertEqual(summary["maximum_peak_path_frontier_states"], 1_195)
        self.assertEqual(summary["maximum_peak_requirement_frontier_maps"], 76)
        self.assertGreater(summary["maximum_visited_filter_states"], 200_000)


if __name__ == "__main__":
    unittest.main()
