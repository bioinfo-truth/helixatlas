from __future__ import annotations

import json
import unittest
from pathlib import Path


class BoundedSphereBridgeFindingsTests(unittest.TestCase):
    def test_frozen_full_replays_publish_the_resource_failure(self) -> None:
        global_bridge = json.loads(
            Path(
                "results/kmer_sphere_v21i4_bounded_bridge_development.json"
            ).read_text()
        )
        factor_bridge = json.loads(
            Path(
                "results/kmer_sphere_v21i5_factor_scoped_bridge_development.json"
            ).read_text()
        )

        for payload in (global_bridge, factor_bridge):
            self.assertFalse(payload["passed"])
            self.assertEqual(payload["summary"]["e0_truth_observable_gain"], 3)
            self.assertEqual(payload["summary"]["targeted_bridge_truth_recovery"], 3)
            self.assertEqual(payload["summary"]["artifact_truth_recovery"], 0)
            self.assertEqual(payload["summary"]["narrow"]["no_target_h1_rate"], 0)
            self.assertEqual(payload["summary"]["wide"]["no_target_h1_rate"], 0)
            self.assertFalse(payload["checks"]["no_resource_unresolved"])
            self.assertFalse(payload["checks"]["runtime"])

        self.assertLess(
            factor_bridge["summary"]["maximum_cell_runtime_seconds"],
            global_bridge["summary"]["maximum_cell_runtime_seconds"],
        )
        self.assertEqual(factor_bridge["summary"]["resource_unresolved_arms"], 6)

    def test_larger_state_budget_is_not_an_acceptable_remedy(self) -> None:
        payload = json.loads(
            Path(
                "results/kmer_sphere_v21i6_bridge_resource_envelope.json"
            ).read_text()
        )

        self.assertEqual(payload["summary"]["correct_arms_resolved"], 4)
        self.assertEqual(payload["summary"]["resource_unresolved_arms"], 2)
        self.assertFalse(payload["checks"]["all_arms_resolved"])
        self.assertFalse(payload["checks"]["maximum_runtime_at_most_10_seconds"])
        self.assertIn("do_not_expand_state_budget", payload["decision"])


if __name__ == "__main__":
    unittest.main()
