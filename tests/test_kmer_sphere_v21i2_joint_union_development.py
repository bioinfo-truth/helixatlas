from __future__ import annotations

import json
import unittest
from pathlib import Path

RESULT = Path("results/kmer_sphere_v21i2_joint_union_development.json")


class V21i2JointUnionDevelopmentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.result = json.loads(RESULT.read_text())

    def test_failed_development_result_is_retained(self) -> None:
        self.assertFalse(self.result["passed"])
        self.assertEqual(
            self.result["decision"],
            "publish_joint_union_boundary_and_retain_v21i_baseline",
        )

    def test_existential_pair_union_improved_e0_but_broadened_broken_links(
        self,
    ) -> None:
        summary = self.result["summary"]
        self.assertEqual(summary["e0_truth_observable_cells"], 22)
        self.assertEqual(summary["e0_truth_observable_gain"], 1)
        self.assertFalse(self.result["checks"]["narrow_pairing_delta_nonregression"])
        self.assertFalse(self.result["checks"]["wide_pairing_delta_nonregression"])
        self.assertGreaterEqual(summary["narrow"]["broken_recovery"], 0.5)


if __name__ == "__main__":
    unittest.main()
