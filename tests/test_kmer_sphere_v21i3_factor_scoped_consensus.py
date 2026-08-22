from __future__ import annotations

import json
import unittest
from pathlib import Path

CONTRACT = Path("results/kmer_sphere_v21i3_factor_scoped_consensus_contract.json")
RESULT = Path("results/kmer_sphere_v21i3_factor_scoped_consensus_development.json")


class V21i3FactorScopedConsensusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(CONTRACT.read_text())
        cls.result = json.loads(RESULT.read_text())

    def test_full_frozen_development_contract_passes(self) -> None:
        self.assertTrue(self.result["passed"])
        self.assertTrue(all(self.result["checks"].values()))
        self.assertEqual(self.result["row_count"], 144)
        self.assertEqual(
            self.result["decision"],
            "factor_scoped_consensus_passed_design_disjoint_qualification",
        )

    def test_joint_union_improves_e0_without_pairing_margin_regression(self) -> None:
        summary = self.result["summary"]
        self.assertEqual(summary["e0_truth_observable_cells"], 22)
        self.assertEqual(summary["e0_truth_observable_gain"], 1)
        self.assertGreaterEqual(summary["narrow"]["delta"], 0.5555555555555555)
        self.assertGreaterEqual(summary["wide"]["delta"], 0.33333333333333326)
        self.assertEqual(summary["narrow"]["observable_correct_recovery"], 1.0)
        self.assertEqual(summary["wide"]["observable_correct_recovery"], 1.0)

    def test_union_is_compact_safe_and_candidate_free(self) -> None:
        summary = self.result["summary"]
        self.assertLessEqual(summary["maximum_e0_alternatives"], 3)
        self.assertLessEqual(summary["maximum_paired_output_alternatives"], 3)
        self.assertEqual(summary["resource_unresolved_arms"], 0)
        self.assertEqual(summary["reference_candidate_count"], 0)
        self.assertEqual(summary["rank_pruning"], 0)
        self.assertEqual(summary["narrow"]["no_target_h1_rate"], 0.0)
        self.assertEqual(summary["wide"]["no_target_h1_rate"], 0.0)
        self.assertTrue(
            all(not row["paths_materialized"] for row in self.result["rows"])
        )

    def test_design_is_explicitly_development_only(self) -> None:
        visibility = self.contract["outcome_visibility"]
        self.assertTrue(visibility["v21i_and_v21i2_full_development_outcomes_seen"])
        self.assertEqual(visibility["mechanism_rule_iterations_seen"], 3)
        self.assertFalse(visibility["independent_confirmation_claimed"])
        self.assertFalse(self.result["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
