from __future__ import annotations

import json
import unittest
from pathlib import Path

CONTRACT = Path("results/kmer_sphere_v21i_pair_independent_development_contract.json")
RESULT = Path("results/kmer_sphere_v21i_pair_independent_development.json")


class V21iPairIndependentDevelopmentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(CONTRACT.read_text())
        cls.result = json.loads(RESULT.read_text())

    def test_design_is_development_only_and_not_mislabeled_as_blind(self) -> None:
        visibility = self.contract["outcome_visibility"]
        self.assertTrue(visibility["one_full_development_wiring_pass_seen"])
        self.assertFalse(visibility["independent_confirmation_claimed"])
        self.assertEqual(self.contract["experimental_unit"], "source genome")
        self.assertFalse(self.result["reserved_heldout_opened"])
        self.assertIn("development_not_outcome_blind", self.result["inference_class"])

    def test_all_frozen_development_gates_pass(self) -> None:
        self.assertTrue(self.result["passed"])
        self.assertTrue(all(self.result["checks"].values()))
        self.assertEqual(self.result["row_count"], 144)
        self.assertEqual(
            self.result["decision"],
            "development_contract_passed_design_new_disjoint_requalification",
        )

    def test_pairing_contracts_one_pair_independent_e0(self) -> None:
        checks = self.result["checks"]
        self.assertTrue(checks["pair_independent_e0_hash"])
        self.assertTrue(checks["read_order_invariant"])
        self.assertTrue(checks["merged_outputs_are_subsets"])
        self.assertTrue(checks["constraints_do_not_expand_graph"])
        self.assertTrue(checks["no_paths_materialized"])
        for row in self.result["rows"]:
            self.assertTrue(row["output_is_input_subset"])
            self.assertTrue(row["graph_state_count_unchanged"])
            self.assertFalse(row["paths_materialized"])

    def test_correct_pairing_recovers_complete_observable_subset(self) -> None:
        narrow = self.result["summary"]["narrow"]
        wide = self.result["summary"]["wide"]
        self.assertEqual(narrow["observable_correct_recovery"], 1.0)
        self.assertEqual(wide["observable_correct_recovery"], 1.0)
        self.assertGreaterEqual(narrow["delta"], 0.05)
        self.assertGreaterEqual(wide["delta"], 0.05)
        self.assertGreaterEqual(
            min(row["delta"] for row in narrow["contexts"].values()), 0.0
        )
        self.assertGreaterEqual(
            min(row["delta"] for row in wide["contexts"].values()), 0.0
        )

    def test_safety_and_resources_pass_without_exact_overclaim(self) -> None:
        summary = self.result["summary"]
        self.assertEqual(summary["narrow"]["no_target_h1_rate"], 0.0)
        self.assertEqual(summary["wide"]["no_target_h1_rate"], 0.0)
        self.assertEqual(summary["narrow"]["chimera_h1_rate"], 0.0)
        self.assertEqual(summary["wide"]["chimera_h1_rate"], 0.0)
        self.assertEqual(summary["wrong_exact_calls"], 0)
        self.assertEqual(summary["resource_unresolved_arms"], 0)
        self.assertLessEqual(summary["maximum_cell_runtime_seconds"], 10.0)
        self.assertLess(summary["peak_rss_gib"], 2.0)
        self.assertTrue(
            all(not row["exact_sequence_emitted"] for row in self.result["rows"])
        )


if __name__ == "__main__":
    unittest.main()
