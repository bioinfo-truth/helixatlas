from __future__ import annotations

import json
import unittest

import kmer_sphere_v21u_paired_fragment_scaffold as v21u


class V21UPairedFragmentScaffoldTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(v21u.RESULT.read_text())

    def test_development_schedule_and_safety_gates_pass(self) -> None:
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))
        self.assertEqual(self.payload["summary"]["two_strain_cells"], 18)
        self.assertEqual(
            self.payload["summary"]["matched_major_only_cells"], 18
        )
        self.assertFalse(self.payload["qualification_claimed"])

    def test_scaffolds_persist_and_path_growth_reduces_bridges(self) -> None:
        summary = self.payload["summary"]
        self.assertGreater(summary["positive_scaffold_count"], 0)
        self.assertGreater(summary["positive_lifted_scaffold_count"], 0)
        self.assertGreater(summary["growing_interpretation_count"], 0)
        self.assertGreater(summary["total_symbolic_bridge_resolution_gain"], 0)
        self.assertEqual(summary["maximum_scaffold_interpretation_count"], 1)

    def test_all_observable_truths_are_touched_without_no_target_call(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["positive_truth_touching_cells"], 10)
        self.assertEqual(summary["fully_observable_truth_retained"], 10)
        self.assertEqual(summary["substitution_truth_retained"], 6)
        self.assertEqual(summary["matched_major_only_truth_retained"], 0)

    def test_unique_coordinates_leave_insert_opinion_neutral(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["placement_relation_count"], 0)
        self.assertEqual(summary["truth_rank_improved_cells"], 0)
        self.assertEqual(summary["truth_rank_worsened_cells"], 0)
        self.assertEqual(summary["truth_margin_changed_cells"], 0)
        self.assertTrue(all(row["topk_state_unchanged"] for row in self.payload["rows"]))


if __name__ == "__main__":
    unittest.main()
