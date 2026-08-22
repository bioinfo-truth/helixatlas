from __future__ import annotations

import json
import unittest

import kmer_sphere_v21v_scaffold_phase_merger as v21v


class V21VScaffoldPhaseMergerResultTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(v21v.RESULT.read_text())

    def test_all_development_safety_checks_pass(self) -> None:
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))
        self.assertFalse(self.payload["qualification_claimed"])

    def test_truth_and_matched_major_only_safety_are_unchanged(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["fully_observable_truth_retained"], 10)
        self.assertEqual(summary["substitution_truth_retained"], 6)
        self.assertEqual(summary["matched_major_only_truth_retained"], 0)
        self.assertEqual(summary["truth_rank_improved_cells"], 0)
        self.assertEqual(summary["truth_rank_worsened_cells"], 0)
        self.assertEqual(summary["truth_margin_changed_cells"], 0)

    def test_replay_has_no_alternate_cross_event_phase_observability(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["positive_alternate_informative_molecule_count"], 0)
        self.assertEqual(summary["positive_major_informative_molecule_count"], 8)
        self.assertEqual(summary["positive_phase_relation_count"], 8)
        self.assertEqual(summary["matched_major_only_phase_relation_count"], 8)

    def test_phase_mass_and_local_state_are_bounded(self) -> None:
        summary = self.payload["summary"]
        self.assertLessEqual(summary["maximum_phase_mass_per_molecule"], 1.0)
        self.assertLessEqual(summary["maximum_complete_local_hypothesis_space"], 256)
        self.assertTrue(all(
            row["phase_relations_evaluated_once"]
            and row["phase_relation_evaluation_count"]
            == row["phase_relation_count"]
            for row in self.payload["rows"]
        ))


if __name__ == "__main__":
    unittest.main()
