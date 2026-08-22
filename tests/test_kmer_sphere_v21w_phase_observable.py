from __future__ import annotations

import json
import unittest

import kmer_sphere_v21w_phase_observable as v21w


class V21WPhaseObservableResultTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(v21w.RESULT.read_text())

    def test_all_frozen_development_checks_pass(self) -> None:
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))
        self.assertFalse(self.payload["qualification_claimed"])

    def test_schedule_and_matched_marginal_evidence_are_exact(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["matched_blocks"], 96)
        self.assertEqual(summary["arm_rows"], 288)
        self.assertTrue(all(
            row["marginal_read_multiset_identical"]
            for row in self.payload["comparisons"]
        ))

    def test_phase_margin_is_molecule_normalized_and_monotonic(self) -> None:
        gains = {
            (row["phase_informative_molecules"], row["phase_margin_gain"])
            for row in self.payload["comparisons"]
        }
        self.assertEqual(gains, {(1, 1.0), (4, 4.0)})
        self.assertEqual(self.payload["summary"]["monotonic_pairs_passed"], 48)
        self.assertEqual(self.payload["summary"]["monotonic_pairs"], 48)

    def test_safety_state_and_equal_conflict_boundaries_hold(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["maximum_phase_mass_per_molecule"], 1.0)
        self.assertEqual(summary["maximum_complete_local_hypothesis_space"], 4)
        self.assertEqual(summary["maximum_priority_queue_size"], 3)
        self.assertTrue(all(
            row["best_tied_hypothesis_count"] == 2
            and row["relations_evaluated_once"]
            for row in self.payload["equal_conflict_rows"]
        ))
        self.assertTrue(all(
            row["alternate_event_count"] == 0
            for row in self.payload["rows"]
            if row["arm"] == "matched_major_only"
        ))


if __name__ == "__main__":
    unittest.main()
