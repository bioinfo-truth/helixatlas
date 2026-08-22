from __future__ import annotations

import json
import unittest

import kmer_sphere_v21x_misranking_rescue as v21x


class V21XMisrankingRescueResultTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(v21x.RESULT.read_text())

    def test_all_frozen_checks_pass(self) -> None:
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))
        self.assertFalse(self.payload["qualification_claimed"])

    def test_wrong_combination_is_first_without_phase(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["matched_blocks"], 96)
        self.assertEqual(summary["unlinked_misranked_blocks"], 96)
        self.assertTrue(all(
            row["unlinked_truth_rank"] == 2
            and row["marginal_read_multiset_identical"]
            for row in self.payload["comparisons"]
        ))

    def test_prespecified_rescue_boundary_is_exact(self) -> None:
        self.assertEqual(self.payload["summary"]["rescued_blocks"], 72)
        self.assertEqual(
            self.payload["summary"]["deliberately_unrescued_blocks"], 24
        )
        self.assertEqual(
            self.payload["summary"]["maximum_expected_margin_error"], 0.0
        )
        for row in self.payload["comparisons"]:
            expected = not (
                row["true_phase_molecules"] == 4
                and row["decoy_excess_reads"] == 2
            )
            self.assertEqual(row["observed_rescue"], expected)
            self.assertAlmostEqual(
                row["phase_margin_gain"], row["true_phase_molecules"]
            )

    def test_safety_and_local_state_hold(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["maximum_phase_mass_per_molecule"], 1.0)
        self.assertEqual(summary["maximum_complete_local_hypothesis_space"], 6)
        self.assertEqual(summary["maximum_priority_queue_size"], 4)
        self.assertTrue(all(
            row["alternate_event_count"] == 0
            for row in self.payload["rows"]
            if row["arm"] == "matched_major_only"
        ))
        self.assertTrue(all(
            row["best_tied_hypothesis_count"] == 2
            for row in self.payload["equal_conflict_rows"]
        ))


if __name__ == "__main__":
    unittest.main()
