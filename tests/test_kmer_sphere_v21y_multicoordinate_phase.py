from __future__ import annotations

import json
import unittest

import kmer_sphere_v21y_multicoordinate_phase as v21y


class V21YMulticoordinatePhaseResultTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(v21y.RESULT.read_text())

    def test_all_amended_frozen_checks_pass(self) -> None:
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))
        self.assertFalse(self.payload["qualification_claimed"])
        self.assertEqual(self.payload["summary"]["matched_blocks"], 6)
        self.assertEqual(self.payload["summary"]["arm_rows"], 48)

    def test_ambiguous_and_redundant_molecules_do_not_favor_conjunction(self) -> None:
        expected_ties = {
            "asymmetric_single": 2,
            "symmetric_single": 3,
            "redundant_same_information": 2,
        }
        for arm, count in expected_ties.items():
            rows = [row for row in self.payload["rows"] if row["arm"] == arm]
            self.assertEqual(len(rows), 6)
            self.assertTrue(all(
                row["best_tied_hypothesis_count"] == count
                and row["truth_competitor_margin"] == 0.0
                for row in rows
            ))

    def test_independent_opposite_geometry_molecules_converge(self) -> None:
        rows = [
            row for row in self.payload["rows"]
            if row["arm"] == "informative_intersection"
        ]
        self.assertTrue(all(
            row["truth_rank"] == 1
            and row["best_tied_hypothesis_count"] == 1
            and row["truth_competitor_margin"] == 2.995732273553991
            for row in rows
        ))

    def test_factor_mass_evaluation_and_unique_regressions_are_exact(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["maximum_phase_mass_per_molecule"], 1.0)
        self.assertEqual(summary["maximum_complete_local_hypothesis_space"], 16)
        self.assertEqual(summary["maximum_placement_network_assignment_count"], 4)
        self.assertTrue(all(
            row["factors_evaluated_once"]
            and row["factor_evaluation_count"] == row["factor_count"]
            and row["relations_evaluated_once"]
            for row in self.payload["rows"]
        ))
        self.assertTrue(all(
            row["unique_phase_margin_gain"] == 1.0
            and row["informative_marginal_reads_identical"]
            and row["unique_marginal_reads_identical"]
            for row in self.payload["comparisons"]
        ))
        self.assertEqual(summary["v21w_minimum_phase_margin_gain"], 1.0)
        self.assertEqual(summary["v21w_maximum_phase_margin_gain"], 4.0)
        self.assertEqual(summary["v21x_rescued_blocks"], 72)
        self.assertEqual(summary["v21x_deliberately_unrescued_blocks"], 24)


if __name__ == "__main__":
    unittest.main()
