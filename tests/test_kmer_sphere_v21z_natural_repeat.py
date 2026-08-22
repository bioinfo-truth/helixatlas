from __future__ import annotations

import json
import unittest

import kmer_sphere_v21z_natural_repeat as v21z


class V21zNaturalRepeatOutcomeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(v21z.RESULT.read_text())

    def test_frozen_outcome_file_is_unchanged(self) -> None:
        self.assertEqual(
            v21z._file_sha256(v21z.RESULT),
            "0bde0281dc6127819f426fdb67ab8e179017963072af080e0216f7d5dbbdd2c9",
        )

    def test_audit_publishes_honest_failed_gates(self) -> None:
        self.assertFalse(self.payload["passed"])
        self.assertEqual(self.payload["decision"], "stop_for_algorithm_or_resource_review")
        self.assertFalse(self.payload["qualification_claimed"])
        self.assertEqual(self.payload["status"], "revealed_development_natural_repeat_audit_complete")
        self.assertEqual(len(self.payload["checks"]), 26)

    def test_schedule_and_scale_are_exact(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["matched_blocks"], 6)
        self.assertEqual(summary["arm_rows"], 48)
        self.assertEqual(summary["evaluated_rows"], 96)
        self.assertEqual(summary["technical_jitter_layouts"], [0, 5])
        self.assertLessEqual(
            summary["maximum_phase_mass_per_molecule"],
            1.000000000001,
        )
        self.assertLessEqual(
            summary["maximum_complete_local_hypothesis_space"], 32
        )
        self.assertLessEqual(summary["maximum_priority_queue_size"], 64)
        self.assertLessEqual(summary["peak_rss_gib"], 2.0)

    def test_exactly_four_frozen_gates_fail(self) -> None:
        failing = {key for key, value in self.payload["checks"].items() if not value}
        self.assertEqual(
            failing,
            {
                "all_requested_events_observable",
                "informative_opposite_geometry_converges",
                "placement_network_bounded",
                "unique_coordinate_phase_gain_exact",
            },
        )

    def test_regressions_remain_exact(self) -> None:
        summary = self.payload["summary"]
        self.assertTrue(self.payload["checks"]["v21w_exact_regression"])
        self.assertTrue(self.payload["checks"]["v21x_exact_regression"])
        self.assertTrue(self.payload["checks"]["v21y_exact_regression"])
        self.assertEqual(summary["v21w_minimum_phase_margin_gain"], 1.0)
        self.assertEqual(summary["v21w_maximum_phase_margin_gain"], 4.0)
        self.assertEqual(summary["v21x_rescued_blocks"], 72)
        self.assertEqual(summary["v21x_deliberately_unrescued_blocks"], 24)
        self.assertTrue(summary["v21y_passed"])

    def test_observability_failure_loci_are_recorded(self) -> None:
        error_rows = [
            row for row in self.payload["rows"] if row.get("evaluation_error")
        ]
        failed = {
            (row["accession"], row["arm"], row["technical_jitter_bp"])
            for row in error_rows
        }
        self.assertEqual(
            failed,
            {
                ("GCF_050209195.1", "informative_intersection", 0),
                ("GCF_050209195.1", "informative_intersection", 5),
                ("GCF_050209195.1", "unlinked_intersection", 0),
                ("GCF_050209195.1", "unlinked_intersection", 5),
                ("GCF_028021195.1", "informative_intersection", 0),
                ("GCF_028021195.1", "unlinked_intersection", 0),
            },
        )

    def test_convergence_failure_and_resource_bound_are_recorded(self) -> None:
        informative = [
            row for row in self.payload["rows"]
            if row["arm"] == "informative_intersection"
        ]
        chondrinema = [
            row for row in informative if row["accession"] == "GCF_026250525.1"
        ]
        self.assertTrue(all(row["truth_rank"] == 2 for row in chondrinema))
        self.assertTrue(
            all(row["best_tied_hypothesis_count"] == 3 for row in chondrinema)
        )
        self.assertTrue(
            all(row["truth_competitor_margin"] == 0.0 for row in chondrinema)
        )
        streptomyces = [
            row["maximum_placement_network_assignment_count"]
            for row in self.payload["rows"]
            if row["accession"] == "GCF_003330865.1"
        ]
        self.assertGreater(max(streptomyces), 4)
        self.assertEqual(
            self.payload["summary"]["maximum_placement_network_assignment_count"],
            max(streptomyces),
        )

    def test_robust_loci_pass_the_informative_gate(self) -> None:
        informative = [
            row for row in self.payload["rows"]
            if row["arm"] == "informative_intersection"
        ]
        robust = {
            row["accession"] for row in informative
            if row["truth_rank"] == 1 and row["best_tied_hypothesis_count"] == 1
        }
        self.assertEqual(
            robust,
            {"GCF_049674955.1", "GCF_023983615.1", "GCF_003330865.1", "GCF_028021195.1"},
        )


if __name__ == "__main__":
    unittest.main()
