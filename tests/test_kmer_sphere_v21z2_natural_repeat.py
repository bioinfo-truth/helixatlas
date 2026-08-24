from __future__ import annotations

import json
import unittest

import kmer_sphere_v21z2_natural_repeat as v21z2


class V21z2NaturalRepeatOutcomeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(v21z2.RESULT.read_text())

    def test_frozen_outcome_file_is_unchanged(self) -> None:
        self.assertEqual(
            v21z2._file_sha256(v21z2.RESULT),
            "0b6accd2268a317611f80704780f0785951f917cbbe0114d5e6b82b8bafed72d",
        )

    def test_honest_negative_result_on_fresh_panel(self) -> None:
        self.assertFalse(self.payload["passed"])
        self.assertEqual(self.payload["decision"], "stop_for_algorithm_or_resource_review")
        self.assertFalse(self.payload["qualification_claimed"])
        self.assertTrue(self.payload["geometry_invariant_held"])
        self.assertEqual(
            sorted(key for key, value in self.payload["checks"].items() if not value),
            [
                "all_requested_events_observable",
                "informative_opposite_geometry_converges",
                "matched_major_only_safe",
                "unique_coordinate_phased_truth_unique",
            ],
        )

    def test_rederived_placement_bound_now_passes(self) -> None:
        self.assertTrue(self.payload["checks"]["placement_network_bounded"])
        self.assertLessEqual(
            self.payload["summary"]["maximum_placement_network_assignment_count"],
            18,
        )
        self.assertLessEqual(self.payload["summary"]["maximum_complete_local_hypothesis_space"], 32)
        self.assertLessEqual(self.payload["summary"]["maximum_priority_queue_size"], 64)
        self.assertLess(self.payload["summary"]["maximum_runtime_seconds_per_arm"], 0.01)
        self.assertLess(self.payload["summary"]["peak_rss_gib"], 0.5)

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

    def test_major_only_safety_fails_on_natural_carrier_ambiguity(self) -> None:
        alt_events = {}
        for row in self.payload["rows"]:
            if row["arm"] == "matched_major_only":
                alt_events.setdefault(row["accession"], []).append(
                    row["alternate_event_count"]
                )
        self.assertEqual(alt_events["GCF_947251945.1"], [4, 4])
        self.assertEqual(alt_events["GCF_001687625.2"], [2, 2])
        self.assertEqual(alt_events["GCF_000022565.1"], [1, 1])

    def test_observability_failures_are_wolbachia_and_planococcus(self) -> None:
        error_rows = {
            (row["accession"], row["arm"], row["technical_jitter_bp"])
            for row in self.payload["rows"]
            if row.get("evaluation_error")
        }
        self.assertEqual(
            error_rows,
            {
                ("GCF_947251945.1", "informative_intersection", 0),
                ("GCF_947251945.1", "informative_intersection", 5),
                ("GCF_947251945.1", "unlinked_intersection", 0),
                ("GCF_947251945.1", "unlinked_intersection", 5),
                ("GCF_001687625.2", "informative_intersection", 0),
                ("GCF_001687625.2", "informative_intersection", 5),
                ("GCF_001687625.2", "unlinked_intersection", 0),
                ("GCF_001687625.2", "unlinked_intersection", 5),
            },
        )

    def test_unique_resolution_fails_on_four_loci(self) -> None:
        ties = {}
        for row in self.payload["rows"]:
            if row["arm"] == "unique_coordinate_phased":
                ties.setdefault(row["accession"], []).append(
                    row["best_tied_hypothesis_count"]
                )
        for accession in ["GCF_947251945.1", "GCF_001687625.2", "GCF_000022565.1", "GCF_037482225.1"]:
            self.assertTrue(all(count >= 2 for count in ties[accession]), accession)
        self.assertEqual(ties["GCF_030295935.1"], [1, 1])
        self.assertEqual(ties["GCF_014524565.1"], [1, 1])


if __name__ == "__main__":
    unittest.main()
