from __future__ import annotations

import json
import unittest

import kmer_sphere_v21z_geometry_diagnostic as diagnostic


class V21zGeometryDiagnosticTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(diagnostic.RESULT.read_text())

    def test_result_and_parent_are_immutable(self) -> None:
        self.assertEqual(
            diagnostic.frozen._file_sha256(diagnostic.RESULT),
            "d4bc5e55b346572fc37786385bc031cafb23d3a991aa4f37254eb09698ebcaa3",
        )
        self.assertEqual(
            diagnostic.frozen._file_sha256(diagnostic.FROZEN_RESULT),
            diagnostic.FROZEN_RESULT_SHA256,
        )
        self.assertTrue(self.payload["diagnostic_parent_result_unchanged"])

    def test_diagnostic_changes_only_geometry_attribution(self) -> None:
        self.assertTrue(all(self.payload["diagnostic_checks"].values()))
        self.assertEqual(
            self.payload["gate_changes"],
            {
                "all_requested_events_observable": {
                    "original": False,
                    "diagnostic": True,
                },
                "informative_opposite_geometry_converges": {
                    "original": False,
                    "diagnostic": True,
                },
            },
        )
        self.assertEqual(
            self.payload["diagnostic_failed_gates"],
            ["placement_network_bounded", "unique_coordinate_phase_gain_exact"],
        )

    def test_all_realized_inserts_are_exact(self) -> None:
        self.assertEqual(len(self.payload["geometry_rows"]), 12)
        self.assertTrue(
            all(
                row["near"] == 210 and row["far"] == 210
                for row in self.payload["geometry_rows"]
            )
        )

    def test_core_informative_mechanism_converges_everywhere(self) -> None:
        rows = [
            row
            for row in self.payload["rows"]
            if row["arm"] == "informative_intersection"
        ]
        self.assertEqual(len(rows), 12)
        self.assertTrue(
            all(
                row["truth_rank"] == 1
                and row["best_tied_hypothesis_count"] == 1
                and row["truth_competitor_margin"] > 0.0
                for row in rows
            )
        )
        self.assertFalse(any(row.get("evaluation_error") for row in rows))

    def test_remaining_unique_gain_failures_are_exactly_attributed(self) -> None:
        gains = {}
        for comparison in self.payload["comparisons"]:
            gains.setdefault(comparison["accession"], []).append(
                comparison["unique_phase_margin_gain"]
            )
        self.assertEqual(sorted(gains["GCF_050209195.1"]), [0.0, 0.0])
        self.assertEqual(
            sorted(gains["GCF_026250525.1"]),
            [1.0, 2.9916865189266257],
        )
        for accession, values in gains.items():
            if accession not in {"GCF_050209195.1", "GCF_026250525.1"}:
                self.assertTrue(all(abs(value - 1.0) <= 1e-9 for value in values))

    def test_placement_bound_survives_but_absolute_resources_stay_small(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["maximum_placement_network_assignment_count"], 9)
        self.assertLessEqual(summary["maximum_complete_local_hypothesis_space"], 16)
        self.assertLessEqual(summary["maximum_priority_queue_size"], 11)
        self.assertLess(summary["maximum_runtime_seconds_per_arm"], 0.01)
        self.assertLess(summary["peak_rss_gib"], 0.5)

    def test_decision_retains_core_mechanism_not_formal_pass(self) -> None:
        self.assertFalse(self.payload["passed"])
        self.assertEqual(
            self.payload["decision"],
            "retain_core_phase_mechanism_and_rederive_secondary_natural_repeat_contract",
        )
        self.assertFalse(self.payload["qualification_claimed"])


if __name__ == "__main__":
    unittest.main()
