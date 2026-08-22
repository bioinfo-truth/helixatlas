from __future__ import annotations

import json
import unittest

import kmer_sphere_v21o_observed_path_cover as v21o


class V21oObservedPathCoverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(v21o.CONTRACT.read_text())
        cls.result = json.loads(v21o.RESULT.read_text())

    def test_frozen_contract_and_targeted_pass(self) -> None:
        self.assertEqual(self.result["contract_sha256"], v21o.sha256(v21o.CONTRACT))
        self.assertTrue(self.result["passed"])
        self.assertTrue(all(self.result["checks"].values()))

    def test_partial_read_cover_is_the_positive_mechanism(self) -> None:
        rows = self.result["rows"]
        self.assertEqual(len(rows), 4)
        self.assertTrue(
            all(set(row["cover_statuses"]) == {"unique_complete_cover"} for row in rows)
        )
        self.assertTrue(all(row["complete_spanning_read_count"] == 0 for row in rows))
        self.assertTrue(all(not row["abstained_factors"] for row in rows))

    def test_negative_and_multi_explanation_controls(self) -> None:
        self.assertEqual(self.result["gap_control"]["event_count"], 0)
        self.assertEqual(
            self.result["coordinate_conflict_control"]["status"],
            "multiple_complete_covers",
        )
        self.assertEqual(
            {
                row["status"]
                for row in self.result["nonlinear_boundary"]["cover_classes"]
            },
            {"nonlinear_multi_explanation"},
        )

    def test_local_cover_is_pair_independent_and_symbolic(self) -> None:
        for row in self.result["rows"]:
            self.assertTrue(row["correct_broken_local_invariant"])
            self.assertFalse(row["pair_identity_used"])
            self.assertFalse(row["paths_materialized"])
            self.assertFalse(row["rank_pruning_used"])
            self.assertEqual(row["reference_candidate_count"], 0)


if __name__ == "__main__":
    unittest.main()
