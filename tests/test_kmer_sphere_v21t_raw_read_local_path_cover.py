from __future__ import annotations

import json
import unittest

import kmer_sphere_v21t_raw_read_local_path_cover as v21t


class V21TRawReadLocalPathCoverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(v21t.CONTRACT.read_text())
        cls.payload = json.loads(v21t.RESULT.read_text())

    def test_frozen_revealed_development_boundary_is_preserved(self) -> None:
        self.assertEqual(self.payload["contract_sha256"], v21t.sha256(v21t.CONTRACT))
        self.assertFalse(self.payload["qualification_claimed"])
        self.assertEqual(self.payload["summary"]["two_strain_cells"], 18)
        self.assertEqual(self.payload["summary"]["matched_major_only_cells"], 18)
        self.assertEqual(len(self.payload["rows"]), 36)

    def test_every_fully_observable_truth_is_retained(self) -> None:
        positive = [
            row for row in self.payload["rows"]
            if row["sample_type"] == "two_strain"
            and row["all_truth_edges_observed_in_two_strain_source"]
        ]
        self.assertEqual(len(positive), 10)
        self.assertTrue(all(
            row["truth_event_retained_in_local_topk"] for row in positive
        ))
        self.assertTrue(all(row["truth_multi_read_cover"] for row in positive))
        self.assertTrue(all(
            row["truth_construction_modes"]
            == ["multi_read_ordered_path_cover"]
            for row in positive
        ))

    def test_all_six_substitution_truths_are_retained(self) -> None:
        rows = [
            row for row in self.payload["rows"]
            if row["sample_type"] == "two_strain"
            and row["context"] == "substitution"
        ]
        self.assertEqual(len(rows), 6)
        self.assertTrue(all(
            row["truth_event_retained_in_local_topk"] for row in rows
        ))

    def test_matched_major_only_shadow_does_not_retain_frozen_truth(self) -> None:
        rows = [
            row for row in self.payload["rows"]
            if row["sample_type"] == "matched_major_only"
        ]
        self.assertEqual(len(rows), 18)
        self.assertFalse(any(
            row["truth_event_retained_in_local_topk"] for row in rows
        ))

    def test_algorithm_and_resource_gates_pass(self) -> None:
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))
        self.assertEqual(
            self.payload["decision"],
            "authorize_v21t_shadow_adapter_publication",
        )
        self.assertTrue(all(
            not row["truth_used_by_adapter"]
            and not row["biological_hard_thresholds_used"]
            and not row["global_path_combinations_materialized"]
            for row in self.payload["rows"]
        ))


if __name__ == "__main__":
    unittest.main()
