from __future__ import annotations

import json
import unittest
from pathlib import Path


class V21MRealE0BubbleExtractionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(
            Path("results/kmer_sphere_v21m_real_e0_bubble_extraction.json").read_text()
        )
        cls.rows = {row["case"]: row for row in cls.payload["rows"]}

    def test_frozen_audit_failure_is_preserved_exactly(self) -> None:
        self.assertFalse(self.payload["passed"])
        failed = {key for key, value in self.payload["checks"].items() if not value}
        self.assertEqual(failed, {"exact_false_source_provenance", "rss"})
        self.assertEqual(
            self.payload["decision"],
            "stop_automatic_issue_chain_and_discuss_anomaly",
        )

    def test_false_bubbles_are_one_event_and_do_not_emit_presence(self) -> None:
        expected = {
            "klebsiella_false": [[349, 21, 1, 2, 7, [27, 27]]],
            "salmonella_false": [[380, 21, 1, 2, 6, [27, 27]]],
        }
        for case, event_rows in expected.items():
            with self.subTest(case=case):
                row = self.rows[case]
                self.assertEqual(row["event_rows"], event_rows)
                self.assertEqual(set(row["joint_event_opinions"].values()), {"unresolved"})
                self.assertEqual(row["presence_supported_relation_ids"], [])

    def test_positive_component_and_semantic_controls_pass(self) -> None:
        row = self.rows["staphylococcus_positive_component"]
        self.assertEqual(len(row["event_rows"]), 3)
        self.assertEqual(row["local_relation_count"], 2)
        self.assertTrue(row["component_connected"])
        self.assertTrue(all(row["truth_factor_edge_subset_flags"]))
        self.assertEqual(row["broken_local_relation_count"], 0)
        self.assertTrue(row["input_order_invariant"])
        self.assertTrue(row["pair_label_invariant"])
        self.assertTrue(row["exact_duplicate_invariant"])

    def test_anomalies_are_audit_representation_defects(self) -> None:
        labels = self.rows["klebsiella_false"]["supporting_source_labels"]
        self.assertEqual(set(labels), {"major:9/R2", "major:15/R2"})
        corrected_rss = [row["peak_rss_gib"] / 1024 for row in self.payload["rows"]]
        self.assertLess(max(corrected_rss), 1.0)


if __name__ == "__main__":
    unittest.main()
