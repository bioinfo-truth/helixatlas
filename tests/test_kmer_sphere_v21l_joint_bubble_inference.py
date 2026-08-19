from __future__ import annotations

import json
import unittest
from pathlib import Path


class V21LJointBubbleInferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(
            Path("results/kmer_sphere_v21l_joint_bubble_inference_contract.json").read_text()
        )
        cls.payload = json.loads(
            Path("results/kmer_sphere_v21l_joint_bubble_inference.json").read_text()
        )
        cls.rows = {row["case_id"]: row for row in cls.payload["rows"]}

    def test_frozen_targeted_mechanism_panel_passes(self) -> None:
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))
        self.assertEqual(len(self.contract["case_ids"]), 7)

    def test_matched_single_bubbles_preserve_identifiability_boundary(self) -> None:
        for case_id in (
            "v21k_klebsiella_single_error",
            "v21k_salmonella_single_error",
            "matched_true_single_snp",
        ):
            with self.subTest(case_id=case_id):
                row = self.rows[case_id]
                self.assertEqual(set(row["event_opinions"].values()), {"unresolved"})
                self.assertEqual(row["presence_supported_relation_ids"], [])

    def test_only_explicitly_linked_bubbles_converge(self) -> None:
        self.assertEqual(
            self.rows["three_molecule_linked_bubbles"][
                "presence_supported_relation_ids"
            ],
            ["local:path"],
        )
        self.assertEqual(
            self.rows["two_distant_pair_linked_bubbles"][
                "presence_supported_relation_ids"
            ],
            ["paired:path"],
        )
        self.assertEqual(
            self.rows["three_unlinked_bubbles"]["presence_supported_relation_ids"],
            [],
        )

    def test_quality_can_resolve_a_clear_error(self) -> None:
        row = self.rows["low_quality_single_error"]
        self.assertEqual(row["event_opinions"], {"lowq:single": "error"})
        self.assertLess(row["standalone_scores"]["lowq:single"], -5)


if __name__ == "__main__":
    unittest.main()
