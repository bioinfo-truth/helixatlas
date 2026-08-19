from __future__ import annotations

import json
import unittest
from pathlib import Path


RESULT = Path("results/kmer_sphere_v21f6e_offset_contraction.json")


class V21f6eOffsetContractionResultTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.result = json.loads(RESULT.read_text())
        cls.cases = {
            row["case_id"]: row for row in cls.result["cases"]
        }

    def test_all_frozen_checks_pass(self) -> None:
        self.assertTrue(self.result["passed"])
        self.assertTrue(all(self.result["checks"].values()))
        self.assertEqual(
            self.result["exhaustive_small_contract"][
                "membership_disagreements"
            ],
            0,
        )

    def test_overlap_contraction_tracks_sequence_periodicity(self) -> None:
        self.assertEqual(
            self.cases["aperiodic_overlap"]["joint_to_standalone_ratio"],
            0.04,
        )
        self.assertEqual(
            self.cases["period4_overlap"]["joint_to_standalone_ratio"],
            0.28,
        )
        self.assertEqual(
            self.cases["period1_overlap"]["joint_to_standalone_ratio"],
            1.0,
        )

    def test_disjoint_and_conflicting_evidence_do_not_false_collapse(self) -> None:
        self.assertEqual(
            self.cases["aperiodic_disjoint"]["joint_to_standalone_ratio"],
            1.0,
        )
        conflict = self.cases["incompatible_donor"]
        self.assertEqual(conflict["joint_to_standalone_ratio"], 2.0)
        self.assertEqual(
            set(conflict["retained_null_factor_ids"]), {"donor", "truth"}
        )
        self.assertTrue(conflict["truth_accepted"])
        self.assertTrue(conflict["donor_accepted"])

    def test_no_case_uses_rank_or_emits_false_unique(self) -> None:
        for row in self.cases.values():
            self.assertFalse(row["rank_pruning_used"])
            self.assertFalse(row["exact_sequence_emitted"])
            self.assertTrue(row["truth_accepted"])


if __name__ == "__main__":
    unittest.main()
