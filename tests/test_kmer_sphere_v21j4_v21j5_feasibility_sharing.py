from __future__ import annotations

import json
import unittest
from pathlib import Path


class V21J4V21J5FeasibilitySharingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.v21j3 = json.loads(
            Path("results/kmer_sphere_v21j3_full_development.json").read_text()
        )
        cls.v21j4 = json.loads(
            Path("results/kmer_sphere_v21j4_feasibility_cache_development.json").read_text()
        )
        cls.v21j5 = json.loads(
            Path("results/kmer_sphere_v21j5_suffix_oracle_development.json").read_text()
        )

    def test_v21j4_preserves_decisions_but_fails_only_work_gate(self) -> None:
        failed = {
            name for name, passed in self.v21j4["checks"].items() if not passed
        }
        self.assertEqual(failed, {"filter_state_bound"})
        self.assertTrue(self.v21j4["checks"]["decision_equivalence"])
        self.assertTrue(self.v21j4["checks"]["functional_summary_equivalence"])
        self.assertGreater(
            self.v21j4["summary"]["maximum_visited_filter_states"], 200_000
        )

    def test_v21j5_passes_exact_equivalence_and_resource_gates(self) -> None:
        self.assertTrue(self.v21j5["passed"])
        self.assertTrue(all(self.v21j5["checks"].values()))
        self.assertTrue(self.v21j5["checks"]["decision_equivalence"])
        self.assertTrue(self.v21j5["checks"]["functional_summary_equivalence"])
        self.assertFalse(self.v21j5["reserved_heldout_opened"])
        self.assertLessEqual(
            self.v21j5["summary"]["maximum_visited_filter_states"], 200_000
        )

    def test_suffix_sharing_reduces_unique_filter_work(self) -> None:
        j3 = self.v21j3["summary"]["maximum_visited_filter_states"]
        j4 = self.v21j4["summary"]["maximum_visited_filter_states"]
        j5 = self.v21j5["summary"]["maximum_visited_filter_states"]
        self.assertEqual(j3, 406_157)
        self.assertEqual(j4, 273_030)
        self.assertEqual(j5, 50_986)
        self.assertGreater(self.v21j5["summary"]["total_suffix_cache_hits"], 0)
        self.assertLess(j5, j4)
        self.assertLess(j4, j3)

    def test_functional_outputs_remain_identical(self) -> None:
        fields = (
            "e0_truth_observable_cells",
            "narrow",
            "wide",
            "resource_unresolved_arms",
            "wrong_exact_calls",
            "reference_candidate_count",
        )
        for field in fields:
            with self.subTest(field=field):
                self.assertEqual(
                    self.v21j5["summary"][field], self.v21j3["summary"][field]
                )


if __name__ == "__main__":
    unittest.main()
