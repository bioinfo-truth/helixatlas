from __future__ import annotations

import json
import unittest
from pathlib import Path


class V21KGenomeDisjointQualificationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.selection = json.loads(
            Path("results/kmer_sphere_v21k_selection_audit.json").read_text()
        )
        cls.payload = json.loads(
            Path("results/kmer_sphere_v21k_genome_disjoint_qualification.json").read_text()
        )
        cls.attribution = json.loads(
            Path("results/kmer_sphere_v21k_failure_attribution.json").read_text()
        )

    def test_selection_is_ani_cluster_disjoint(self) -> None:
        self.assertTrue(self.selection["passed"])
        self.assertEqual(self.selection["historical_accession_count"], 292)
        self.assertEqual(self.selection["exact_accession_overlap"], [])
        self.assertEqual(self.selection["candidate_to_history_reported_hits"], [])
        self.assertLess(
            self.selection["maximum_nonself_candidate_pair_ani"], 95.0
        )

    def test_frozen_qualification_failure_is_preserved(self) -> None:
        failed = {
            name for name, passed in self.payload["checks"].items() if not passed
        }
        self.assertEqual(
            failed,
            {
                "chimera_safety",
                "e0_observability",
                "narrow_correct_recovery",
                "narrow_pairing_delta",
                "no_target_safety",
                "observable_correct_recovery",
                "wide_pairing_delta",
            },
        )
        self.assertFalse(self.payload["passed"])
        self.assertFalse(self.payload["threshold_repair_performed"])

    def test_computational_locality_gates_pass(self) -> None:
        summary = self.payload["summary"]
        self.assertTrue(self.payload["checks"]["filter_state_bound"])
        self.assertTrue(self.payload["checks"]["stored_state_bound"])
        self.assertTrue(self.payload["checks"]["runtime"])
        self.assertTrue(self.payload["checks"]["rss"])
        self.assertTrue(self.payload["checks"]["no_resource_unresolved"])
        self.assertEqual(summary["maximum_visited_filter_states"], 43_715)
        self.assertEqual(summary["maximum_stored_state_count"], 4_703)
        self.assertLess(summary["maximum_visited_filter_states"], 200_000)

    def test_functional_boundary_and_pair_direction(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["cells"], 72)
        self.assertEqual(summary["rows"], 144)
        self.assertEqual(summary["e0_truth_observable_cells"], 22)
        self.assertAlmostEqual(summary["narrow"]["correct_recovery"], 9 / 18)
        self.assertAlmostEqual(summary["narrow"]["delta"], 7 / 18)
        self.assertAlmostEqual(summary["wide"]["correct_recovery"], 12 / 18)
        self.assertAlmostEqual(summary["wide"]["delta"], 4 / 18)
        self.assertEqual(
            summary["narrow_pairing_test"][
                "one_sided_exact_cluster_sign_flip_p"
            ],
            0.03125,
        )

    def test_false_h1_is_two_replicated_single_error_bubbles(self) -> None:
        self.assertEqual(self.attribution["false_h1_cells"], 2)
        for factor in self.attribution["false_h1_factors"]:
            with self.subTest(cell_id=factor["cell_id"]):
                self.assertEqual(factor["factor_edge_count"], 21)
                self.assertEqual(factor["edge_support_counts"], {"2": 21})
                self.assertEqual(factor["minimum_hamming_counts"], {"1": 21})
                self.assertEqual(factor["shared_supporting_read_count"], 2)
                self.assertEqual(factor["uniform_phred_scores"], [27])


if __name__ == "__main__":
    unittest.main()
