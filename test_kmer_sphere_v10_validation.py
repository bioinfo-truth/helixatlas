import hashlib
import json
import unittest
from pathlib import Path


class FullDepthCatalogDeltaTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(__file__).parent

    def test_catalog_was_frozen_with_an_empty_fresh_delta(self):
        catalog = json.loads((self.root / "results/kmer_sphere_v10_catalog_manifest.json").read_text())
        self.assertEqual(catalog["status"],
                         "frozen_before_catalog_delta_sequence_retrieval")
        self.assertEqual(catalog["v7_accession_count"], 292)
        self.assertEqual(catalog["current_eligible_count"], 279)
        self.assertEqual(catalog["catalog_delta_accessions"], [])
        self.assertEqual(len(catalog["no_longer_current_accessions"]), 13)
        self.assertFalse(catalog["sequence_retrieval_authorized"])

    def test_panel_locks_full_depth_and_control_units(self):
        panel = json.loads((self.root / "results/kmer_sphere_v10_panel.json").read_text())
        self.assertEqual(panel["status"], "frozen_before_v10_fastq_generation")
        self.assertEqual(panel["caller"]["candidate_id"], "sparse_o8_t8_c050")
        self.assertEqual(len(panel["libraries"]), 14)
        full = [row for row in panel["libraries"] if row["full_depth"]]
        self.assertEqual(len(full), 8)
        self.assertTrue(all(row["uniform_pairs"] > 100_000 for row in full))
        self.assertEqual(panel["catalog_stage_predeclared_status"],
                         "not_evaluable_empty_registered_delta")

    def test_completed_result_separates_full_depth_pass_from_open_world(self):
        result_path = self.root / "results/kmer_sphere_v10_validation.json"
        if not result_path.exists():
            self.skipTest("formal V10 result is absent")
        panel_path = self.root / "results/kmer_sphere_v10_panel.json"
        result = json.loads(result_path.read_text())
        self.assertEqual(result["panel_sha256"],
                         hashlib.sha256(panel_path.read_bytes()).hexdigest())
        self.assertTrue(result["full_depth_all_pass"])
        self.assertTrue(all(result["full_depth_gates"].values()))
        self.assertEqual(result["catalog_delta_count"], 0)
        self.assertEqual(result["catalog_stage_decision"],
                         "not_evaluable_empty_registered_delta")
        self.assertIsNone(result["open_world_all_pass"])
        self.assertFalse(result["advance_to_open_world_claim"])
        self.assertTrue(result["advance_to_future_nonempty_catalog_delta"])
        self.assertEqual(len(result["libraries"]), 14)
        for row in result["libraries"]:
            self.assertEqual(row["manifest_pairs"], row["parsed_pairs"])
            self.assertEqual(row["truth_calls"], row["fastq_calls"])
            self.assertTrue(row["anchor_counts_exact"])


if __name__ == "__main__":
    unittest.main()
