import gzip
import json
import unittest

from kmer_sphere_v6_identity_audit import file_sha256
from kmer_sphere_v16_unselected_genome import (
    CONTRACT_PATH,
    FIGURE_PATH,
    MARKER_CONTRACT_PATH,
    MARKERS_PATH,
    RESULT_PATH,
    _source_paths,
)


class V16UnselectedGenomeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.contract = json.loads(CONTRACT_PATH.read_text())
        cls.marker_contract = json.loads(MARKER_CONTRACT_PATH.read_text())
        with gzip.open(MARKERS_PATH, "rt") as handle:
            cls.markers = json.load(handle)
        cls.result = json.loads(RESULT_PATH.read_text())

    def test_contract_is_frozen_against_unseen_genomes(self):
        self.assertEqual(self.contract["status"], "frozen_before_v16_flank_markers_or_read_outcomes")
        self.assertEqual((len(self.contract["genome_panel"]), len(self.contract["libraries"])), (8, 72))
        self.assertEqual(sum(row["truth_label"] == "HDE04" for row in self.contract["genome_panel"]), 4)
        self.assertEqual(sum(row["truth_label"] is None for row in self.contract["genome_panel"]), 4)
        self.assertTrue(all(row["excluded_from_signatures"] for row in self.contract["leakage_audit"]))
        for key, path in _source_paths().items():
            self.assertEqual(self.contract["source_artifacts"][key], file_sha256(path))

    def test_training_only_markers_cover_every_fold(self):
        self.assertEqual(self.markers["contract_sha256"], file_sha256(MARKER_CONTRACT_PATH))
        self.assertEqual(len(self.markers["folds"]), 8)
        self.assertEqual(self.markers["candidate_marker_count"], 59305)
        self.assertTrue(all(row["flank_callable_anchors"] >= 73 for row in self.markers["audit"]))

    def test_all_materialized_libraries_reconcile(self):
        self.assertEqual(len(self.result["libraries"]), 72)
        self.assertEqual(self.result["resource"]["parsed_pairs"], 9_349_202)
        self.assertTrue(all(row["parsed_pairs"] == row["uniform_pairs"] for row in self.result["libraries"]))
        self.assertTrue(all(row["branch_counts_exact"] for row in self.result["libraries"]))
        self.assertTrue(self.result["summary"]["execution_complete"])
        self.assertTrue(all(row["pass"] for row in self.result["summary"]["execution_gates"].values()))

    def test_branch_and_flank_calls_are_identical(self):
        cells = {row["target_depth"]: row for row in self.result["summary"]["library_cells"]}
        expected = {0.0: (0, 0), 0.1: (6, 6), 0.25: (15, 15), 0.5: (16, 16)}
        for depth, values in expected.items():
            self.assertEqual((cells[depth]["branch_relaxed"], cells[depth]["flank_composite"]), values)
        self.assertTrue(all(row["calls"]["branch_relaxed"] == row["calls"]["flank_composite"] for row in self.result["libraries"]))

    def test_no_independent_flank_value_and_production_retained(self):
        attribution = self.result["summary"]["attribution"]
        self.assertEqual(attribution["strict_negative_calls"], {"production": 0, "branch_relaxed": 0, "flank_composite": 0})
        self.assertEqual(attribution["branch_false_calls_rejected_by_flank"], 0)
        self.assertFalse(self.result["summary"]["promotion_supported"])
        self.assertFalse(self.result["decision"]["flank_incremental_value_confirmed"])
        self.assertEqual(self.result["decision"]["retained_architecture"], "sparse_o8_t8_c050")
        self.assertTrue(FIGURE_PATH.exists())


if __name__ == "__main__":
    unittest.main()

