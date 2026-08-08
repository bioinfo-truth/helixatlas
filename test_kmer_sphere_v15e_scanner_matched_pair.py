import gzip
import json
import unittest

from kmer_sphere_v6_identity_audit import file_sha256
from kmer_sphere_v15d_materialized_pair_challenge import _read_multiset_sha256
from kmer_sphere_v15e_scanner_matched_pair import (
    CONTRACT_PATH,
    FIGURE_PATH,
    INVENTORY_PATH,
    PANEL_PATH,
    RESULT_PATH,
    _source_hashes,
    _transform_pairs,
)


class V15eScannerMatchedPairTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = json.loads(PANEL_PATH.read_text())
        with gzip.open(INVENTORY_PATH, "rt") as handle:
            cls.inventory = json.load(handle)
        cls.contract = json.loads(CONTRACT_PATH.read_text())
        cls.result = json.loads(RESULT_PATH.read_text())

    def test_panel_was_frozen_before_candidate_extraction(self):
        self.assertEqual(self.panel["status"], "frozen_before_scanner_matched_candidate_extraction")
        self.assertEqual((len(self.panel["source_libraries"]), len(self.panel["donor_libraries"])), (16, 4))
        for key, path in _source_hashes().items():
            self.assertEqual(self.panel["source_artifacts"][key], file_sha256(path))

    def test_inventory_reconciles_every_materialized_source(self):
        self.assertEqual(self.inventory["panel_sha256"], file_sha256(PANEL_PATH))
        self.assertEqual(len(self.inventory["sources"]), 16)
        self.assertEqual(sum(row["parsed_pairs"] for row in self.inventory["sources"]), 2_116_608)
        self.assertEqual(sum(row["candidate_pairs"] for row in self.inventory["sources"]), 219)
        self.assertGreaterEqual(min(row["distinct_anchors"] for row in self.inventory["sources"]), 8)
        for source in self.inventory["sources"]:
            for candidate in source["candidates"]:
                self.assertEqual((len(candidate["r1"]), len(candidate["r2"])), (150, 150))
                self.assertTrue(candidate["left_link"] or candidate["right_link"])

    def test_all_sources_constructible_and_eight_cells_frozen(self):
        self.assertEqual(self.contract["status"], "frozen_before_mate_perturbation")
        self.assertEqual(sum(row["constructible"] for row in self.contract["feasibility"]), 16)
        self.assertEqual((len(self.contract["blocks"]), len(self.contract["libraries"])), (8, 16))
        self.assertEqual(len({row["block_id"] for row in self.contract["blocks"]}), 8)
        self.assertEqual(len({(row["test_accession"], row["context"]) for row in self.contract["blocks"]}), 8)

    def test_frozen_transform_preserves_special_read_multiset(self):
        source_index = {row["library_id"]: row for row in self.inventory["sources"]}
        for block in self.contract["blocks"]:
            candidate_index = {row["candidate_id"]: row for row in source_index[block["source_library_id"]]["candidates"]}
            rows = [candidate_index[value] for value in block["selected_candidate_ids"]]
            intact = [(row["r1"], row["r2"]) for row in rows]
            deranged = _transform_pairs(intact, block["mate_index"], block["cyclic_shift"])
            self.assertEqual(_read_multiset_sha256(intact), _read_multiset_sha256(deranged))
            self.assertEqual(_read_multiset_sha256(intact), block["read_multiset_sha256"])
            self.assertEqual(len(set(block["selected_anchor_ids"])), 6)

    def test_result_passes_every_preregistered_gate(self):
        self.assertEqual(self.result["status"], "complete")
        self.assertTrue(self.result["summary"]["all_pass"])
        self.assertTrue(all(row["pass"] for row in self.result["summary"]["gates"].values()))
        self.assertTrue(self.result["decision"]["scanner_matched_pair_mechanism_pass"])
        self.assertFalse(self.result["decision"]["promote_caller"])
        self.assertTrue(FIGURE_PATH.exists())

    def test_pair_association_changes_flank_not_branch_calls(self):
        table = {row["treatment"]: row for row in self.result["summary"]["treatment_table"]}
        self.assertEqual(table["intact_linked_control"]["branch_relaxed_calls"], 8)
        self.assertEqual(table["mate_deranged_decoy"]["branch_relaxed_calls"], 8)
        self.assertEqual(table["intact_linked_control"]["flank_composite_calls"], 8)
        self.assertEqual(table["mate_deranged_decoy"]["flank_composite_calls"], 0)
        self.assertEqual(sum(row["fully_discriminated"] for row in self.result["summary"]["block_audit"]), 8)


if __name__ == "__main__":
    unittest.main()

