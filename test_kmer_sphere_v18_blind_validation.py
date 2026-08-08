import json
import unittest

from kmer_sphere_v6_identity_audit import file_sha256
from kmer_sphere_v18_blind_validation import (
    BLIND_CALLS_PATH,
    COMMITMENT_PATH,
    FIGURE_PATH,
    PANEL_PATH,
    RESULT_PATH,
    REVEALED_TRUTH_PATH,
    SCAN_CONTRACT_PATH,
    SIGNATURES_PATH,
    _source_paths,
)


class V18BlindValidationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = json.loads(PANEL_PATH.read_text())
        cls.commitment = json.loads(COMMITMENT_PATH.read_text())
        cls.contract = json.loads(SCAN_CONTRACT_PATH.read_text())
        cls.blind = json.loads(BLIND_CALLS_PATH.read_text())
        cls.revealed = json.loads(REVEALED_TRUTH_PATH.read_text())
        cls.result = json.loads(RESULT_PATH.read_text())

    def test_panel_and_truth_commitment_precede_outcomes(self):
        self.assertEqual(self.panel["status"], "frozen_before_blind_library_generation")
        self.assertEqual((len(self.panel["blind_units"]), self.commitment["blind_units"]), (27, 27))
        self.assertEqual((self.commitment["primary_positive_units"], self.commitment["primary_negative_units"], self.commitment["real_modality_units"]), (8, 16, 3))
        self.assertEqual(self.panel["truth_commitment_sha256"], file_sha256(COMMITMENT_PATH))
        self.assertEqual(self.panel["blind_signatures_sha256"], file_sha256(SIGNATURES_PATH))
        for key, path in _source_paths().items():
            self.assertEqual(self.panel["source_artifacts"][key], file_sha256(path))

    def test_scan_contract_is_truth_free_and_reconciled(self):
        self.assertEqual(self.contract["status"], "frozen_before_blind_scan")
        self.assertEqual((len(self.contract["libraries"]), len({row["blind_id"] for row in self.contract["libraries"]})), (67, 27))
        self.assertEqual(sum(row["pairs"] for row in self.contract["libraries"]), 7_887_540)
        self.assertFalse(any("truth_label" in row or "accession" in row for row in self.contract["libraries"]))
        self.assertEqual(self.blind["scan_contract_sha256"], file_sha256(SCAN_CONTRACT_PATH))
        self.assertTrue(all(row["parsed_pairs"] == row["expected_pairs"] for row in self.blind["libraries"]))

    def test_reveal_matches_original_commitment(self):
        self.assertEqual(self.revealed["status"], "revealed_after_blind_calls_frozen")
        self.assertEqual(self.revealed["truth_sha256"], self.commitment["truth_sha256"])
        self.assertEqual(self.revealed["blind_calls_sha256"], file_sha256(BLIND_CALLS_PATH))
        self.assertEqual(len(self.revealed["units"]), 27)

    def test_independent_panel_passes_with_reported_uncertainty(self):
        primary = self.result["primary"]
        self.assertEqual((primary["positive_successes"], primary["positive_units"]), (8, 8))
        self.assertEqual((primary["negative_successes"], primary["negative_units"]), (16, 16))
        self.assertGreaterEqual(primary["positive_wilson95"][0], 0.65)
        self.assertGreaterEqual(primary["negative_wilson95"][0], 0.80)

    def test_real_modality_controls_and_all_gates_pass(self):
        real = self.result["real_modality"]
        self.assertEqual((real["positive_successes"], real["positive_units"]), (2, 2))
        self.assertEqual((real["negative_successes"], real["negative_units"]), (1, 1))
        self.assertFalse(real["insert_size_verified"])
        self.assertTrue(self.result["all_pass"])
        self.assertTrue(all(row["pass"] for row in self.result["gates"].values()))
        self.assertTrue(self.result["decision"]["advance_to_productionization"])
        self.assertFalse(self.result["decision"]["caller_or_envelope_changed"])
        self.assertTrue(FIGURE_PATH.exists())


if __name__ == "__main__":
    unittest.main()

