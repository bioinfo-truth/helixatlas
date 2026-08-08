import gzip
import json
import unittest

from kmer_sphere_v6_identity_audit import file_sha256
from kmer_sphere_v17_robustness_envelope import (
    CONTRACT_PATH,
    DEVELOPMENT_PATH,
    FIGURE_PATH,
    RESULT_PATH,
    SELECTION_PATH,
    SUMMARY_PATH,
    _source_paths,
)


class V17RobustnessEnvelopeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.contract = json.loads(CONTRACT_PATH.read_text())
        with gzip.open(DEVELOPMENT_PATH, "rt") as handle:
            cls.development = json.load(handle)
        cls.selection = json.loads(SELECTION_PATH.read_text())
        with gzip.open(RESULT_PATH, "rt") as handle:
            cls.result = json.load(handle)
        cls.summary = json.loads(SUMMARY_PATH.read_text())

    def test_factor_contract_is_frozen_and_leakage_free(self):
        self.assertEqual(self.contract["status"], "frozen_before_v17_development_simulation")
        self.assertEqual((len(self.contract["libraries"]), len(self.contract["candidate_envelopes"])), (7488, 18))
        self.assertEqual(sum(row["partition"] == "development" for row in self.contract["libraries"]), 2592)
        self.assertEqual(sum(row["partition"] == "heldout" for row in self.contract["libraries"]), 4896)
        self.assertTrue(all(row["excluded_from_signatures"] for row in self.contract["leakage_audit"]))
        for key, path in _source_paths().items():
            self.assertEqual(self.contract["source_artifacts"][key], file_sha256(path))

    def test_development_selection_was_locked_before_heldout(self):
        self.assertEqual(self.selection["status"], "locked_before_heldout_simulation")
        self.assertEqual(self.selection["development_sha256"], file_sha256(DEVELOPMENT_PATH))
        envelope = self.selection["selected_envelope"]
        self.assertEqual(envelope["candidate_id"], "d0.5_e0.02_i250_500")
        self.assertEqual((envelope["minimum_depth"], envelope["maximum_error_rate"]), (0.5, 0.02))
        self.assertEqual(envelope["insert_sizes"], [250, 350, 500])
        outcome = self.selection["selected_development_outcome"]
        self.assertEqual((outcome["positive_genome_cells"], outcome["failed_positive_genome_cells"]), (144, 0))
        self.assertEqual((outcome["negative_libraries"], outcome["negative_calls"]), (288, 0))

    def test_heldout_confirms_every_inside_envelope_cell(self):
        outcome = self.summary["heldout_outcome"]
        self.assertEqual((outcome["positive_genome_cells"], outcome["failed_positive_genome_cells"]), (288, 0))
        self.assertEqual((outcome["negative_libraries"], outcome["negative_calls"]), (288, 0))
        self.assertTrue(self.summary["envelope_confirmed"])
        self.assertTrue(all(row["pass"] for row in self.summary["heldout_gates"].values()))

    def test_stress_boundary_supports_half_x_not_quarter_x(self):
        matrix = self.summary["heldout_stress_matrix"]
        half = [row["success_fraction"] for row in matrix if row["target_depth"] >= 0.5]
        quarter = [row["success_fraction"] for row in matrix if row["target_depth"] == 0.25]
        low = [row["success_fraction"] for row in matrix if row["target_depth"] == 0.1]
        self.assertEqual(min(half), 1.0)
        self.assertEqual((min(quarter), max(quarter)), (0.625, 1.0))
        self.assertEqual(max(low), 0.0)

    def test_production_contract_is_versionable_and_abstaining(self):
        production = self.summary["production_contract"]
        self.assertEqual(production["caller_id"], "sparse_o8_t8_c050")
        self.assertEqual(production["read_length"], 150)
        self.assertEqual(production["minimum_target_depth"], 0.5)
        self.assertEqual(production["maximum_substitution_error"], 0.02)
        self.assertEqual(production["outside_envelope_action"], "abstain_unsupported")
        self.assertTrue(self.summary["decision"]["advance_to_blind_validation"])
        self.assertTrue(FIGURE_PATH.exists())


if __name__ == "__main__":
    unittest.main()

