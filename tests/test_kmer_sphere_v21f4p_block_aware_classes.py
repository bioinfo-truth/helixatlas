from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4p_block_aware_classes import (
    CONTRACT,
    CONTRACT_SHA256,
    DEVELOPMENT,
    PILOT,
)
from kmer_sphere_v21f4p_block_aware_classes_attribution import ATTRIBUTION


class V21f4pBlockAwareClassTests(unittest.TestCase):
    def test_contract_freezes_development_only_identity_boundary(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(contract["counts"], {
            "no_target": 32,
            "pilot": 4,
            "rescue_failed": 1,
            "rescue_h1": 9,
            "retention": 29,
        })
        self.assertEqual(contract["fixed_class_model"]["likelihood_ratio_floor"], 0.05)
        self.assertFalse(contract["boundary"]["reserved_heldout_opened"])

    def test_mechanism_pilot_passes_frozen_gates(self) -> None:
        result = json.loads(PILOT.read_text())
        self.assertTrue(result["passed"])
        self.assertEqual(result["metrics"]["truth_in_top_evidence_set"], 4)
        self.assertEqual(result["metrics"]["exact_representative"], 3)
        self.assertTrue(all(result["controls"].values()))

    def test_development_expansion_passes_and_preserves_presence(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertTrue(result["passed"])
        self.assertEqual(result["metrics"]["rescue_top_set_truth"], 9)
        self.assertEqual(result["metrics"]["retention_top_set_truth"], 29)
        self.assertEqual(result["metrics"]["rescue_exact_representative"], 7)
        self.assertEqual(result["metrics"]["retention_exact_representative"], 27)
        self.assertEqual(result["metrics"]["no_target_h1"], 0)
        self.assertFalse(result["reserved_heldout_opened"])

    def test_attribution_reports_uncertainty_without_false_unique_claim(self) -> None:
        audit = json.loads(ATTRIBUTION.read_text())
        self.assertEqual(audit["stage_comparison"]["v21f4p_top_set_truth"], 38)
        self.assertEqual(audit["stage_comparison"]["v21f4p_exact_representative"], 34)
        self.assertEqual(audit["uncertainty"]["multi_explanation_cells"], 31)
        self.assertEqual(len(audit["non_exact_rows"]), 4)
        self.assertTrue(all(row["class_status"] == "multi_explanation" for row in audit["non_exact_rows"]))
        self.assertFalse(audit["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
