from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4o_residual_path_blocks import (
    CONTRACT,
    CONTRACT_SHA256,
    DEVELOPMENT,
    PILOT,
)
from kmer_sphere_v21f4o_residual_path_blocks_attribution import ATTRIBUTION


class V21f4oResidualPathBlockTests(unittest.TestCase):
    def test_contract_freezes_targeted_development_boundary(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(contract["counts"], {
            "development_no_target": 32,
            "development_rescue": 10,
            "development_retention": 29,
            "pilot_no_target": 4,
            "pilot_positive": 4,
        })
        self.assertTrue(contract["boundary"]["previous_internal_validation_is_diagnostic_only"])
        self.assertFalse(contract["boundary"]["reserved_heldout_opened"])

    def test_frozen_mechanism_pilot_authorizes_expansion(self) -> None:
        result = json.loads(PILOT.read_text())
        self.assertTrue(result["passed"])
        self.assertEqual(result["metrics"]["positive_h1"], 3)
        self.assertEqual(result["metrics"]["no_target_h1"], 0)
        self.assertTrue(all(result["controls"].values()))
        self.assertTrue(result["gates"]["deterministic_controls"])

    def test_development_expansion_passes_without_opening_heldout(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertTrue(result["passed"])
        self.assertEqual(result["metrics"]["rescue_h1"], 9)
        self.assertEqual(result["metrics"]["retained_h1"], 29)
        self.assertEqual(result["metrics"]["no_target_h1"], 0)
        self.assertFalse(result["reserved_heldout_opened"])

    def test_posthoc_identity_audit_preserves_boundary(self) -> None:
        audit = json.loads(ATTRIBUTION.read_text())
        self.assertEqual(audit["status"], "posthoc_read_only_audit")
        self.assertEqual(audit["evidence_mode"]["rescued_by_single_multi_event_fragment"], 8)
        self.assertEqual(audit["evidence_mode"]["rescued_by_multiple_specific_fragments"], 1)
        self.assertEqual(audit["overall"]["denoised_truth_class_top"], 32)
        self.assertFalse(audit["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
