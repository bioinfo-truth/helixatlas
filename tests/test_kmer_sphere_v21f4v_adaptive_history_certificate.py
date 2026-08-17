from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4v_adaptive_history_certificate import (
    CONFIRMATION,
    CONTRACT,
    CONTRACT_SHA256,
    DEVELOPMENT,
)


class V21f4vAdaptiveHistoryCertificateTests(unittest.TestCase):
    def test_contract_freezes_bounded_truth_blind_schedule(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(contract["fixed_stack"]["history_schedule"], [3, 6, 8])
        self.assertEqual(contract["fixed_stack"]["minimum_stable_terminal_levels"], 2)
        self.assertEqual(
            contract["fixed_stack"]["certificate_scope"],
            "bounded search stability, not formal global completeness",
        )
        self.assertTrue(contract["evaluation"]["truth_labels_are_evaluation_only"])
        self.assertFalse(contract["boundary"]["reserved_heldout_opened"])

    def test_development_recovers_both_revealed_misses(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertEqual(result["known_misses_recovered"], 2)
        self.assertEqual(result["known_misses_terminally_stable"], 2)
        self.assertEqual(result["summary"]["path_observable_proposal_recall"], 1.0)
        self.assertEqual(result["summary"]["lost_fixed_three_path_hits"], 0)
        self.assertEqual(result["summary"]["local_history_escalations"], 1)

    def test_confirmation_pass_is_non_regressive_but_does_not_exercise_branch(self) -> None:
        result = json.loads(CONFIRMATION.read_text())
        self.assertEqual(result["contract_sha256"], CONTRACT_SHA256)
        self.assertTrue(result["passed"])
        self.assertTrue(all(result["gates"].values()))
        self.assertTrue(all(result["cross_cutting"].values()))
        self.assertEqual(len(result["rows"]), 48)
        self.assertEqual(result["summary"]["local_history_escalations"], 0)
        self.assertEqual(result["summary"]["uncertified_reported_h1"], 0)
        self.assertFalse(result["v21g_authorized"])
        self.assertFalse(result["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
