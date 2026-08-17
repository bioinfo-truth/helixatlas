from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4u_evidence_observability import (
    CONFIRMATION,
    CONTRACT,
    CONTRACT_SHA256,
    DEVELOPMENT,
)
from kmer_sphere_v21f4u_evidence_observability_attribution import ATTRIBUTION


class V21f4uEvidenceObservabilityTests(unittest.TestCase):
    def test_contract_freezes_separate_estimands_and_three_histories(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(contract["counts"], {
            "chimera": 8,
            "genome_loci": 8,
            "genomes": 4,
            "no_target": 8,
            "systematic_error": 8,
            "two_strain": 24,
        })
        self.assertEqual(contract["fixed_stack"]["histories_per_node"], 3)
        self.assertTrue(contract["evaluation"]["truth_labels_are_evaluation_only"])
        self.assertTrue(contract["evaluation"]["zero_h1_units_contribute_only_to_coverage"])
        self.assertFalse(contract["boundary"]["reserved_heldout_opened"])

    def test_development_recovers_miss_without_new_regression(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertTrue(result["known_miss_recovered"])
        self.assertEqual(result["summary"]["lost_baseline_path_hits"], 0)
        self.assertEqual(result["summary"]["new_false_h1_identity"], 0)
        self.assertEqual(result["summary"]["path_observable_proposal_recall"], 1.0)
        self.assertFalse(result["v21f4t_reclassified"])

    def test_confirmation_obeys_frozen_conjunctive_decision(self) -> None:
        result = json.loads(CONFIRMATION.read_text())
        self.assertEqual(result["contract_sha256"], CONTRACT_SHA256)
        self.assertEqual(
            result["passed"],
            all(result["gates"].values()) and all(result["cross_cutting"].values()),
        )
        self.assertEqual(len(result["rows"]), 48)
        self.assertFalse(result["v21f4t_reclassified"])
        self.assertFalse(result["reserved_heldout_opened"])

    def test_attribution_keeps_failure_and_localizes_history_boundary(self) -> None:
        audit = json.loads(ATTRIBUTION.read_text())
        self.assertFalse(audit["frozen_confirmation_passed"])
        self.assertEqual(audit["failed_frozen_gates"], ["path_observable_proposal_recall"])
        self.assertEqual(audit["posthoc_minimum_truth_recovery_histories"], 6)
        self.assertEqual(audit["posthoc_false_h1_history_quotas"], [4, 5])
        self.assertFalse(audit["v21g_authorized"])
        self.assertFalse(audit["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
