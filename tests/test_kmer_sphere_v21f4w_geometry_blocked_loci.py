from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4w_geometry_blocked_loci import (
    CONFIRMATION,
    CONTRACT,
    CONTRACT_SHA256,
    DEVELOPMENT,
)
from kmer_sphere_v21f4w_geometry_blocked_loci_attribution import ATTRIBUTION


class V21f4wGeometryBlockedLociTests(unittest.TestCase):
    def test_contract_freezes_blocked_fresh_loci_before_reads(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(contract["counts"]["genome_loci"], 16)
        self.assertEqual(contract["counts"]["two_strain"], 144)
        self.assertEqual(contract["counts"]["predicted_high_stress"], 64)
        self.assertEqual(contract["counts"]["companion_stress"], 64)
        self.assertFalse(contract["panel_selection"]["simulated_reads_or_caller_outcomes_used"])
        self.assertTrue(contract["technical_seeds"]["nested_not_independent"])

    def test_geometry_development_places_both_known_misses_high(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertEqual(result["known_miss_count"], 2)
        self.assertEqual(result["known_misses_predicted_high_pressure"], 2)
        self.assertTrue(result["selection_inputs_exclude_reads_and_caller_outcomes"])

    def test_frozen_failure_preserves_safety_and_enrichment(self) -> None:
        result = json.loads(CONFIRMATION.read_text())
        self.assertFalse(result["passed"])
        self.assertEqual(result["contract_sha256"], CONTRACT_SHA256)
        self.assertEqual(result["summary"]["high_pressure_escalated_cells"], 3)
        self.assertEqual(result["summary"]["high_pressure_escalating_units"], 3)
        self.assertEqual(result["summary"]["companion_escalated_cells"], 0)
        self.assertEqual(result["summary"]["uncertified_reported_h1"], 0)
        self.assertFalse(result["v21g_readiness_review_authorized"])
        self.assertFalse(result["reserved_heldout_opened"])

    def test_attribution_rejects_quota_plateau_as_completeness(self) -> None:
        audit = json.loads(ATTRIBUTION.read_text())
        self.assertEqual(set(audit["failed_frozen_gates"]), {
            "escalated_terminal_stability_rate",
            "presence_observable_escalated_h1_truth_rate",
            "presence_observable_h1_coverage",
        })
        self.assertEqual(
            audit["estimand_audit"]["presence_observable_but_path_unobservable_cells"], 1
        )
        self.assertTrue(any(
            24 in row["posthoc_wrong_h1_histories"]
            for row in audit["posthoc_history_trajectories"]
        ))
        self.assertFalse(audit["posthoc_results_reclassify_frozen_failure"])
        self.assertFalse(audit["v21g_opened"])


if __name__ == "__main__":
    unittest.main()
