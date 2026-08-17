from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4n_repeat_attribution import ATTRIBUTION
from kmer_sphere_v21f4n_repeat_generalization import CONTRACT, CONTRACT_SHA256, DEVELOPMENT


class V21f4nRepeatGeneralizationTests(unittest.TestCase):
    def test_contract_freezes_genome_blocked_screen(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(contract["counts"], {
            "genome_loci": 8, "genomes": 4, "no_target_cells": 64, "positive_cells": 192,
        })
        self.assertEqual({row["split"] for row in contract["panel"]}, {
            "development", "internal_validation",
        })
        self.assertEqual(len(contract["sealed_reserved_heldout_accessions"]), 6)

    def test_completed_result_preserves_failed_or_passed_boundary(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertFalse(result["internal_validation_tuning_authorized"])
        self.assertFalse(result["v21g_authorized"])
        self.assertTrue(result["cross_cutting_gates"]["zero_reference_candidates"])
        self.assertEqual(len(result["rows"]), 256)

    def test_posthoc_attribution_preserves_primary_failure(self) -> None:
        audit = json.loads(ATTRIBUTION.read_text())
        self.assertEqual(audit["status"], "posthoc_read_only_audit")
        self.assertFalse(audit["primary_result_passed"])
        self.assertFalse(audit["reserved_heldout_opened"])
        self.assertEqual(audit["overall_funnel"]["complete_observable_cells"], 87)
        self.assertEqual(audit["presence_failure_audit"]["cells"], 29)
        self.assertEqual(audit["specificity"]["no_target_h1_reports"], 0)


if __name__ == "__main__":
    unittest.main()
