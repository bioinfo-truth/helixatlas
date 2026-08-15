from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f3_pair_constraints import CONTRACT, CONTRACT_SHA256, DEVELOPMENT, DIAGNOSTIC


class V21f3PairConstraintTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(CONTRACT.read_text())
        cls.result = json.loads(DEVELOPMENT.read_text())
        cls.diagnostic = json.loads(DIAGNOSTIC.read_text())

    def test_contract_and_sources_are_frozen(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        for raw_path, expected in self.contract["source_artifacts"].items():
            self.assertEqual(sha256(CONTRACT.parent.parent / raw_path), expected)

    def test_heldout_accessions_are_sealed_and_disjoint(self) -> None:
        development = set(self.contract["authorized_development_accessions"])
        heldout = set(self.contract["sealed_reserved_heldout_accessions"])
        self.assertEqual(len(development), 6)
        self.assertEqual(len(heldout), 6)
        self.assertFalse(development & heldout)

    def test_identifiability_strata_and_pair_prefixes_are_frozen(self) -> None:
        strata = self.contract["strata"]
        self.assertLess(strata["short_single_read_identifiable"]["path_length"], 150)
        self.assertGreater(strata["long_pair_geometry_identifiable"]["path_length"], 150)
        self.assertEqual(self.contract["candidate_constraint_prefixes"], [0, 1, 2, 4, 8, 16, "all"])

    def test_short_path_result_is_preserved(self) -> None:
        selected = self.result["selected"]
        self.assertEqual(selected["short_correct"]["genome_macro_exact_rate"], 5 / 6)
        self.assertEqual(selected["short_correct"]["pooled_nonrepeat_exact_rate"], 1.0)
        self.assertEqual(selected["short_correct"]["genome_macro_no_target_false_alternate_rate"], 0.0)

    def test_long_path_failure_is_not_repaired(self) -> None:
        selected = self.result["selected"]
        self.assertEqual(selected["config_id"], "joint_pair_w0.050")
        self.assertLess(selected["long_pairing_gain"], 0.0)
        self.assertGreater(selected["long_correct"]["genome_macro_no_target_false_alternate_rate"], 0.70)
        self.assertFalse(self.result["passed"])
        self.assertFalse(self.result["gates"]["long_practical_pairing_gain"])
        self.assertFalse(self.result["gates"]["long_no_target_false_alternate"])

    def test_truth_rank_gain_does_not_hide_weak_compression(self) -> None:
        summary = self.result["constraint_summary"]
        self.assertGreater(summary["truth_top_rate_gain"], 0.05)
        self.assertGreater(summary["genome_macro_joint_to_one_pair_effective_candidate_ratio"], 0.97)
        self.assertFalse(self.result["gates"]["joint_candidate_compression"])

    def test_posthoc_audit_is_labeled_and_heldout_remains_sealed(self) -> None:
        self.assertTrue(self.diagnostic["diagnostic_only"])
        self.assertFalse(self.diagnostic["confirmatory_gates_changed"])
        self.assertTrue(self.result["development_only"])
        self.assertFalse(self.result["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
