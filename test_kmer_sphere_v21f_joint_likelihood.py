from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f_joint_likelihood import AUDIT, CONTRACT, CONTRACT_SHA256, DEVELOPMENT


class V21fJointLikelihoodTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(CONTRACT.read_text())
        cls.result = json.loads(DEVELOPMENT.read_text())
        cls.audit = json.loads(AUDIT.read_text())

    def test_contract_and_sources_are_frozen(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        for raw_path, expected in self.contract["source_artifacts"].items():
            self.assertEqual(sha256(CONTRACT.parent.parent / raw_path), expected)

    def test_candidate_generation_is_separate_from_scoring(self) -> None:
        self.assertTrue(self.result["candidate_generation_separate_from_scoring"])
        reports = [row["result"] for row in self.result["rows"] if row["reported"]]
        self.assertTrue(reports)
        self.assertTrue(all("hypotheses" in row and "alternate" in row["hypotheses"] for row in reports))

    def test_result_preserves_the_failed_eighty_percent_gate(self) -> None:
        selected = self.result["selected"]
        self.assertEqual(selected["correct"]["complete_exact_rate"], 42 / 54)
        self.assertEqual(selected["correct"]["nonrepeat_exact_rate"], 1.0)
        self.assertEqual(selected["correct"]["repeat_exact_rate"], 6 / 18)
        self.assertEqual(selected["correct"]["no_target_false_alternate_rate"], 0.0)
        self.assertAlmostEqual(selected["pairing_exact_gain"], 2 / 54)
        self.assertFalse(self.result["passed"])
        self.assertFalse(self.result["gates"]["complete_exact"])
        self.assertTrue(all(value for key, value in self.result["gates"].items() if key != "complete_exact"))

    def test_truth_candidate_audit_attributes_failure_to_ranking(self) -> None:
        self.assertTrue(self.audit["diagnostic_only"])
        self.assertEqual(self.audit["truth_candidate_present"], 18)
        self.assertEqual(self.audit["cells"], 18)
        self.assertEqual(self.audit["conclusion"], "ranking_failure")

    def test_reserved_heldout_remains_sealed(self) -> None:
        self.assertTrue(self.result["development_only"])
        self.assertFalse(self.result["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
