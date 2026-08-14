from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21c_repeat_remediation import CONTRACT, CONTRACT_SHA256, DEVELOPMENT


class V21cRepeatRemediationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(CONTRACT.read_text())
        cls.result = json.loads(DEVELOPMENT.read_text())

    def test_contract_and_sources_are_frozen(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        for raw_path, expected in self.contract["source_artifacts"].items():
            self.assertEqual(sha256(CONTRACT.parent.parent / raw_path), expected)

    def test_reserved_heldout_remains_sealed(self) -> None:
        self.assertTrue(self.result["development_only"])
        self.assertFalse(self.result["reserved_heldout_opened"])
        development = set(self.contract["authorized_development_accessions"])
        self.assertTrue(all(row["accession"] in development for row in self.result["rows"]))

    def test_repeat_gain_is_strict_without_nonrepeat_regression(self) -> None:
        control = self.result["control"]
        selected = self.result["selected"]
        self.assertEqual(control["contexts"]["tandem_repeat"]["complete_cells"], 18)
        self.assertEqual(control["repeat_exact_rate"], 0.0)
        self.assertEqual(selected["repeat_exact_rate"], 2 / 18)
        self.assertEqual(selected["nonrepeat_exact_rate"], control["nonrepeat_exact_rate"])
        self.assertEqual(selected["no_target_false_alternate_rate"], control["no_target_false_alternate_rate"])

    def test_all_preregistered_gates_pass(self) -> None:
        self.assertTrue(self.result["passed"])
        self.assertTrue(all(self.result["gates"].values()))
        self.assertLess(self.result["peak_rss_gib"], self.contract["gates"]["maximum_peak_rss_gib"])


if __name__ == "__main__":
    unittest.main()
