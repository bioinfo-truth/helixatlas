from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f2_ordered_traversal import CONTRACT, CONTRACT_SHA256, DEVELOPMENT


class V21f2OrderedTraversalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(CONTRACT.read_text())
        cls.result = json.loads(DEVELOPMENT.read_text())

    def test_contract_and_sources_are_frozen(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        for raw_path, expected in self.contract["source_artifacts"].items():
            self.assertEqual(sha256(CONTRACT.parent.parent / raw_path), expected)

    def test_ordered_span_crosses_accuracy_gate(self) -> None:
        selected = self.result["selected"]
        self.assertEqual(selected["config_id"], "ordered_s0.25_r3")
        self.assertEqual(selected["correct"]["complete_exact_rate"], 45 / 54)
        self.assertEqual(selected["correct"]["nonrepeat_exact_rate"], 1.0)
        self.assertEqual(selected["correct"]["repeat_exact_rate"], 9 / 18)
        self.assertEqual(selected["correct"]["no_target_false_alternate_rate"], 0.0)

    def test_pairing_gate_failure_is_preserved(self) -> None:
        selected = self.result["selected"]
        self.assertEqual(selected["broken"]["complete_exact_rate"], 45 / 54)
        self.assertEqual(selected["pairing_exact_gain"], 0.0)
        self.assertFalse(self.result["passed"])
        self.assertFalse(self.result["gates"]["strict_positive_pairing_gain"])
        self.assertTrue(
            all(value for key, value in self.result["gates"].items() if key != "strict_positive_pairing_gain")
        )

    def test_reports_expose_ordered_fragment_support(self) -> None:
        reports = [row["result"] for row in self.result["rows"] if row["reported"]]
        self.assertTrue(reports)
        self.assertTrue(all("ordered_spanning_fragments" in row for row in reports))

    def test_reserved_heldout_remains_sealed(self) -> None:
        self.assertTrue(self.result["development_only"])
        self.assertFalse(self.result["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
