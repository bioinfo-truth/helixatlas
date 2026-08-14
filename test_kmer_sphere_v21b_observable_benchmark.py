from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import (
    AUDIT,
    CONTRACT,
    CONTRACT_SHA256,
    V21_CONTRACT,
    sha256,
)


class V21bBenchmarkContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(CONTRACT.read_text())
        cls.audit = json.loads(AUDIT.read_text())

    def test_contract_is_frozen_and_source_hashes_match(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        for raw_path, expected in self.contract["source_artifacts"].items():
            self.assertEqual(sha256(CONTRACT.parent.parent / raw_path), expected)

    def test_partitions_are_balanced_and_v21_disjoint(self) -> None:
        splits = [row["split"] for row in self.contract["panel"]]
        self.assertEqual(splits.count("development"), 6)
        self.assertEqual(splits.count("reserved_heldout"), 6)
        current = {row["accession"] for row in self.contract["panel"]}
        previous = {row["accession"] for row in json.loads(V21_CONTRACT.read_text())["panel"]}
        self.assertFalse(current & previous)

    def test_observability_labels_are_excluded_from_caller_input(self) -> None:
        excluded = set(self.contract["caller_input_excludes"])
        self.assertIn("truth_edge_observable_fraction", excluded)
        self.assertIn("all_truth_edges_observed", excluded)
        self.assertIn("realized_insert", excluded)

    def test_simulator_audit_passed_without_caller_outcomes(self) -> None:
        self.assertTrue(self.audit["passed"])
        self.assertFalse(self.audit["caller_outcomes_generated"])
        self.assertEqual(self.audit["contract_sha256"], CONTRACT_SHA256)


if __name__ == "__main__":
    unittest.main()
