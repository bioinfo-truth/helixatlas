from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4f_relative_linkage import (
    CONTRACT,
    CONTRACT_SHA256,
    DEVELOPMENT,
)


class V21f4fRelativeLinkageTests(unittest.TestCase):
    def test_frozen_contract_and_heldout_boundary(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        development = set(contract["authorized_development_accessions"])
        heldout = set(contract["sealed_reserved_heldout_accessions"])
        self.assertEqual(len(development), 6)
        self.assertEqual(len(heldout), 6)
        self.assertTrue(development.isdisjoint(heldout))
        self.assertTrue(contract["cells"]["same_candidates_and_flanks_across_arms"])

    def test_development_retains_relative_linkage_failure(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertFalse(result["passed"])
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertTrue(result["gates"]["baseline_reproduction"])
        self.assertTrue(result["gates"]["correct_exact"])
        self.assertTrue(result["gates"]["no_target_specificity"])
        self.assertFalse(result["gates"]["pairing_gain"])
        self.assertFalse(result["gates"]["relative_linkage_mechanism"])


if __name__ == "__main__":
    unittest.main()
