from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4e_flank_conditional_linkage import (
    CONTRACT,
    CONTRACT_SHA256,
    DEVELOPMENT,
)


class V21f4eFlankConditionalLinkageTests(unittest.TestCase):
    def test_frozen_contract_and_heldout_boundary(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        development = set(contract["authorized_development_accessions"])
        heldout = set(contract["sealed_reserved_heldout_accessions"])
        self.assertEqual(len(development), 6)
        self.assertEqual(len(heldout), 6)
        self.assertTrue(development.isdisjoint(heldout))
        self.assertTrue(contract["cells"]["same_candidates_and_flanks_across_arms"])

    def test_development_retains_near_miss_and_holdout_seal(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertFalse(result["passed"])
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertTrue(result["gates"]["correct_exact"])
        self.assertTrue(result["gates"]["gapped_exact"])
        self.assertTrue(result["gates"]["conditional_linkage_mechanism"])
        self.assertFalse(result["gates"]["pairing_gain"])


if __name__ == "__main__":
    unittest.main()
