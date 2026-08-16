from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4c_soft_pathlet_voting import (
    CONTRACT,
    CONTRACT_SHA256,
    DEVELOPMENT,
)


class V21f4cSoftPathletVotingTests(unittest.TestCase):
    def test_frozen_contract_preserves_development_boundary(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        development = set(contract["authorized_development_accessions"])
        heldout = set(contract["sealed_reserved_heldout_accessions"])
        self.assertEqual(len(development), 6)
        self.assertEqual(len(heldout), 6)
        self.assertTrue(development.isdisjoint(heldout))
        self.assertTrue(contract["cells"]["same_candidate_set_across_arms"])

    def test_frozen_development_failure_keeps_holdout_sealed(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertFalse(result["passed"])
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertTrue(result["gates"]["candidate_fragment_fair"])
        self.assertTrue(result["gates"]["no_target_specificity"])


if __name__ == "__main__":
    unittest.main()
