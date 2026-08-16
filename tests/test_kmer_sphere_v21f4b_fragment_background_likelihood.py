from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4b_fragment_background_likelihood import (
    CONTRACT,
    CONTRACT_SHA256,
    DEVELOPMENT,
)


class V21f4bFragmentBackgroundLikelihoodTests(unittest.TestCase):
    def test_frozen_contract_and_sealed_holdout(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(len(contract["authorized_development_accessions"]), 6)
        self.assertEqual(len(contract["sealed_reserved_heldout_accessions"]), 6)
        self.assertTrue(
            set(contract["authorized_development_accessions"]).isdisjoint(
                contract["sealed_reserved_heldout_accessions"]
            )
        )

    def test_frozen_development_failure_keeps_holdout_sealed(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertFalse(result["passed"])
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertTrue(result["gates"]["candidate_fragment_fair"])
        self.assertTrue(result["gates"]["no_target_specificity"])


if __name__ == "__main__":
    unittest.main()
