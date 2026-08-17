from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4k_paired_path_decision import CONTRACT, CONTRACT_SHA256, DEVELOPMENT


class V21f4kPairedPathDecisionTests(unittest.TestCase):
    def test_contract_is_frozen_and_proposal_is_pairing_invariant(self) -> None:
        self.assertNotEqual(CONTRACT_SHA256, "TO_BE_FROZEN")
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(len(contract["positive_cell_ids"]), 3)
        self.assertIsNone(contract["fixed_pair_model"]["parameter_grid"])
        self.assertIn("unlinked", contract["controls"]["proposal"])
        self.assertTrue(set(contract["authorized_development_accessions"]).isdisjoint(
            contract["sealed_reserved_heldout_accessions"]
        ))

    def test_result_preserves_holdout_and_candidate_free_boundaries(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertTrue(result["gates"]["pairing_invariant_proposals"])
        self.assertTrue(result["gates"]["zero_reference_candidates"])
        self.assertTrue(result["gates"]["deterministic"])
        self.assertEqual(len(result["comparisons"]), 3)


if __name__ == "__main__":
    unittest.main()
