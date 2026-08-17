from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4j_residual_path_pursuit import CONTRACT, CONTRACT_SHA256, DEVELOPMENT


class V21f4jResidualPathPursuitTests(unittest.TestCase):
    def test_three_block_contract_is_frozen_and_candidate_free(self) -> None:
        self.assertNotEqual(CONTRACT_SHA256, "TO_BE_FROZEN")
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(len(contract["positive_cell_ids"]), 3)
        self.assertEqual(contract["fixed_model"]["reference_candidates"], None)
        self.assertIsNone(contract["fixed_model"]["parameter_grid"])
        self.assertTrue(
            set(contract["authorized_development_accessions"]).isdisjoint(
                contract["sealed_reserved_heldout_accessions"]
            )
        )

    def test_development_result_respects_work_and_holdout_boundaries(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertTrue(result["gates"]["zero_reference_candidates"])
        self.assertTrue(result["gates"]["deterministic"])
        self.assertTrue(result["gates"]["work_bound"])
        self.assertEqual(len(result["comparisons"]), 3)


if __name__ == "__main__":
    unittest.main()
