from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4l_sphere_corridor_inference import CONTRACT, CONTRACT_SHA256, DEVELOPMENT


class V21f4lSphereCorridorInferenceTests(unittest.TestCase):
    def test_contract_is_frozen_without_permutation_or_candidates(self) -> None:
        self.assertNotEqual(CONTRACT_SHA256, "TO_BE_FROZEN")
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertIsNone(contract["fixed_corridor_model"]["parameter_grid"])
        self.assertIn("permutation_or_broken_link_control", contract["caller_input_excludes"])
        self.assertTrue(set(contract["authorized_development_accessions"]).isdisjoint(
            contract["sealed_reserved_heldout_accessions"]
        ))

    def test_result_preserves_direct_inference_boundaries(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertTrue(result["gates"]["zero_reference_candidates"])
        self.assertTrue(result["gates"]["deterministic"])
        self.assertTrue(result["gates"]["active_path_bound"])
        self.assertEqual(len(result["rows"]), 6)


if __name__ == "__main__":
    unittest.main()
