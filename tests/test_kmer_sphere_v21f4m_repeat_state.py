from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4m_repeat_state import CONTRACT, CONTRACT_SHA256, DEVELOPMENT


class V21f4mRepeatStateExperimentTests(unittest.TestCase):
    def test_contract_is_frozen_before_outcomes(self) -> None:
        self.assertNotEqual(CONTRACT_SHA256, "TO_BE_FROZEN")
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(contract["fixed_repeat_state_model"]["minimum_event_fragments"], 2)
        self.assertIn("reference_candidate_sequences", contract["caller_input_excludes"])
        self.assertTrue(set(contract["authorized_development_accessions"]).isdisjoint(
            contract["sealed_reserved_heldout_accessions"]
        ))

    def test_result_preserves_layered_repeat_boundary(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertTrue(result["gates"]["zero_reference_candidates"])
        self.assertTrue(result["gates"]["deterministic"])
        self.assertEqual(len(result["rows"]), 2)
        self.assertEqual(sum(row["reported"] for row in result["rows"] if row["sample_type"] == "no_target"), 0)


if __name__ == "__main__":
    unittest.main()
