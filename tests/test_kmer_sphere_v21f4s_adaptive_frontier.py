from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4s_adaptive_frontier import CONTRACT, CONTRACT_SHA256, DEVELOPMENT


class V21f4sAdaptiveFrontierTests(unittest.TestCase):
    def test_contract_freezes_truth_independent_adaptation_and_fresh_controls(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(contract["counts"], {
            "beam_pruned": 6,
            "fresh_chimera": 16,
            "fresh_no_target": 16,
            "fresh_systematic_error": 16,
            "h0_label_swap": 1,
            "previous_multi_fragment": 22,
            "retention": 36,
        })
        adaptive = contract["fixed_adaptive_frontier"]
        self.assertEqual(adaptive["initial"]["portfolio_beam_width"], 512)
        self.assertEqual(adaptive["expanded"]["portfolio_beam_width"], 768)
        self.assertTrue(adaptive["truth_independent"])
        self.assertFalse(contract["boundary"]["reserved_heldout_opened"])

    def test_development_result_obeys_frozen_decision(self) -> None:
        result = json.loads(DEVELOPMENT.read_text())
        self.assertEqual(result["contract_sha256"], CONTRACT_SHA256)
        self.assertEqual(
            result["passed"],
            all(result["gates"].values()) and all(result["cross_cutting"].values()),
        )
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertFalse(result["v21g_authorized"])
        self.assertEqual(len(result["rows"]), 91)


if __name__ == "__main__":
    unittest.main()
