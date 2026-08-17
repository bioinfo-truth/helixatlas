from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4r_fragment_aware_frontier import (
    CONTRACT,
    CONTRACT_SHA256,
    DEVELOPMENT,
)
from kmer_sphere_v21f4r_fragment_aware_frontier_attribution import ATTRIBUTION


class V21f4rFragmentAwareFrontierTests(unittest.TestCase):
    def test_contract_freezes_revealed_development_and_fresh_controls(self) -> None:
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
        self.assertEqual(contract["fixed_fragment_frontier"]["portfolio_beam_width"], 512)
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

    def test_attribution_preserves_failure_and_saturation_boundary(self) -> None:
        audit = json.loads(ATTRIBUTION.read_text())
        self.assertFalse(audit["frozen_development_passed"])
        self.assertEqual(audit["proposal"]["frozen_truth_recovered"], 3)
        self.assertEqual(audit["proposal"]["frozen_misses_at_portfolio_cap"], 3)
        self.assertEqual(audit["proposal"]["posthoc_768_truth_recovered"], 3)
        self.assertEqual(audit["presence"]["single_fragment_h1"], 0)
        self.assertFalse(audit["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
