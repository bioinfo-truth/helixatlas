from __future__ import annotations

import unittest
from unittest.mock import patch

from helixatlas_path.fragment_frontier import (
    FragmentFrontierConfig,
    propose_adaptive_fragment_frontier,
)
from helixatlas_path.residual_path import ResidualPathConfig


def _proposal(peak: int, marker: str) -> dict:
    return {
        "status": "proposed",
        "reason": None,
        "major_path": marker,
        "rows": [],
        "path_count": 0,
        "expanded_states": peak * 10,
        "portfolio_peak_states": peak,
        "reference_candidate_count": 0,
    }


class AdaptiveFragmentFrontierTests(unittest.TestCase):
    def setUp(self) -> None:
        self.initial = FragmentFrontierConfig(portfolio_beam_width=512)
        self.expanded = FragmentFrontierConfig(portfolio_beam_width=768)
        self.residual = ResidualPathConfig(path_edges=1)

    @patch("helixatlas_path.fragment_frontier.propose_fragment_aware_frontier")
    def test_does_not_expand_an_unsaturated_frontier(self, propose) -> None:
        propose.return_value = _proposal(511, "initial")
        result = propose_adaptive_fragment_frontier(
            [], "A", "T", self.residual, self.initial, self.expanded
        )
        self.assertEqual(propose.call_count, 1)
        self.assertFalse(result["adaptive_expanded"])
        self.assertEqual(result["selected_beam_width"], 512)
        self.assertEqual(result["major_path"], "initial")
        self.assertFalse(result["final_frontier_saturated"])

    @patch("helixatlas_path.fragment_frontier.propose_fragment_aware_frontier")
    def test_expands_exactly_once_on_saturation(self, propose) -> None:
        propose.side_effect = [_proposal(512, "initial"), _proposal(700, "expanded")]
        result = propose_adaptive_fragment_frontier(
            [], "A", "T", self.residual, self.initial, self.expanded
        )
        self.assertEqual(propose.call_count, 2)
        self.assertTrue(result["adaptive_expanded"])
        self.assertEqual(result["adaptive_trigger"], "initial_frontier_saturated")
        self.assertEqual(result["selected_beam_width"], 768)
        self.assertEqual(result["major_path"], "expanded")
        self.assertEqual(result["expanded_states"], 12_120)
        self.assertFalse(result["final_frontier_saturated"])

    def test_rejects_a_non_expanding_second_bound(self) -> None:
        with self.assertRaisesRegex(ValueError, "must exceed"):
            propose_adaptive_fragment_frontier(
                [], "A", "T", self.residual, self.initial, self.initial
            )


if __name__ == "__main__":
    unittest.main()
