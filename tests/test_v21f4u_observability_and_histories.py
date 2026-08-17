from __future__ import annotations

import unittest
from collections import Counter
from unittest.mock import patch

from helixatlas_path.evidence_observability import score_truth_evidence_observability
from helixatlas_path.fragment_frontier import (
    FragmentFrontierConfig,
    _FragmentState,
    _portfolio_select,
)
from helixatlas_path.residual_blocks import ResidualBlockConfig


def _state(node: str, label: str, score: float) -> _FragmentState:
    return _FragmentState(
        node=node,
        path=("root", label),
        edge_score=score,
        coherence_score=0.0,
        node_visits=Counter(),
        edge_visits=Counter(),
        recent_fragments=frozenset(),
        route_fragments=frozenset(),
        last_specific=False,
        specific_edges=0,
    )


class ReconvergedHistoryTests(unittest.TestCase):
    def test_three_histories_preserve_a_low_global_rank_same_node_walk(self) -> None:
        rows = [
            _state("A", "a1", 100.0),
            _state("A", "a2", 1.0),
            _state("A", "a3", 0.0),
            _state("B", "b1", 99.0),
            _state("B", "b2", 98.0),
            _state("B", "b3", 97.0),
            _state("B", "b4", 96.0),
        ]
        baseline = _portfolio_select(
            rows, FragmentFrontierConfig(portfolio_beam_width=6)
        )
        retained = _portfolio_select(
            rows,
            FragmentFrontierConfig(
                portfolio_beam_width=6, minimum_histories_per_node=3
            ),
        )
        self.assertNotIn(("root", "a3"), [row.path for row in baseline])
        self.assertIn(("root", "a3"), [row.path for row in retained])
        self.assertLessEqual(len(retained), 6)


class EvidenceObservabilityTests(unittest.TestCase):
    @patch("helixatlas_path.evidence_observability.score_artifact_aware_presence")
    @patch("helixatlas_path.evidence_observability.score_residual_path_blocks")
    @patch("helixatlas_path.evidence_observability.observability")
    def test_truth_labels_are_explicitly_evaluation_only(
        self, edge_observability, block_score, artifact_score
    ) -> None:
        edge_observability.return_value = {
            "all_truth_edges_observed": True,
            "truth_edge_observable_fraction": 1.0,
        }
        block_score.return_value = {"rows": [{"sequence": "T" * 20}]}
        artifact_score.return_value = {
            "status": "h1_added",
            "reason": "supported",
            "rows": [{
                "sequence": "T" * 20,
                "eligible": True,
                "artifact_eligible": True,
                "supporting_fragments": 2,
                "maximum_coordinate_fragments": 2,
                "replicated_event_positions": [3],
                "cycle_diverse_event_positions": [3],
            }],
        }
        result = score_truth_evidence_observability(
            [],
            "A" * 20,
            "T" * 20,
            "",
            "",
            ResidualBlockConfig(expected_insert_mean=220),
        )
        self.assertTrue(result["path_observable"])
        self.assertTrue(result["presence_observable"])
        self.assertTrue(result["evaluation_only_truth_injected"])
        self.assertFalse(result["caller_input_allowed"])


if __name__ == "__main__":
    unittest.main()
