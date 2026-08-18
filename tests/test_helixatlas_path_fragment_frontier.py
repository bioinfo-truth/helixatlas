from __future__ import annotations

import random
import unittest
from collections import Counter

from helixatlas_path import (
    FragmentFrontierConfig,
    PairObservation,
    ResidualPathConfig,
    propose_fragment_aware_frontier,
)
from pilot import reverse_complement
from helixatlas_path.fragment_frontier import _FragmentState, _evidence_progress_order


def _fragments(sequence: str, prefix: str, copies: int) -> list[PairObservation]:
    rows = []
    for copy in range(copies):
        for index, start in enumerate(range(10, 91, 20)):
            first = sequence[start : start + 70]
            second = sequence[start + 70 : start + 140]
            rows.append(PairObservation(
                f"{prefix}:{copy}:{index}", first, reverse_complement(second),
                "I" * len(first), "I" * len(second),
            ))
    return rows


class FragmentAwareFrontierTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        rng = random.Random(20260819)
        cls.major = "".join(rng.choice("ACGT") for _ in range(240))
        values = list(cls.major)
        for position in (105, 112, 145):
            values[position] = next(base for base in "ACGT" if base != values[position])
        cls.alternate = "".join(values)
        cls.pairs = _fragments(cls.major, "major", 3) + _fragments(cls.alternate, "alt", 2)
        cls.entrance = cls.major[40:60]
        cls.exit_node = cls.major[180:200]
        cls.residual = ResidualPathConfig(path_edges=140, beam_width=128)
        cls.frontier = FragmentFrontierConfig(portfolio_beam_width=128, maximum_paths=32)

    def test_fragment_portfolio_recovers_observed_alternate_path(self) -> None:
        result = propose_fragment_aware_frontier(
            self.pairs, self.entrance, self.exit_node, self.residual, self.frontier
        )
        truth = self.alternate[40:200]
        self.assertIn(truth, [row["sequence"] for row in result["rows"]])
        self.assertLessEqual(result["portfolio_peak_states"], 128)
        self.assertEqual(result["reference_candidate_count"], 0)

    def test_pair_identifier_renaming_preserves_path_set(self) -> None:
        renamed = [
            PairObservation(f"opaque:{index}", row.r1, row.r2, row.q1, row.q2)
            for index, row in enumerate(reversed(self.pairs))
        ]
        first = propose_fragment_aware_frontier(
            self.pairs, self.entrance, self.exit_node, self.residual, self.frontier
        )
        second = propose_fragment_aware_frontier(
            renamed, self.entrance, self.exit_node, self.residual, self.frontier
        )
        self.assertEqual(
            {row["sequence"] for row in first["rows"]},
            {row["sequence"] for row in second["rows"]},
        )

    def test_empty_graph_abstains(self) -> None:
        result = propose_fragment_aware_frontier(
            [], self.entrance, self.exit_node, self.residual, self.frontier
        )
        self.assertEqual(result["status"], "non_identifiable")

    def test_evidence_signature_keeps_distinct_mate_progress_vectors(self) -> None:
        def state(path: tuple[str, ...]) -> _FragmentState:
            return _FragmentState(
                node="ZZ", path=path, edge_score=1.0, coherence_score=0.0,
                node_visits=Counter(path), edge_visits=Counter(),
                recent_fragments=frozenset(), route_fragments=frozenset(),
                last_specific=False, specific_edges=0,
            )

        first = state(("AA", "AB", "ZZ"))
        second = state(("AA", "AC", "ZZ"))
        config = FragmentFrontierConfig(evidence_class_traces=((
            (("AA", "AB"),), (("AA", "AC"),)
        ),))
        retained = _evidence_progress_order([first, second], config)
        self.assertEqual({row.path for row in retained}, {first.path, second.path})


if __name__ == "__main__":
    unittest.main()
