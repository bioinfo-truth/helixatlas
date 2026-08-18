from __future__ import annotations

import unittest

from helixatlas_path import PairObservation, ResidualBlockConfig, score_residual_path_blocks


class ResidualBlockTests(unittest.TestCase):
    def setUp(self) -> None:
        self.major = "ACGT" * 20
        self.config = ResidualBlockConfig(expected_insert_mean=80, path_edges=60)

    def _candidate(self, positions: tuple[int, ...]) -> str:
        values = list(self.major)
        for position in positions:
            values[position] = next(base for base in "ACGT" if base != values[position])
        return "".join(values)

    def _score(self, pairs: list[PairObservation], candidate: str) -> dict:
        return score_residual_path_blocks(
            pairs,
            self.major,
            [{"sequence": candidate}],
            "",
            "",
            self.config,
        )

    def test_one_fragment_with_three_coherent_events_supports_h1(self) -> None:
        candidate = self._candidate((30, 34, 38))
        result = self._score([
            PairObservation("fragment:1", candidate, "", "I" * len(candidate), "")
        ], candidate)
        self.assertEqual(result["status"], "h1_added")
        self.assertEqual(result["rows"][0]["maximum_fragment_events"], 3)
        gain = result["rows"][0]["fragment_evidence"][0]["positive_cycle_log_gain"]
        self.assertEqual(set(gain), {30, 34, 38})
        self.assertGreater(sum(gain.values()), 0.0)

    def test_one_fragment_single_event_remains_h0(self) -> None:
        candidate = self._candidate((34,))
        result = self._score([
            PairObservation("fragment:1", candidate, "", "I" * len(candidate), "")
        ], candidate)
        self.assertEqual(result["status"], "h0_sufficient")

    def test_two_distinct_fragments_replicate_one_event(self) -> None:
        candidate = self._candidate((34,))
        result = self._score([
            PairObservation("fragment:1", candidate[10:70], "", "I" * 60, ""),
            PairObservation("fragment:2", candidate[20:80], "", "I" * 60, ""),
        ], candidate)
        self.assertEqual(result["status"], "h1_added")
        self.assertEqual(result["rows"][0]["supporting_fragments"], 2)

    def test_exact_duplicate_support_is_identity_ambiguous(self) -> None:
        candidate = self._candidate((34,))
        duplicate = PairObservation("fragment:1", candidate, "", "I" * len(candidate), "")
        result = self._score([
            duplicate,
            PairObservation("fragment:2", duplicate.r1, duplicate.r2, duplicate.q1, duplicate.q2),
        ], candidate)
        self.assertEqual(result["status"], "molecule_identity_ambiguous")
        self.assertEqual(result["duplicates"]["effective_molecules"], 1)

    def test_empty_frontier_abstains(self) -> None:
        result = score_residual_path_blocks(
            [], self.major, [], "", "", self.config
        )
        self.assertEqual(result["status"], "non_identifiable")


if __name__ == "__main__":
    unittest.main()
