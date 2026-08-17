from __future__ import annotations

import random
import unittest

from helixatlas_path import (
    FragmentLikelihoodConfig,
    PairObservation,
    compare_candidate_edge_evidence,
)
from pilot import reverse_complement


class CandidateEdgeAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        rng = random.Random(2026081703)
        cls.major = "".join(rng.choice("ACGT") for _ in range(620))
        alternate_block = cls.major[230:270].translate(str.maketrans("ACGT", "CGTA"))
        competitor_block = cls.major[230:270].translate(str.maketrans("ACGT", "GTAC"))
        cls.alternate = cls.major[:230] + alternate_block + cls.major[270:]
        cls.competitor = cls.major[:230] + competitor_block + cls.major[270:]

    @staticmethod
    def fragments(sequence: str, starts: list[int]) -> list[PairObservation]:
        return [
            PairObservation(
                f"fragment:{index}",
                sequence[start : start + 150],
                reverse_complement(sequence[start + 270 : start + 420]),
                "I" * 150,
                "I" * 150,
            )
            for index, start in enumerate(starts)
        ]

    def config(self) -> FragmentLikelihoodConfig:
        return FragmentLikelihoodConfig(expected_insert_mean=420, insert_sd=15)

    def test_observed_exclusive_edges_favor_supported_path(self) -> None:
        result = compare_candidate_edge_evidence(
            self.fragments(self.alternate, [80, 90, 100]),
            self.alternate,
            self.competitor,
            self.config(),
        )
        self.assertTrue(result["edge_separable"])
        self.assertTrue(result["first_favored"])
        self.assertGreater(result["first_edge_support_mass"], 0)
        self.assertEqual(result["second_edge_support_mass"], 0)
        self.assertGreater(
            result["levels"]["directed_edges"]["first"]["replicated_exclusive_tokens"],
            0,
        )

    def test_unobserved_difference_is_edge_equivalent(self) -> None:
        result = compare_candidate_edge_evidence(
            self.fragments(self.major, [0, 10]),
            self.alternate,
            self.competitor,
            self.config(),
        )
        self.assertFalse(result["edge_separable"])
        self.assertEqual(result["first_edge_support_mass"], 0)
        self.assertEqual(result["second_edge_support_mass"], 0)

    def test_result_is_deterministic(self) -> None:
        pairs = self.fragments(self.alternate, [80, 90, 100])
        first = compare_candidate_edge_evidence(
            pairs, self.alternate, self.competitor, self.config()
        )
        second = compare_candidate_edge_evidence(
            pairs, self.alternate, self.competitor, self.config()
        )
        self.assertEqual(first, second)


if __name__ == "__main__":
    unittest.main()
