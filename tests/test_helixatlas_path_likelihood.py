from __future__ import annotations

import random
import unittest

from helixatlas_path import (
    FragmentLikelihoodConfig,
    PairObservation,
    score_candidate_fair_paths,
)
from pilot import reverse_complement


class CandidateFairLikelihoodTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        rng = random.Random(2026081606)
        cls.major = "".join(rng.choice("ACGT") for _ in range(420))
        replacement = cls.major[185:235].translate(str.maketrans("ACGT", "CGTA"))
        cls.alternate = cls.major[:185] + replacement + cls.major[235:]
        cls.decoy = (
            cls.major[:200]
            + ("A" if cls.major[200] != "A" else "C")
            + cls.major[201:]
        )

    @staticmethod
    def fragments(sequence: str, label: str, starts: list[int]) -> list[PairObservation]:
        return [
            PairObservation(
                f"{label}:{index}",
                sequence[start : start + 150],
                reverse_complement(sequence[start + 180 : start + 330]),
            )
            for index, start in enumerate(starts)
        ]

    def config(self) -> FragmentLikelihoodConfig:
        return FragmentLikelihoodConfig(
            expected_insert_mean=330,
            insert_sd=15,
            sequence_score_scale=6.0,
            geometry_score_weight=0.1,
            minimum_log_bayes_factor=1.0,
            minimum_log_bayes_factor_margin=0.0,
        )

    def test_every_candidate_uses_the_same_fragment_set(self) -> None:
        pairs = self.fragments(self.major, "major", [0, 5, 10, 15, 20, 25, 30, 35])
        pairs += self.fragments(self.alternate, "alternate", [0, 10, 20, 30])
        result = score_candidate_fair_paths(
            pairs, [self.major, self.alternate, self.decoy], self.config()
        )
        self.assertEqual(result["status"], "reconstructed")
        self.assertEqual(result["sequence"], self.alternate)
        self.assertGreaterEqual(result["eligible_fragments"], 4)
        self.assertTrue(
            all(
                row["fragment_contributions"] == result["eligible_fragments"]
                for row in result["rows"]
            )
        )
        self.assertEqual(len(result["fragment_set_digest"]), 64)

    def test_nonmapping_fragments_receive_explicit_geometry_outcomes(self) -> None:
        pairs = self.fragments(self.major, "major", [0, 5, 10, 15, 20, 25, 30, 35])
        pairs += self.fragments(self.alternate, "alternate", [0, 10, 20, 30])
        result = score_candidate_fair_paths(
            pairs, [self.major, self.alternate, self.decoy], self.config()
        )
        for row in result["rows"]:
            self.assertEqual(sum(row["geometry_reasons"].values()), result["eligible_fragments"])

    def test_unbranched_no_target_abstains_before_factor_count(self) -> None:
        pairs = self.fragments(self.major, "major", [0, 5, 10, 15, 20, 25, 30, 35])
        result = score_candidate_fair_paths(pairs, [self.major, self.decoy], self.config())
        self.assertEqual(result["status"], "non_identifiable")
        self.assertEqual(result["reason"], "insufficient_candidate_independent_branch_fragments")
        self.assertIsNone(result["sequence"])

    def test_result_is_deterministic(self) -> None:
        pairs = self.fragments(self.major, "major", [0, 5, 10, 15, 20, 25, 30, 35])
        pairs += self.fragments(self.alternate, "alternate", [0, 10, 20, 30])
        first = score_candidate_fair_paths(
            pairs, [self.major, self.alternate, self.decoy], self.config()
        )
        second = score_candidate_fair_paths(
            pairs, [self.major, self.alternate, self.decoy], self.config()
        )
        self.assertEqual(first, second)

    def test_soft_factor_mode_scores_every_non_dominant_candidate(self) -> None:
        pairs = self.fragments(self.major, "major", [0, 5, 10, 15, 20, 25, 30, 35])
        pairs += self.fragments(self.alternate, "alternate", [0, 10, 20, 30])
        config = FragmentLikelihoodConfig(
            **{
                **self.config().__dict__,
                "hard_factor_filter": False,
                "factor_prior_weight": 1.0,
                "ordered_specific_run_weight": 1.0,
                "shared_transition_vote_weight": 0.5,
            }
        )
        candidates = [self.major, self.alternate, self.decoy]
        result = score_candidate_fair_paths(pairs, candidates, config)
        self.assertEqual(result["alternate_candidate_count"], len(candidates) - 1)
        self.assertEqual({row["sequence"] for row in result["rows"]}, set(candidates[1:]))
        alternate = next(row for row in result["rows"] if row["sequence"] == self.alternate)
        self.assertGreater(alternate["longest_shared_specific_run"], 0)
        self.assertGreaterEqual(alternate["specific_supporting_fragments"], 2)
        self.assertGreater(alternate["shared_transition_vote_bonus"], 0)
        self.assertEqual(alternate["fragment_contributions"], result["eligible_fragments"])


if __name__ == "__main__":
    unittest.main()
