from __future__ import annotations

import random
import unittest

import numpy as np

from helixatlas_path import (
    FragmentLikelihoodConfig,
    PairObservation,
    score_candidate_fair_paths,
)
from helixatlas_path.likelihood import (
    _candidate_kmer_positions,
    _common_scoring_flanks,
    _conditional_fragment_scores,
    _joint_fragment_score,
    _joint_interval_votes,
    _relative_linkage_scores,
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

    def test_joint_mate_placement_prefers_the_physical_insert(self) -> None:
        rng = random.Random(2026081609)
        left = "".join(rng.choice("ACGT") for _ in range(150))
        middle = "".join(rng.choice("ACGT") for _ in range(180))
        right = "".join(rng.choice("ACGT") for _ in range(150))
        candidate = left + middle + right
        pair = PairObservation("joint", left, reverse_complement(right), "I" * 150, "I" * 150)
        config = FragmentLikelihoodConfig(
            expected_insert_mean=480,
            insert_sd=15,
            joint_pair_likelihood_weight=1.0,
        )
        score, reason, profile = _joint_fragment_score(
            candidate,
            _candidate_kmer_positions(candidate, config.mapping_kmer),
            pair,
            config,
        )
        self.assertEqual(reason, "compatible")
        self.assertIsNotNone(profile)
        self.assertEqual(profile.insert, 480)
        self.assertAlmostEqual(profile.insert_z, 0.0)

        shorter = left + middle[:100] + right
        wrong_score, wrong_reason, wrong_profile = _joint_fragment_score(
            shorter,
            _candidate_kmer_positions(shorter, config.mapping_kmer),
            pair,
            config,
        )
        self.assertEqual(wrong_reason, "insert_outlier")
        self.assertIsNotNone(wrong_profile)
        self.assertGreater(score, wrong_score)

    def test_joint_interval_vote_links_two_specific_branch_blocks(self) -> None:
        rng = random.Random(2026081610)
        major = "".join(rng.choice("ACGT") for _ in range(600))
        first = major[125:170].translate(str.maketrans("ACGT", "CGTA"))
        second = major[405:450].translate(str.maketrans("ACGT", "GTAC"))
        alternate = major[:125] + first + major[170:405] + second + major[450:]
        config = FragmentLikelihoodConfig(
            expected_insert_mean=430,
            insert_sd=15,
            joint_pair_likelihood_weight=1.0,
            joint_interval_vote_weight=1.0,
        )
        pairs = []
        profiles = {}
        positions = _candidate_kmer_positions(alternate, config.mapping_kmer)
        for index, start in enumerate((80, 85, 90, 95)):
            right_start = start + 280
            pair = PairObservation(
                f"phase:{index}",
                alternate[start : start + 150],
                reverse_complement(alternate[right_start : right_start + 150]),
                "I" * 150,
                "I" * 150,
            )
            pairs.append(pair)
            _, reason, profile = _joint_fragment_score(alternate, positions, pair, config)
            self.assertEqual(reason, "compatible")
            self.assertIsNotNone(profile)
            profiles[pair.pair_id] = profile
        scores, bonus, diagnostics = _joint_interval_votes(
            alternate,
            [major],
            {pair.pair_id: pair for pair in pairs},
            tuple(pair.pair_id for pair in pairs),
            profiles,
            config,
        )
        self.assertTrue(all(value > 0 for value in scores))
        self.assertEqual(diagnostics["joint_interval_two_sided_fragments"], 4)
        self.assertGreaterEqual(diagnostics["shared_block_transitions"], 1)
        self.assertGreater(bonus, 0)

    def test_common_scoring_flanks_are_candidate_independent(self) -> None:
        rng = random.Random(2026081612)
        full = "".join(rng.choice("ACGT") for _ in range(600))
        candidate = full[120:480]
        mutated = candidate[:180] + candidate[180:220].translate(
            str.maketrans("ACGT", "CGTA")
        ) + candidate[220:]
        pairs = []
        for start in range(0, 451, 25):
            read = full[start : start + 150]
            for replicate in range(2):
                pairs.append(
                    PairObservation(
                        f"tile:{start}:{replicate}", read, reverse_complement(read)
                    )
                )
        config = FragmentLikelihoodConfig(scoring_flank_bases=120)
        left, right = _common_scoring_flanks(pairs, [candidate, mutated], config)
        self.assertEqual(left, full[:120])
        self.assertEqual(right, full[480:])

    def test_conditional_linkage_removes_additive_mate_alignment(self) -> None:
        rng = random.Random(2026081613)
        candidate = "".join(rng.choice("ACGT") for _ in range(600))
        correct = PairObservation(
            "correct",
            candidate[20:170],
            reverse_complement(candidate[350:500]),
            "I" * 150,
            "I" * 150,
        )
        broken = PairObservation(
            "broken",
            candidate[20:170],
            reverse_complement(candidate[250:400]),
            "I" * 150,
            "I" * 150,
        )
        config = FragmentLikelihoodConfig(
            expected_insert_mean=480,
            insert_sd=15,
            marginal_mate_alignment_weight=2.0,
            conditional_linkage_weight=2.0,
        )
        positions = _candidate_kmer_positions(candidate, config.mapping_kmer)
        correct_marginal, correct_linkage, correct_reason, _ = _conditional_fragment_scores(
            candidate, positions, correct, config
        )
        broken_marginal, broken_linkage, broken_reason, _ = _conditional_fragment_scores(
            candidate, positions, broken, config
        )
        self.assertAlmostEqual(correct_marginal, broken_marginal)
        self.assertEqual(correct_reason, "compatible")
        self.assertEqual(broken_reason, "insert_outlier")
        self.assertGreater(correct_linkage, broken_linkage)

    def test_relative_linkage_requires_replicated_candidate_advantage(self) -> None:
        config = FragmentLikelihoodConfig(
            relative_linkage_weight=1.0,
            minimum_positive_relative_linkage_fragments=2,
            relative_linkage_clip=1.0,
        )
        major = np.asarray([0.0, 0.1, 0.2, 0.3])
        coherent = np.asarray([0.8, 0.7, 0.0, 0.1])
        scores, support, passed, mean = _relative_linkage_scores(coherent, major, config)
        self.assertEqual(support, 2)
        self.assertTrue(passed)
        self.assertGreater(scores[0], 0)
        self.assertGreater(mean, 0)

        singleton = np.asarray([0.8, 0.0, 0.0, 0.0])
        scores, support, passed, _ = _relative_linkage_scores(singleton, major, config)
        self.assertEqual(support, 1)
        self.assertFalse(passed)
        self.assertTrue(np.all(scores <= 0))


if __name__ == "__main__":
    unittest.main()
