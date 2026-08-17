from __future__ import annotations

import unittest
import random

from helixatlas_path import (
    PairObservation,
    RepeatStateConfig,
    candidate_event_evidence,
    collapse_repeat_explanations,
    copy_number_posterior,
    denoise_sphere_frontier,
    find_tandem_repeat,
)


def pair(pair_id: str, sequence: str, quality: str = "I") -> PairObservation:
    return PairObservation(pair_id, sequence, "", quality * len(sequence), "")


class RepeatStateTests(unittest.TestCase):
    def setUp(self) -> None:
        rng = random.Random(20260818)
        self.center = "".join(rng.choice("ACGT") for _ in range(80))
        self.position = 40
        values = list(self.center)
        values[self.position] = "A" if values[self.position] != "A" else "C"
        self.candidate = "".join(values)
        self.config = RepeatStateConfig(event_kmer=21, minimum_error_log_surprisal=4.0)

    def test_singleton_error_is_not_a_new_event(self) -> None:
        evidence = candidate_event_evidence(
            [pair("error:1", self.candidate)], self.center, self.candidate, self.config
        )
        self.assertEqual(len(evidence), 1)
        self.assertEqual(evidence[0]["independent_candidate_fragments"], 1)
        self.assertFalse(evidence[0]["retained"])

    def test_replicated_high_quality_event_is_retained(self) -> None:
        evidence = candidate_event_evidence(
            [pair("variant:1", self.candidate), pair("variant:2", self.candidate)],
            self.center,
            self.candidate,
            self.config,
        )
        self.assertEqual(evidence[0]["independent_candidate_fragments"], 2)
        self.assertTrue(evidence[0]["retained"])

    def test_frontier_collapses_singleton_induced_linear_paths(self) -> None:
        rows = [
            {"sequence": self.center, "edge_score": 10.0, "paired_rank": 2, "paired_score_posterior": 0.2},
            {"sequence": self.candidate, "edge_score": 9.0, "paired_rank": 1, "paired_score_posterior": 0.8},
        ]
        result = denoise_sphere_frontier(
            [pair("error:1", self.candidate)], rows, self.config
        )
        self.assertEqual(result["class_count"], 1)
        self.assertEqual(result["classes"][0]["member_count"], 2)
        self.assertEqual(result["classes"][0]["representative_sequence"], self.center)

    def test_repeat_detector_returns_longest_exact_run(self) -> None:
        sequence = "GATTACA" * 4 + "CTAGGTCATA" * 5 + "CGCGAT" * 3
        repeat = find_tandem_repeat(sequence)
        self.assertIsNotNone(repeat)
        rotations = {
            "CTAGGTCATA"[index:] + "CTAGGTCATA"[:index]
            for index in range(10)
        }
        self.assertEqual((repeat["motif_bases"], repeat["copies"]), (10, 5))
        self.assertIn(repeat["motif"], rotations)

    def test_copy_flow_can_be_unique_or_bounded(self) -> None:
        unique = copy_number_posterior(
            boundary_depth=100.0,
            cycle_kmer_mass=3000,
            motif_bases=10,
            kmer=21,
            config=RepeatStateConfig(flow_overdispersion=0.001),
        )
        self.assertEqual(unique["maximum_posterior_copy_number"], 5)
        self.assertEqual(unique["credible_copy_numbers"], [5])
        bounded = copy_number_posterior(
            boundary_depth=1.0,
            cycle_kmer_mass=30,
            motif_bases=10,
            kmer=21,
            config=RepeatStateConfig(flow_overdispersion=1.0),
        )
        self.assertIn(5, bounded["credible_copy_numbers"])
        self.assertGreater(len(bounded["credible_copy_numbers"]), 1)

    def test_observationally_identical_paths_remain_multi_explanation(self) -> None:
        common = {
            "entry": "ENTRY",
            "exit": "EXIT",
            "repeat_family": "ACGT",
            "credible_copy_numbers": [4, 5, 6],
            "denoised_event_signature": ["repeat-present"],
            "length_evidence_signature": ["unspanned"],
        }
        result = collapse_repeat_explanations([
            {**common, "sequence": "AAAACGTACGTCCCC", "posterior": 0.55},
            {**common, "sequence": "AAAACGTACGTGGGG", "posterior": 0.45},
        ])
        self.assertEqual(result["status"], "multi_explanation")
        self.assertEqual((result["class_count"], result["classes"][0]["member_count"]), (1, 2))
        self.assertAlmostEqual(result["classes"][0]["posterior_mass"], 1.0)


if __name__ == "__main__":
    unittest.main()
