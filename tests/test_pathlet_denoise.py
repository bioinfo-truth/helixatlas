from __future__ import annotations

import random
import unittest

from helixatlas_path import (
    PairObservation,
    PathLanguage,
    PathletDenoiseConfig,
    apply_constraint_plugins,
    discover_quality_aware_pathlet_factors,
)
from pilot import reverse_complement


class QualityAwarePathletDenoiseTests(unittest.TestCase):
    def setUp(self) -> None:
        rng = random.Random(17)
        self.major = "".join(rng.choice("ACGT") for _ in range(400))
        alternate = list(self.major)
        for position in (120, 122, 124, 126, 128, 130, 132, 134):
            alternate[position] = next(
                base for base in "ACGT" if base != alternate[position]
            )
        self.alternate = "".join(alternate)
        self.path_start = 60
        self.path_end = 220

    @staticmethod
    def _pair(pair_id: str, sequence: str, start: int, quality: str) -> PairObservation:
        fragment = sequence[start : start + 180]
        return PairObservation(
            pair_id,
            fragment[:100],
            reverse_complement(fragment[-100:]),
            quality * 100,
            quality * 100,
        )

    def _pairs(self, sequence: str, quality: str = "I") -> list[PairObservation]:
        return [
            self._pair("fragment:1", sequence, 40, quality),
            self._pair("fragment:2", sequence, 50, quality),
        ]

    def test_independent_high_quality_overlaps_create_truth_favoring_soft_factor(self) -> None:
        pairs = self._pairs(self.alternate)
        discovery = discover_quality_aware_pathlet_factors(
            pairs,
            self.major,
            self.path_start,
            self.path_end,
            PathletDenoiseConfig(expected_insert_mean=180),
            "test",
        )
        self.assertEqual(discovery.audit["status"], "soft_factors_emitted")
        self.assertEqual(discovery.audit["factor_count"], 1)
        self.assertEqual(discovery.audit["reference_candidate_count"], 0)

        initial = PathLanguage.unconstrained(self.path_end - self.path_start)
        language, results = apply_constraint_plugins(initial, (discovery.plugin,))
        self.assertEqual(language.membership_sha256, initial.membership_sha256)
        self.assertFalse(results[0].membership_changed)
        self.assertTrue(results[0].state_changed)
        truth = self.alternate[self.path_start : self.path_end]
        major = self.major[self.path_start : self.path_end]
        self.assertGreater(
            language.sequence_log_weight(truth),
            language.sequence_log_weight(major),
        )

    def test_major_only_and_low_quality_disagreements_do_not_emit(self) -> None:
        major = discover_quality_aware_pathlet_factors(
            self._pairs(self.major), self.major, self.path_start, self.path_end,
            PathletDenoiseConfig(expected_insert_mean=180),
        )
        low_quality = discover_quality_aware_pathlet_factors(
            self._pairs(self.alternate, '"'),
            self.major,
            self.path_start,
            self.path_end,
            PathletDenoiseConfig(expected_insert_mean=180),
        )
        self.assertEqual(major.audit["status"], "no_quality_pathlet_factor")
        self.assertIsNone(major.plugin)
        self.assertEqual(
            low_quality.audit["status"], "no_quality_pathlet_factor"
        )

    def test_search_is_deterministic_idempotent_and_duplicate_aware(self) -> None:
        pairs = self._pairs(self.alternate)
        config = PathletDenoiseConfig(expected_insert_mean=180)
        first = discover_quality_aware_pathlet_factors(
            pairs, self.major, self.path_start, self.path_end, config, "test"
        )
        reversed_result = discover_quality_aware_pathlet_factors(
            list(reversed(pairs)), self.major, self.path_start, self.path_end,
            config, "test",
        )
        self.assertEqual(first.audit, reversed_result.audit)
        self.assertEqual(first.plugin, reversed_result.plugin)

        initial = PathLanguage.unconstrained(self.path_end - self.path_start)
        once, _ = apply_constraint_plugins(initial, (first.plugin,))
        twice, replay = apply_constraint_plugins(once, (first.plugin,))
        self.assertEqual(once.state_sha256, twice.state_sha256)
        self.assertFalse(replay[0].state_changed)

        duplicate = PairObservation(
            "duplicate", pairs[0].r1, pairs[0].r2, pairs[0].q1, pairs[0].q2
        )
        collapsed = discover_quality_aware_pathlet_factors(
            [pairs[0], duplicate], self.major, self.path_start, self.path_end,
            config,
        )
        self.assertEqual(collapsed.audit["duplicates"]["effective_molecules"], 1)
        self.assertIsNone(collapsed.plugin)

    def test_connected_pairwise_proposals_do_not_double_count_a_molecule(self) -> None:
        pairs = self._pairs(self.alternate)
        pairs.append(self._pair("fragment:3", self.alternate, 60, "I"))
        discovery = discover_quality_aware_pathlet_factors(
            pairs,
            self.major,
            self.path_start,
            self.path_end,
            PathletDenoiseConfig(expected_insert_mean=180),
        )

        self.assertEqual(discovery.audit["factor_count"], 1)
        self.assertEqual(len(discovery.plugin.factors[0].source_ids), 3)

    def test_raw_offsets_collapse_before_bound_without_rank_pruning(self) -> None:
        discovery = discover_quality_aware_pathlet_factors(
            self._pairs(self.alternate),
            self.major,
            self.path_start,
            self.path_end,
            PathletDenoiseConfig(
                expected_insert_mean=180,
                seed_kmer=7,
                minimum_seed_votes=1,
                maximum_offsets_per_read_pair=1,
            ),
        )
        self.assertEqual(discovery.audit["status"], "soft_factors_emitted")
        self.assertGreater(
            discovery.audit["raw_offset_states"],
            discovery.audit["collapsed_offset_states"],
        )
        self.assertEqual(discovery.audit["offset_equivalence_collapsed"], 7)
        self.assertIsNotNone(discovery.plugin)


if __name__ == "__main__":
    unittest.main()
