from __future__ import annotations

import random
import unittest

from helixatlas_path import (
    PathLanguage,
    PathletLikelihoodFactor,
    PathletLikelihoodPlugin,
    PathletPotential,
    measure_offset_contraction,
)


DNA = "ACGT"


class OffsetContractionTests(unittest.TestCase):
    @staticmethod
    def _potential(start_min: int, start_max: int, sequence: str) -> PathletPotential:
        return PathletPotential(
            start_min=start_min,
            start_max=start_max,
            base_log_potentials=tuple(
                tuple(0.0 if base == selected else -8.0 for base in DNA)
                for selected in sequence
            ),
            log_bayes_vs_major=8.0 * len(sequence),
            base_event_count=len(sequence),
            maximum_cycle_window_fraction=0.25,
            consensus_sha256=f"{start_min}:{start_max}:{sequence}",
        )

    @staticmethod
    def _factor(
        factor_id: str,
        source_id: str,
        potential: PathletPotential,
    ) -> PathletLikelihoodFactor:
        return PathletLikelihoodFactor(
            constraint_id=factor_id,
            source_ids=(source_id,),
            alternatives=(potential,),
            null_log_weight=-20.0,
            payload_sha256=f"payload:{factor_id}",
        )

    @staticmethod
    def _language(
        path_length: int, factors: list[PathletLikelihoodFactor]
    ) -> PathLanguage:
        language, _ = PathletLikelihoodPlugin(
            "contraction", tuple(factors)
        ).apply(PathLanguage.unconstrained(path_length))
        return language

    def _overlapping(self, truth: str):
        factors = [
            self._factor(
                "left", "molecule:left",
                self._potential(4, 8, truth[4:22]),
            ),
            self._factor(
                "right", "molecule:right",
                self._potential(12, 16, truth[16:34]),
            ),
        ]
        return self._language(40, factors)

    def test_aperiodic_overlap_contracts_25_offsets_to_one(self) -> None:
        rng = random.Random(17)
        truth = "".join(rng.choice(DNA) for _ in range(40))

        result = measure_offset_contraction(self._overlapping(truth))

        self.assertEqual(result.audit["standalone_state_product"], 25)
        self.assertEqual(result.audit["joint_factorized_states"], 1)
        self.assertEqual(result.audit["joint_to_standalone_ratio"], 0.04)
        self.assertTrue(result.equivalence.accepts(truth))
        self.assertEqual(
            sum(len(values) == 1 for values in result.equivalence.marginal_allowed_bases),
            30,
        )

    def test_periodic_overlap_preserves_theoretical_multi_explanation(self) -> None:
        period_four = measure_offset_contraction(self._overlapping("ACGT" * 10))
        period_one = measure_offset_contraction(self._overlapping("A" * 40))

        self.assertEqual(period_four.audit["joint_factorized_states"], 7)
        self.assertGreater(period_four.audit["joint_factorized_states"], 1)
        self.assertEqual(period_one.audit["joint_factorized_states"], 25)
        self.assertEqual(period_one.audit["joint_to_standalone_ratio"], 1.0)
        self.assertIsNone(period_four.equivalence.exact_sequence)
        self.assertIsNone(period_one.equivalence.exact_sequence)

    def test_disjoint_factors_keep_the_cartesian_product(self) -> None:
        rng = random.Random(23)
        truth = "".join(rng.choice(DNA) for _ in range(50))
        factors = [
            self._factor(
                "left", "molecule:left",
                self._potential(4, 8, truth[4:22]),
            ),
            self._factor(
                "right", "molecule:right",
                self._potential(26, 30, truth[26:44]),
            ),
        ]

        result = measure_offset_contraction(self._language(50, factors))

        self.assertEqual(result.audit["component_count"], 2)
        self.assertEqual(result.audit["standalone_state_product"], 25)
        self.assertEqual(result.audit["joint_factorized_states"], 25)
        self.assertFalse(result.audit["contracted"])
        self.assertTrue(result.equivalence.accepts(truth))

    def test_incompatible_donor_expands_to_two_null_explanations(self) -> None:
        rng = random.Random(31)
        truth = "".join(rng.choice(DNA) for _ in range(40))
        donor = "".join(rng.choice(DNA) for _ in range(40))
        factors = [
            self._factor(
                "truth", "molecule:truth",
                self._potential(4, 4, truth[4:22]),
            ),
            self._factor(
                "donor", "molecule:donor",
                self._potential(12, 12, donor[12:30]),
            ),
        ]

        result = measure_offset_contraction(self._language(40, factors))

        self.assertTrue(result.audit["expanded_by_conflict"])
        self.assertEqual(result.audit["joint_factorized_states"], 2)
        self.assertEqual(
            set(result.equivalence.components[0].retained_null_factor_ids),
            {"truth", "donor"},
        )
        self.assertTrue(result.equivalence.accepts(truth))
        self.assertTrue(result.equivalence.accepts(donor))
        self.assertIsNone(result.equivalence.exact_sequence)


if __name__ == "__main__":
    unittest.main()
