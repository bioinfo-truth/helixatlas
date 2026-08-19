from __future__ import annotations

import itertools
import unittest

from helixatlas_path import (
    BaseConstraintPlugin,
    JointEquivalenceConfig,
    PathLanguage,
    PathletLikelihoodFactor,
    PathletLikelihoodPlugin,
    PathletPotential,
    ReferencePathPlugin,
    apply_constraint_plugins,
    infer_joint_path_equivalence,
)


class JointPathEquivalenceTests(unittest.TestCase):
    @staticmethod
    def _potential(
        start_min: int,
        start_max: int,
        sequence: str,
        mismatch: float = -10.0,
    ) -> PathletPotential:
        rows = []
        for selected in sequence:
            rows.append(tuple(
                0.0 if base == selected else mismatch for base in "ACGT"
            ))
        return PathletPotential(
            start_min=start_min,
            start_max=start_max,
            base_log_potentials=tuple(rows),
            log_bayes_vs_major=abs(mismatch) * len(sequence),
            base_event_count=len(sequence),
            maximum_cycle_window_fraction=0.25,
            consensus_sha256=f"{start_min}:{start_max}:{sequence}",
        )

    def _factor(
        self,
        factor_id: str,
        source_id: str,
        potential: PathletPotential,
        null: float = -5.0,
    ) -> PathletLikelihoodFactor:
        return PathletLikelihoodFactor(
            constraint_id=factor_id,
            source_ids=(source_id,),
            alternatives=(potential,),
            null_log_weight=null,
            payload_sha256=f"payload:{factor_id}",
        )

    @staticmethod
    def _language(*factors: PathletLikelihoodFactor) -> PathLanguage:
        initial = PathLanguage.unconstrained(8)
        plugin = PathletLikelihoodPlugin("soft", tuple(factors))
        language, _ = apply_constraint_plugins(initial, (plugin,))
        return language

    def test_disjoint_factors_form_an_implicit_cartesian_product(self) -> None:
        first = self._factor("f1", "m1", self._potential(1, 1, "CC"))
        second = self._factor("f2", "m2", self._potential(5, 5, "GG"))
        language = self._language(first, second)

        result = infer_joint_path_equivalence(language)

        self.assertEqual(result.status, "factorized_path_equivalence")
        self.assertEqual(len(result.components), 2)
        self.assertEqual(result.factorized_state_count, 1)
        self.assertEqual(result.gain_over_all_null, 10.0)
        self.assertTrue(result.accepts("ACC AAGG A".replace(" ", "")))
        self.assertFalse(result.accepts("AAAAAAAA"))
        self.assertEqual(result.marginal_allowed_bases[1:3], ("C", "C"))
        self.assertEqual(result.marginal_allowed_bases[5:7], ("G", "G"))

    def test_conflict_uses_the_weaker_factors_null_explanation(self) -> None:
        strong = self._factor(
            "strong", "m1", self._potential(2, 2, "C"), null=-10.0
        )
        weak = self._factor(
            "weak", "m2", self._potential(2, 2, "G"), null=-1.0
        )
        result = infer_joint_path_equivalence(self._language(strong, weak))

        self.assertEqual(len(result.components), 1)
        component = result.components[0]
        self.assertEqual(component.optimal_log_weight, -1.0)
        self.assertEqual(component.retained_null_factor_ids, ("weak",))
        self.assertEqual(component.marginal_allowed_bases[0], "C")
        self.assertTrue(result.accepts("AACAAAAA"))
        self.assertFalse(result.accepts("AAGAAAAA"))

    def test_tied_start_offsets_remain_an_explicit_range(self) -> None:
        factor = self._factor(
            "offset", "m1", self._potential(1, 3, "CC")
        )
        result = infer_joint_path_equivalence(self._language(factor))
        component = result.components[0]

        self.assertEqual(component.retained_state_count, 3)
        self.assertEqual(len(component.retained_hypotheses), 1)
        self.assertEqual(
            component.retained_hypotheses[0]["retained_start_ranges"],
            {"offset": [[1, 4]]},
        )
        self.assertTrue(result.accepts("ACCAAAAA"))
        self.assertTrue(result.accepts("AAACCAAA"))
        self.assertFalse(result.accepts("AAAAAAAA"))

    def test_hard_membership_can_make_null_the_minimal_explanation(self) -> None:
        factor = self._factor(
            "conflict", "m1", self._potential(2, 2, "C"), null=-2.0
        )
        language = self._language(factor)
        hard = BaseConstraintPlugin(
            "hard", ("ACGT", "ACGT", "A", *("ACGT" for _ in range(5)))
        )
        language, _ = apply_constraint_plugins(language, (hard,))

        result = infer_joint_path_equivalence(language)

        self.assertEqual(result.components[0].retained_null_factor_ids, ("conflict",))
        self.assertEqual(result.gain_over_all_null, 0.0)
        self.assertTrue(result.accepts("AAAAAAAA"))

    def test_reused_molecule_is_rejected_instead_of_double_counted(self) -> None:
        first = self._factor("f1", "same", self._potential(1, 1, "C"))
        second = self._factor("f2", "same", self._potential(5, 5, "G"))
        result = infer_joint_path_equivalence(self._language(first, second))

        self.assertEqual(result.status, "invalid_evidence_graph")
        self.assertEqual(
            result.reason,
            "source_molecule_reused_across_independent_factors",
        )

    def test_resource_bound_abstains_without_rank_pruning(self) -> None:
        factor = self._factor("f1", "m1", self._potential(1, 1, "C"))
        result = infer_joint_path_equivalence(
            self._language(factor),
            JointEquivalenceConfig(
                maximum_choice_combinations_per_component=1
            ),
        )

        self.assertEqual(result.status, "resource_bound_exceeded")
        self.assertEqual(result.reason, "component_choice_bound_exceeded")
        self.assertFalse(result.audit["rank_pruning_used"])

    def test_factor_order_is_semantically_invariant(self) -> None:
        first = self._factor("f1", "m1", self._potential(1, 1, "C"))
        second = self._factor("f2", "m2", self._potential(5, 5, "G"))
        forward = infer_joint_path_equivalence(
            self._language(first, second)
        ).to_dict()
        reverse = infer_joint_path_equivalence(
            self._language(second, first)
        ).to_dict()
        self.assertEqual(forward, reverse)

    def test_closed_reference_paths_are_scored_exactly(self) -> None:
        factor = self._factor("f1", "m1", self._potential(1, 1, "C"))
        language = self._language(factor)
        references = ReferencePathPlugin(
            "reference", ("ACAAAAAA", "AGAAAAAA"), mode="closed_world"
        )
        language, _ = apply_constraint_plugins(language, (references,))

        result = infer_joint_path_equivalence(language)

        self.assertEqual(result.status, "closed_reference_equivalence")
        self.assertTrue(result.accepts("ACAAAAAA"))
        self.assertFalse(result.accepts("AGAAAAAA"))

    def test_vectorized_two_factor_solver_matches_brute_force_language(self) -> None:
        first = PathletLikelihoodFactor(
            constraint_id="first",
            source_ids=("m1",),
            alternatives=(
                self._potential(0, 2, "CG", mismatch=-3.0),
                self._potential(1, 1, "TT", mismatch=-2.0),
            ),
            null_log_weight=-4.0,
        )
        second = PathletLikelihoodFactor(
            constraint_id="second",
            source_ids=("m2",),
            alternatives=(self._potential(1, 3, "GA", mismatch=-2.5),),
            null_log_weight=-3.0,
        )
        base = PathLanguage.unconstrained(5)
        language, _ = PathletLikelihoodPlugin(
            "two-factor", (first, second)
        ).apply(base)
        config = JointEquivalenceConfig(maximum_component_log_weight_drop=1.5)

        result = infer_joint_path_equivalence(language, config)
        sequences = tuple(map("".join, itertools.product("ACGT", repeat=5)))
        scores = {sequence: language.sequence_log_weight(sequence) for sequence in sequences}
        optimum = max(scores.values())
        expected = {
            sequence for sequence, score in scores.items()
            if score >= optimum - 1.5 - config.numerical_tolerance
        }

        self.assertEqual(
            {sequence for sequence in sequences if result.accepts(sequence)},
            expected,
        )
        self.assertEqual(
            result.marginal_allowed_bases,
            tuple(
                "".join(base for base in "ACGT" if any(
                    sequence[position] == base for sequence in expected
                ))
                for position in range(5)
            ),
        )

    def test_likelihood_equivalent_offset_rectangle_is_stored_once(self) -> None:
        first = self._factor(
            "first", "m1", self._potential(0, 8, "A", mismatch=0.0)
        )
        second = self._factor(
            "second", "m2", self._potential(0, 8, "C", mismatch=0.0)
        )
        initial = PathLanguage.unconstrained(10)
        language, _ = apply_constraint_plugins(
            initial, (PathletLikelihoodPlugin("soft", (first, second)),)
        )

        result = infer_joint_path_equivalence(
            language,
            JointEquivalenceConfig(
                maximum_component_log_weight_drop=0.0,
                maximum_retained_states_per_component=1,
            ),
        )

        self.assertEqual(result.status, "factorized_path_equivalence")
        component = result.components[0]
        self.assertEqual(component.retained_state_count, 1)
        hypothesis = component.retained_hypotheses[0]
        self.assertEqual(hypothesis["retained_placement_count"], 81)
        self.assertEqual(
            hypothesis["retained_start_relation"]["rows"],
            [{
                "first_start_range": [0, 9],
                "second_start_ranges": [[0, 9]],
            }],
        )
        self.assertTrue(result.accepts("A" * 10))
        self.assertTrue(result.accepts("C" * 10))


if __name__ == "__main__":
    unittest.main()
