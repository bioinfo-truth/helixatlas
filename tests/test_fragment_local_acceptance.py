"""Independent acceptance checks for the fragment-local mechanism.

These fixtures exercise observable semantics, rather than asserting the
implementation's internal traversal or reproducing its scoring algorithm.
"""
import math
import unittest

from helixatlas_path.fragment_local import (
    FragmentLocalConfig,
    build_fragment_local_problem,
    refine_fragment_local_problem,
)
from helixatlas_path.solver import PairObservation


class FragmentLocalAcceptanceTests(unittest.TestCase):
    seed = PairObservation("seed", "ACGTA", "GGACC")
    donor = PairObservation(
        "donor", "GGGATACGTAGGGGGCCCCGGGCTACGTAGGGGG", "GGACC"
    )
    support = PairObservation("support", "GGGATACGTA", "GGACC")

    def build(self, donors=None, **kwargs):
        return build_fragment_local_problem(
            self.seed, [self.donor] if donors is None else donors,
            FragmentLocalConfig(k=3, extension_bases=5, **kwargs),
        )

    @staticmethod
    def semantic_responses(problem):
        return sorted(
            (row.molecule_id, row.interpretation_id, row.log_weight, row.applicability)
            for row in problem.responses
        )

    def test_independent_read_refines_one_class_without_deleting_members(self):
        initial = self.build()
        self.assertEqual(len(initial.interpretations), 2)
        self.assertEqual(len(initial.classes), 1)
        self.assertEqual(len(initial.classes[0].member_ids), 2)
        refined = refine_fragment_local_problem(initial, [self.support])
        self.assertEqual(len(refined.classes), 2)
        self.assertEqual(initial.interpretations, refined.interpretations)
        self.assertTrue(all(math.isfinite(row.log_weight) for row in refined.responses))

    def test_unique_flank_does_not_locate_old_seed_in_a_physical_copy(self):
        refined = refine_fragment_local_problem(self.build(), [self.support])
        self.assertEqual(refined.seed_origin_status, "unresolved")
        self.assertEqual(refined.interpretation_scope, "conditional_endpoint_context")
        self.assertEqual(len(refined.interpretations), 2)
        self.assertIsNone(refined.skeleton.bridge.sequence)
        self.assertEqual(refined.skeleton.bridge.status, "unsequenced")

    def test_duplicate_donor_ids_do_not_create_candidate_or_score_bonus(self):
        single = self.build()
        extra = PairObservation("another-donor", self.donor.r1, self.donor.r2)
        duplicated = self.build([self.donor, extra])
        self.assertEqual(
            [i.interpretation_id for i in single.interpretations],
            [i.interpretation_id for i in duplicated.interpretations],
        )
        self.assertEqual(self.semantic_responses(single), self.semantic_responses(duplicated))
        self.assertTrue(any(
            occurrence.molecule_id == extra.pair_id
            for interpretation in duplicated.interpretations
            for occurrence in interpretation.first.occurrences
        ))

    def test_duplicate_and_evidence_order_are_semantically_invariant(self):
        opposing = PairObservation("opposing", "GGGCTACGTA", "GGACC")
        initial = self.build()
        normal = refine_fragment_local_problem(initial, [self.support, opposing])
        repeated = refine_fragment_local_problem(
            initial, [opposing, self.support, self.support, opposing]
        )
        self.assertEqual(self.semantic_responses(normal), self.semantic_responses(repeated))
        self.assertEqual(normal.classes, repeated.classes)
        self.assertEqual(normal.status, "conflicting_evidence_unresolved")
        self.assertEqual(len(normal.interpretations), 2)

    def test_irrelevant_fragment_does_not_refine_a_class_or_add_weight(self):
        initial = self.build()
        unrelated = PairObservation("unrelated", "TTTTT", "TTTTT")
        updated = refine_fragment_local_problem(initial, [unrelated])
        self.assertEqual(
            [row.member_ids for row in initial.classes],
            [row.member_ids for row in updated.classes],
        )
        rows = [r for r in updated.responses if r.molecule_id == unrelated.pair_id]
        self.assertTrue(rows)
        self.assertTrue(all(r.applicability == "neutral" and r.log_weight == 0 for r in rows))

    def test_seed_only_has_skeleton_without_claiming_bridge(self):
        initial = self.build([])
        self.assertTrue(initial.interpretations)
        self.assertEqual(initial.skeleton.first_read.sequence, self.seed.r1)
        self.assertEqual(initial.skeleton.second_read.sequence, "GGTCC")
        self.assertIsNone(initial.skeleton.bridge.sequence)
        self.assertEqual(initial.seed_origin_status, "unresolved")

    def test_resource_limit_cannot_turn_two_candidates_into_a_unique_answer(self):
        initial = self.build(max_interpretations=1)
        self.assertEqual(initial.status, "resource_unresolved")
        self.assertGreater(initial.required_interpretations, 1)
        self.assertFalse(initial.interpretations)
        refined = refine_fragment_local_problem(initial, [self.support])
        self.assertEqual(refined.status, "resource_unresolved")
        self.assertFalse(refined.classes)

    def test_evidence_budget_exhaustion_retains_candidates_without_partial_opinions(self):
        initial = self.build(max_joint_placements=2)
        self.assertEqual(initial.status, "complete_local")
        updated = refine_fragment_local_problem(initial, [self.support])
        self.assertEqual(updated.status, "resource_unresolved")
        self.assertEqual(initial.interpretations, updated.interpretations)
        self.assertFalse(updated.responses)
        self.assertFalse(updated.classes)
        self.assertGreater(updated.required_joint_placements, 2)

    def test_finite_extreme_geometry_saturates_without_deleting_candidates(self):
        spanning = PairObservation("spanning", "TTTACGTACCCCCGGTCCAAA", "TTTTT")
        result = build_fragment_local_problem(
            self.seed, [spanning],
            FragmentLocalConfig(k=3, expected_insert=1e308, insert_sd=1.0),
        )
        self.assertTrue(result.interpretations)
        self.assertTrue(all(math.isfinite(r.log_weight) for r in result.responses))

    def test_joint_pair_geometry_agrees_with_direct_raw_read_coordinates(self):
        observed = "GGGATACGTATTTGGTCCAAA"
        donor = PairObservation("frame", observed, "TTTTT")
        initial = build_fragment_local_problem(
            self.seed, [donor],
            FragmentLocalConfig(k=3, expected_insert=12, insert_sd=1),
        )
        first, oriented_second = "GGGATACGTA", "GGTCCAAA"
        evidence = PairObservation("new-pair", first, "TTTGGACC")
        updated = refine_fragment_local_problem(initial, [evidence])
        response = next(r for r in updated.responses if r.molecule_id == evidence.pair_id)
        direct_insert = observed.index(oriented_second) + len(oriented_second) - observed.index(first)
        expected_weight = math.log(0.05 + 0.95 * math.exp(-0.5 * (direct_insert - 12) ** 2))
        self.assertTrue(response.joint_placements)
        self.assertTrue(all(
            placement.implied_inserts == (direct_insert,)
            and placement.relation_status == "observed_frame_soft_geometry"
            for placement in response.joint_placements
        ))
        self.assertAlmostEqual(response.log_weight, expected_weight)
        self.assertIsNone(updated.skeleton.bridge.sequence)

    def test_conflicting_molecule_identity_and_nonfinite_config_are_rejected(self):
        with self.assertRaises(ValueError):
            self.build([PairObservation("seed", "TTTTT", "GGACC")])
        for value in (float("nan"), float("inf"), -float("inf")):
            with self.subTest(value=value), self.assertRaises(ValueError):
                FragmentLocalConfig(expected_insert=value)


if __name__ == "__main__":
    unittest.main()
