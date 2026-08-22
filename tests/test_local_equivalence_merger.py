from __future__ import annotations

import itertools
import math
import unittest

from helixatlas_path.local_equivalence_merger import (
    AlternativeWeight,
    BoundarySignature,
    EvidenceAtom,
    LocalEquivalenceComponent,
    LocalEvidenceOpinion,
    LocalInconsistencyEvent,
    LocalPathAlternative,
    LocalRefinementProposal,
    SparseCompatibilityRelation,
    SparseDisjunctiveCompatibilityFactor,
    SparseDisjunctiveFactorTerm,
    StateAlternativeCoupling,
    StateWeight,
    merge_local_equivalence_opinions,
)


class LocalEquivalenceMergerTests(unittest.TestCase):
    @staticmethod
    def _component(
        component_id: str,
        start: int,
        end: int,
        entrance: str,
        exit_node: str,
        alternatives: dict[str, tuple[str, ...]],
        region: str = "locus",
    ) -> LocalEquivalenceComponent:
        return LocalEquivalenceComponent(
            component_id,
            BoundarySignature(region, start, end, entrance, exit_node),
            tuple(
                LocalPathAlternative(alternative_id, walk)
                for alternative_id, walk in sorted(alternatives.items())
            ),
        )

    def test_disjunctive_factor_scores_one_or_many_matching_terms_once(self) -> None:
        components = tuple(
            self._component(
                component_id,
                index * 10,
                index * 10 + 2,
                "A",
                "C",
                {
                    "major": ("A", "B", "C"),
                    alternate: ("A", alternate, "C"),
                },
            )
            for index, (component_id, alternate) in enumerate((
                ("unique", "u"),
                ("repeat-1", "x"),
                ("repeat-2", "y"),
            ))
        )
        factor = SparseDisjunctiveCompatibilityFactor(
            "molecule-1",
            tuple(sorted((
                SparseDisjunctiveFactorTerm(tuple(sorted((
                    ("unique", "u"), ("repeat-1", "x")
                )))),
                SparseDisjunctiveFactorTerm(tuple(sorted((
                    ("unique", "u"), ("repeat-2", "y")
                )))),
            ))),
            1.0,
        )
        opinion = LocalEvidenceOpinion(
            "phase-1",
            "phase",
            "informative",
            disjunctive_factors=(factor,),
        )
        result = merge_local_equivalence_opinions(
            components, opinions=(opinion,)
        )
        scores = {
            tuple(row.selected_values): row.log_weight
            for row in result.groups[0].assignments
        }

        def score(unique: str, first: str, second: str) -> float:
            return scores[tuple(sorted((
                ("component:unique", unique),
                ("component:repeat-1", first),
                ("component:repeat-2", second),
            )))]

        self.assertEqual(score("u", "x", "major"), 1.0)
        self.assertEqual(score("u", "major", "y"), 1.0)
        self.assertEqual(score("u", "x", "y"), 1.0)
        self.assertEqual(score("major", "x", "y"), 0.0)
        self.assertEqual(result.audit["disjunctive_factor_count"], 1)

    def test_single_read_retains_a_low_weight_alternate(self) -> None:
        component = self._component(
            "bubble", 0, 2, "A", "C",
            {"major": ("A", "B", "C"), "alternate": ("A", "X", "C")},
        )
        opinion = LocalEvidenceOpinion(
            "read-1", "local-read", "informative",
            evidence_atoms=(EvidenceAtom("read-1:sequence", "fragment-1", "read_sequence"),),
            alternative_weights=(AlternativeWeight("bubble", "alternate", 1.0),),
        )

        result = merge_local_equivalence_opinions((component,), opinions=(opinion,))

        self.assertEqual(result.status, "local_equivalence")
        self.assertEqual(set(result.component_posterior("bubble")), {"major", "alternate"})
        self.assertGreater(result.component_posterior("bubble")["alternate"], 0.5)
        self.assertFalse(result.audit["biological_hard_thresholds_used"])

    def test_overlapping_reads_form_one_local_not_global_component(self) -> None:
        left = self._component("left", 0, 1, "A", "B", {"ab": ("A", "B")})
        right = self._component("right", 1, 2, "B", "C", {"bc": ("B", "C")})
        remote = self._component(
            "remote", 20, 21, "X", "Y",
            {"xy1": ("X", "Y"), "xy2": ("X", "Z", "Y")},
            region="other",
        )

        result = merge_local_equivalence_opinions((remote, right, left))

        self.assertEqual(len(result.groups), 2)
        local = next(row for row in result.groups if set(row.component_ids) == {"left", "right"})
        self.assertEqual(len(local.assignments), 1)
        self.assertFalse(result.audit["global_cartesian_product_materialized"])
        self.assertEqual(result.audit["total_materialized_local_assignments"], 3)

    def test_repeat_coordinates_remain_weighted_alternatives(self) -> None:
        repeat = LocalEquivalenceComponent(
            "repeat",
            BoundarySignature("repeat", 0, 4, "A", "C"),
            (
                LocalPathAlternative("copy-1", ("A", "R", "C"), ("coordinate-1",)),
                LocalPathAlternative("copy-2", ("A", "R", "C"), ("coordinate-2",)),
            ),
        )
        first = LocalEvidenceOpinion(
            "ambiguous", "local-read", "informative",
            evidence_atoms=(EvidenceAtom("ambiguous:sequence", "fragment-1", "read_sequence"),),
            alternative_weights=(
                AlternativeWeight("repeat", "copy-1", math.log(0.6)),
                AlternativeWeight("repeat", "copy-2", math.log(0.4)),
            ),
        )
        second = LocalEvidenceOpinion(
            "resolving", "local-read", "informative",
            evidence_atoms=(EvidenceAtom("resolving:sequence", "fragment-2", "read_sequence"),),
            alternative_weights=(AlternativeWeight("repeat", "copy-2", 2.0),),
        )

        unresolved = merge_local_equivalence_opinions((repeat,), opinions=(first,))
        resolved = merge_local_equivalence_opinions((repeat,), opinions=(first, second))

        self.assertAlmostEqual(unresolved.component_posterior("repeat")["copy-1"], 0.6)
        self.assertAlmostEqual(unresolved.component_posterior("repeat")["copy-2"], 0.4)
        self.assertGreater(
            resolved.component_posterior("repeat")["copy-2"],
            unresolved.component_posterior("repeat")["copy-2"],
        )
        self.assertGreater(resolved.component_posterior("repeat")["copy-1"], 0.0)

    def test_sparse_pair_relation_is_neutral_when_absent_and_locally_reweights(self) -> None:
        left = self._component(
            "left", 0, 2, "A", "B",
            {"L1": ("A", "L", "B"), "L2": ("A", "M", "B")},
        )
        right = self._component(
            "right", 10, 12, "C", "D",
            {"R1": ("C", "R", "D"), "R2": ("C", "S", "D"), "R3": ("C", "T", "D")},
        )
        neutral = LocalEvidenceOpinion("no-pair", "paired-link", "neutral")
        neutral_result = merge_local_equivalence_opinions((left, right), opinions=(neutral,))
        pair = LocalEvidenceOpinion(
            "pair-1", "paired-link", "informative",
            evidence_atoms=(EvidenceAtom("pair-1:geometry", "fragment-1", "pair_geometry"),),
            relations=(SparseCompatibilityRelation(
                "pair-1", "left", "right", (("L1", "R1", 2.0),)
            ),),
        )
        paired_result = merge_local_equivalence_opinions((left, right), opinions=(pair,))

        self.assertEqual(len(neutral_result.groups), 2)
        self.assertAlmostEqual(neutral_result.component_posterior("left")["L1"], 0.5)
        self.assertEqual(len(paired_result.groups), 1)
        self.assertGreater(paired_result.component_posterior("left")["L1"], 0.5)
        self.assertGreater(paired_result.component_posterior("right")["R1"], 1 / 3)
        self.assertEqual(set(paired_result.component_posterior("right")), {"R1", "R2", "R3"})

    def test_inconsistency_state_moves_continuously_from_error_to_minor_strain(self) -> None:
        component = self._component(
            "bubble", 0, 2, "A", "C",
            {"major": ("A", "B", "C"), "alternate": ("A", "X", "C")},
        )
        event = LocalInconsistencyEvent("event", "bubble")
        low_quality = LocalEvidenceOpinion(
            "low-quality", "quality", "informative",
            evidence_atoms=(EvidenceAtom("read-1:basecall", "fragment-1", "base_quality"),),
            state_weights=(
                StateWeight("event", "sequencing_error", 2.0),
                StateWeight("event", "minor_strain", 0.2),
            ),
            state_alternative_couplings=(
                StateAlternativeCoupling("event", "minor_strain", "bubble", "alternate", 1.0),
                StateAlternativeCoupling("event", "sequencing_error", "bubble", "major", 1.0),
            ),
        )
        independent_high_quality = tuple(
            LocalEvidenceOpinion(
                f"high-quality-{index}", "quality", "informative",
                evidence_atoms=(EvidenceAtom(
                    f"read-{index + 2}:basecall", f"fragment-{index + 2}", "base_quality"
                ),),
                state_weights=(StateWeight("event", "minor_strain", 1.2),),
                alternative_weights=(AlternativeWeight("bubble", "alternate", 0.5),),
            )
            for index in range(3)
        )

        first = merge_local_equivalence_opinions((component,), (event,), (low_quality,))
        later = merge_local_equivalence_opinions(
            (component,), (event,), (low_quality, *independent_high_quality)
        )

        self.assertGreater(
            first.event_posterior("event")["sequencing_error"],
            first.event_posterior("event")["minor_strain"],
        )
        self.assertGreater(
            later.event_posterior("event")["minor_strain"],
            later.event_posterior("event")["sequencing_error"],
        )
        self.assertGreater(
            later.component_posterior("bubble")["alternate"],
            first.component_posterior("bubble")["alternate"],
        )

    def test_unexplained_residual_adds_a_local_path_instead_of_deleting_data(self) -> None:
        component = self._component(
            "bubble", 0, 2, "A", "C", {"major": ("A", "B", "C")}
        )
        event = LocalInconsistencyEvent("event", "bubble")
        proposal = LocalPathAlternative(
            "residual-branch", ("A", "X", "C"), source_ids=("fragment-1",)
        )
        opinion = LocalEvidenceOpinion(
            "residual", "residual-discovery", "informative",
            evidence_atoms=(EvidenceAtom("read-1:residual", "fragment-1", "unexplained_residual"),),
            refinements=(LocalRefinementProposal("bubble", "event", proposal),),
            alternative_weights=(AlternativeWeight("bubble", "residual-branch", 2.0),),
            state_weights=(StateWeight("event", "missing_path", 2.0),),
            state_alternative_couplings=(StateAlternativeCoupling(
                "event", "missing_path", "bubble", "residual-branch", 2.0
            ),),
        )

        result = merge_local_equivalence_opinions((component,), (event,), (opinion,))

        self.assertEqual(set(result.component_posterior("bubble")), {"major", "residual-branch"})
        self.assertGreater(result.component_posterior("bubble")["residual-branch"], 0.5)
        self.assertEqual(result.audit["refinement_count"], 1)
        self.assertGreater(result.event_posterior("event")["missing_path"], 0.5)

    def test_opinion_order_is_exactly_invariant(self) -> None:
        component = self._component(
            "bubble", 0, 2, "A", "C",
            {"major": ("A", "B", "C"), "alternate": ("A", "X", "C")},
        )
        opinions = tuple(
            LocalEvidenceOpinion(
                f"read-{index}", "local-read", "informative",
                evidence_atoms=(EvidenceAtom(
                    f"read-{index}:sequence", f"fragment-{index}", "read_sequence"
                ),),
                alternative_weights=(AlternativeWeight("bubble", "alternate", weight),),
            )
            for index, weight in enumerate((0.3, 0.7, -0.2))
        )
        expected = merge_local_equivalence_opinions((component,), opinions=opinions)

        for permutation in itertools.permutations(opinions):
            observed = merge_local_equivalence_opinions((component,), opinions=permutation)
            self.assertEqual(observed.state_sha256, expected.state_sha256)
            self.assertEqual(observed.to_dict(), expected.to_dict())

    def test_reused_evidence_atom_is_rejected_but_distinct_channels_are_valid(self) -> None:
        component = self._component(
            "bubble", 0, 2, "A", "C",
            {"major": ("A", "B", "C"), "alternate": ("A", "X", "C")},
        )
        first = LocalEvidenceOpinion(
            "local", "local-read", "informative",
            evidence_atoms=(EvidenceAtom("fragment-1:sequence", "fragment-1", "read_sequence"),),
            alternative_weights=(AlternativeWeight("bubble", "alternate", 1.0),),
        )
        reused = LocalEvidenceOpinion(
            "duplicate", "quality", "informative",
            evidence_atoms=(EvidenceAtom("fragment-1:sequence", "fragment-1", "read_sequence"),),
            alternative_weights=(AlternativeWeight("bubble", "alternate", 1.0),),
        )
        conditional_pair = LocalEvidenceOpinion(
            "pair", "paired-link", "informative",
            evidence_atoms=(EvidenceAtom("fragment-1:geometry", "fragment-1", "pair_geometry"),),
            alternative_weights=(AlternativeWeight("bubble", "alternate", 0.2),),
        )

        with self.assertRaisesRegex(ValueError, "was reused"):
            merge_local_equivalence_opinions((component,), opinions=(first, reused))
        valid = merge_local_equivalence_opinions(
            (component,), opinions=(first, conditional_pair)
        )
        self.assertEqual(valid.audit["opinion_count"], 2)


if __name__ == "__main__":
    unittest.main()
