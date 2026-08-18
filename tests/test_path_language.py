from __future__ import annotations

import unittest

from helixatlas_path import (
    BaseConstraintPlugin,
    FragmentIntervalConstraint,
    LongReadConstraintPlugin,
    OrderedPathletConstraint,
    PairedPathletConstraintPlugin,
    PathLanguage,
    PathletLikelihoodFactor,
    PathletLikelihoodPlugin,
    PathletPotential,
    ReferencePathPlugin,
    SoftEvidencePlugin,
    apply_constraint_plugins,
    certify_plugin_order_invariance,
    plugins_from_conditional_class,
)


class PathLanguageTests(unittest.TestCase):
    def setUp(self) -> None:
        self.initial = PathLanguage.unconstrained(8)
        self.allowed = ("A", "C", "GT", "ACGT", "A", "C", "G", "T")
        self.base = BaseConstraintPlugin("bases", self.allowed)
        self.paired = PairedPathletConstraintPlugin(
            "paired",
            (OrderedPathletConstraint(
                "pathlet:1", "fragment:1", 1, "CGTA", hard_bases=False
            ),),
            (FragmentIntervalConstraint(
                "fragment:1", "fragment:1", -10, 4, 2, 4, 0.5
            ),),
        )
        self.soft = SoftEvidencePlugin("quality", "phred", 2.0, "payload")

    def test_plugin_order_is_semantically_invariant(self) -> None:
        certificate = certify_plugin_order_invariance(
            self.initial, (self.base, self.paired, self.soft)
        )
        self.assertEqual(certificate["order_count"], 6)
        self.assertTrue(certificate["membership_order_invariant"])
        self.assertTrue(certificate["state_order_invariant"])

    def test_reapplying_plugin_is_idempotent(self) -> None:
        once, _ = apply_constraint_plugins(self.initial, (self.base,))
        twice, results = apply_constraint_plugins(once, (self.base,))
        self.assertEqual(once.membership_sha256, twice.membership_sha256)
        self.assertEqual(once.state_sha256, twice.state_sha256)
        self.assertFalse(results[0].membership_changed)
        self.assertFalse(results[0].state_changed)

    def test_constraint_id_content_drift_is_rejected(self) -> None:
        once, _ = apply_constraint_plugins(self.initial, (self.base,))
        changed = BaseConstraintPlugin(
            "bases", ("C", "C", "GT", "ACGT", "A", "C", "G", "T")
        )
        with self.assertRaises(ValueError):
            apply_constraint_plugins(once, (changed,))

    def test_conflicting_hard_constraints_make_language_empty(self) -> None:
        first = BaseConstraintPlugin("first", ("A", *(["ACGT"] * 7)))
        second = BaseConstraintPlugin("second", ("C", *(["ACGT"] * 7)))
        language, _ = apply_constraint_plugins(self.initial, (first, second))
        self.assertTrue(language.is_empty)
        self.assertEqual(language.status, "empty")
        self.assertEqual(set(language.conflict_constraint_ids), {"first", "second"})
        self.assertEqual(language.to_conditional_identity()["classes"], [])

    def test_open_reference_does_not_change_membership(self) -> None:
        reference = ReferencePathPlugin(
            "reference", ("ACGTACGT",), mode="open_world"
        )
        language, results = apply_constraint_plugins(self.initial, (reference,))
        self.assertEqual(self.initial.membership_sha256, language.membership_sha256)
        self.assertNotEqual(self.initial.state_sha256, language.state_sha256)
        self.assertFalse(results[0].membership_changed)
        self.assertEqual(language.reference_candidate_count, 1)

    def test_pathlet_likelihood_is_a_soft_factor_not_a_filter(self) -> None:
        c_is_best = (-2.0, 0.0, -2.0, -2.0)
        factor = PathletLikelihoodFactor(
            constraint_id="denoise:factor:1",
            source_ids=("fragment:1", "fragment:2"),
            alternatives=(PathletPotential(
                start_min=2,
                start_max=2,
                base_log_potentials=(c_is_best, c_is_best, c_is_best),
                log_bayes_vs_major=6.0,
                base_event_count=3,
                maximum_cycle_window_fraction=0.25,
                consensus_sha256="consensus",
            ),),
            null_log_weight=-3.0,
            payload_sha256="payload",
        )
        plugin = PathletLikelihoodPlugin("denoise", (factor,))
        language, results = apply_constraint_plugins(self.initial, (plugin,))

        self.assertEqual(language.membership_sha256, self.initial.membership_sha256)
        self.assertNotEqual(language.state_sha256, self.initial.state_sha256)
        self.assertFalse(results[0].membership_changed)
        self.assertTrue(results[0].state_changed)
        self.assertTrue(language.accepts("AAAAAAAA"))
        self.assertTrue(language.accepts("AACCCAAA"))
        self.assertGreater(
            language.sequence_log_weight("AACCCAAA"),
            language.sequence_log_weight("AAAAAAAA"),
        )

        replayed, replay = apply_constraint_plugins(language, (plugin,))
        self.assertEqual(replayed.state_sha256, language.state_sha256)
        self.assertFalse(replay[0].state_changed)

        certificate = certify_plugin_order_invariance(
            self.initial, (plugin, self.base)
        )
        self.assertTrue(certificate["membership_order_invariant"])
        self.assertTrue(certificate["state_order_invariant"])

    def test_closed_reference_intersects_membership(self) -> None:
        reference = ReferencePathPlugin(
            "reference", ("ACGTACGT", "ACGTTCGT"), mode="closed_world"
        )
        base = BaseConstraintPlugin(
            "position:4", ("ACGT", "ACGT", "ACGT", "ACGT", "A", "ACGT", "ACGT", "ACGT")
        )
        language, _ = apply_constraint_plugins(self.initial, (reference, base))
        self.assertEqual(language.exact_sequence, "ACGTACGT")
        self.assertTrue(language.accepts("ACGTACGT"))
        self.assertFalse(language.accepts("ACGTTCGT"))

    def test_long_read_can_converge_and_expose_reference_conflict(self) -> None:
        reference = ReferencePathPlugin(
            "reference", ("ACGTACGT",), mode="closed_world"
        )
        compatible = LongReadConstraintPlugin("long:1", "read:1", 0, "ACGTACGT")
        language, _ = apply_constraint_plugins(self.initial, (reference, compatible))
        self.assertEqual(language.exact_sequence, "ACGTACGT")
        incompatible = LongReadConstraintPlugin("long:2", "read:2", 0, "TCGTACGT")
        conflict, _ = apply_constraint_plugins(
            self.initial, (reference, incompatible)
        )
        self.assertTrue(conflict.is_empty)
        self.assertIn("reference", conflict.conflict_constraint_ids)
        self.assertIn("long:2", conflict.conflict_constraint_ids)

    def test_conditional_class_adapter_round_trips_identity_semantics(self) -> None:
        path_class = {
            "language_sha256": "prior-language",
            "allowed_bases": list(self.allowed),
            "observed_pathlets": [{
                "pair_id": "fragment:1", "start": 1, "end": 5,
                "sequence": "CGTA", "quality": "IIII",
            }],
            "fragment_constraints": [{
                "pair_id": "fragment:1", "left_start": -10,
                "right_start": 4, "unsequenced_interval": [2, 4],
                "insert_z": 0.5,
            }],
        }
        plugins = plugins_from_conditional_class(path_class, "test")
        certificate = certify_plugin_order_invariance(self.initial, plugins)
        self.assertTrue(certificate["membership_order_invariant"])
        self.assertTrue(certificate["state_order_invariant"])
        language, _ = apply_constraint_plugins(self.initial, plugins)
        identity = language.to_conditional_identity()
        self.assertEqual(identity["status"], "conditional_identity")
        self.assertEqual(identity["classes"][0]["compatible_fragment_count"], 1)
        self.assertTrue(language.accepts("ACGTACGT"))


if __name__ == "__main__":
    unittest.main()
