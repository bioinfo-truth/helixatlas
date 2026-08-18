from __future__ import annotations

import unittest

from helixatlas_path import integrate_presence_and_identity


class CallerIntegrationTests(unittest.TestCase):
    def test_structural_unique_is_suppressed_without_presence(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h0_sufficient", "reference_candidate_count": 0},
            {"status": "depth_band_unique", "selected_sequence_sha256": "truth"},
        )
        self.assertEqual(result["call_status"], "h0_no_supported_alternate")
        self.assertFalse(result["h1_emitted"])
        self.assertIsNone(result["reported_sequence_sha256"])

    def test_presence_ambiguity_never_leaks_identity(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "molecule_or_cycle_ambiguous"},
            {"status": "repeat_equivalence_class", "member_sequence_sha256": ["a", "b"]},
        )
        self.assertEqual(result["call_status"], "presence_ambiguous")
        self.assertEqual(result["reported_member_sequence_sha256"], [])

    def test_h1_unique_requires_both_layers(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h1_added"},
            {"status": "depth_band_unique", "selected_sequence_sha256": "truth"},
        )
        self.assertTrue(result["unique_identity_emitted"])
        self.assertEqual(result["reported_sequence_sha256"], "truth")
        self.assertEqual(result["identity_object"]["type"], "exact_path")

    def test_repeat_equivalence_is_preserved(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h1_added"},
            {
                "status": "repeat_equivalence_class",
                "class_id": "class",
                "member_sequence_sha256": ["a", "b"],
                "variable_intervals": [(10, 14)],
            },
        )
        self.assertEqual(result["call_status"], "h1_repeat_equivalence")
        self.assertFalse(result["unique_identity_emitted"])
        self.assertEqual(result["reported_member_sequence_sha256"], ["a", "b"])

    def test_path_set_members_are_reported_without_forcing_unique(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h1_added"},
            {
                "status": "path_set_equivalence",
                "optimal_identity_sets_capped": [["a", "b"], ["a", "c"]],
            },
        )
        self.assertEqual(result["call_status"], "h1_path_set_equivalence")
        self.assertEqual(result["reported_member_sequence_sha256"], ["a", "b", "c"])
        self.assertFalse(result["unique_identity_emitted"])

    def test_fragment_error_equivalence_is_reported_without_forcing_unique(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h1_added"},
            {
                "status": "fragment_error_equivalence",
                "member_sequence_sha256": ["a", "b"],
                "variable_intervals": [(2, 3)],
            },
        )
        self.assertEqual(result["call_status"], "h1_fragment_error_equivalence")
        self.assertEqual(result["reported_member_sequence_sha256"], ["a", "b"])
        self.assertFalse(result["unique_identity_emitted"])

    def test_presence_gate_suppresses_fragment_error_equivalence(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h0_sufficient"},
            {"status": "fragment_error_equivalence", "member_sequence_sha256": ["a", "b"]},
        )
        self.assertEqual(result["call_status"], "h0_no_supported_alternate")
        self.assertEqual(result["reported_member_sequence_sha256"], [])

    def test_stable_path_set_is_reported_as_a_unique_combination(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h1_added"},
            {"status": "depth_band_path_set_unique", "selected_identity_set": ["a", "b"]},
        )
        self.assertEqual(result["call_status"], "h1_unique_path_set")
        self.assertTrue(result["unique_identity_set_emitted"])
        self.assertFalse(result["unique_identity_emitted"])
        self.assertEqual(result["reported_identity_sets_capped"], [["a", "b"]])

    @staticmethod
    def _conditional(status: str, *, digest: str | None = None) -> dict:
        path_class = {
            "status": "exact" if digest else "conditional",
            "language_sha256": "language",
            "path_length": 80,
            "exact_sequence_sha256": digest,
            "fixed_segments": [{"start": 0, "end": 20, "sequence": "A" * 20}],
            "ambiguous_intervals": [[35, 37]],
            "unresolved_intervals": [] if digest else [[20, 35]],
            "fixed_position_count": 80 if digest else 63,
            "fixed_internal_position_count": 40 if digest else 23,
            "compatible_fragment_count": 3,
        }
        return {
            "status": status,
            "classes": [path_class],
            "reference_candidate_count": 0,
        }

    def test_conditional_path_is_a_first_class_identity_object(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h1_added"},
            {"status": "linkage_insufficient_abstention"},
            self._conditional("conditional_identity"),
        )
        self.assertEqual(result["call_status"], "h1_conditional_path")
        self.assertEqual(result["identity_object"]["type"], "conditional_path")
        self.assertEqual(result["identity_object"]["unresolved_intervals"], [[20, 35]])
        self.assertFalse(result["unique_identity_emitted"])

    def test_one_exact_conditional_class_can_emit_unique(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h1_added"},
            {"status": "linkage_insufficient_abstention"},
            self._conditional("exact_identity", digest="truth"),
        )
        self.assertEqual(result["call_status"], "h1_unique_path")
        self.assertTrue(result["unique_identity_emitted"])
        self.assertEqual(result["identity_object"]["source"], "paired_fragment_conditional")

    def test_presence_h0_suppresses_an_exact_conditional_class(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h0_sufficient"},
            {"status": "linkage_insufficient_abstention"},
            self._conditional("exact_identity", digest="truth"),
        )
        self.assertEqual(result["call_status"], "h0_no_supported_alternate")
        self.assertFalse(result["unique_identity_emitted"])
        self.assertEqual(result["identity_object"]["type"], "none")

    def test_structural_and_conditional_exact_disagreement_abstains(self) -> None:
        result = integrate_presence_and_identity(
            {"status": "h1_added"},
            {"status": "depth_band_unique", "selected_sequence_sha256": "wrong"},
            self._conditional("exact_identity", digest="truth"),
        )
        self.assertEqual(result["call_status"], "h1_identity_conflict")
        self.assertFalse(result["unique_identity_emitted"])
        self.assertEqual(result["identity_object"]["type"], "identity_conflict")

    def test_malformed_exact_conditional_result_abstains(self) -> None:
        conditional = self._conditional("exact_identity", digest="truth")
        conditional["classes"][0]["exact_sequence_sha256"] = None
        result = integrate_presence_and_identity(
            {"status": "h1_added"},
            {"status": "linkage_insufficient_abstention"},
            conditional,
        )
        self.assertEqual(result["call_status"], "h1_identity_ambiguous")
        self.assertFalse(result["unique_identity_emitted"])

    def test_multiple_exact_conditional_classes_do_not_emit_unique(self) -> None:
        conditional = self._conditional("exact_identity", digest="first")
        second = dict(conditional["classes"][0])
        second["language_sha256"] = "second-language"
        second["exact_sequence_sha256"] = "second"
        conditional["classes"].append(second)
        result = integrate_presence_and_identity(
            {"status": "h1_added"},
            {"status": "linkage_insufficient_abstention"},
            conditional,
        )
        self.assertEqual(result["call_status"], "h1_identity_ambiguous")
        self.assertFalse(result["unique_identity_emitted"])


if __name__ == "__main__":
    unittest.main()
