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


if __name__ == "__main__":
    unittest.main()
