from __future__ import annotations

import unittest

from helixatlas_path.search_certificate import (
    SearchStabilityConfig,
    certify_component_search,
)


def _stage(histories: int, status: str, components: list[str], *, saturated=True):
    return {
        "histories_per_node": histories,
        "artifact_presence_status": status,
        "component_sequence_sha256": components,
        "final_frontier_saturated": saturated,
        "path_output_truncated": False,
    }


class SearchCertificateTests(unittest.TestCase):
    def test_unpruned_initial_stage_is_complete_within_bounds(self) -> None:
        result = certify_component_search([
            _stage(3, "h1_added", ["major", "alternate"], saturated=False)
        ])
        self.assertEqual(result["status"], "search_complete_within_bounds")
        self.assertTrue(result["h1_emission_allowed"])
        self.assertFalse(result["formal_global_completeness_claimed"])

    def test_two_equal_terminal_component_sets_are_stable(self) -> None:
        result = certify_component_search([
            _stage(3, "h0_sufficient", ["major"]),
            _stage(6, "h1_added", ["major", "alternate"]),
            _stage(8, "h1_added", ["alternate", "major"]),
        ])
        self.assertEqual(result["status"], "search_stable_within_schedule")
        self.assertTrue(result["h1_emission_allowed"])
        self.assertEqual(result["stable_terminal_levels"], 2)

    def test_changed_terminal_identity_suppresses_h1(self) -> None:
        result = certify_component_search([
            _stage(3, "h0_sufficient", ["major"]),
            _stage(6, "h1_added", ["major", "wrong"]),
            _stage(8, "h1_added", ["major", "truth"]),
        ])
        self.assertEqual(result["status"], "search_incomplete_ambiguous")
        self.assertFalse(result["h1_emission_allowed"])
        self.assertEqual(result["reported_component_sequence_sha256"], [])

    def test_schedule_mismatch_is_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "frozen history schedule"):
            certify_component_search([_stage(4, "h0_sufficient", ["major"])])

    def test_bad_schedule_is_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "strictly increasing"):
            certify_component_search(
                [_stage(3, "h0_sufficient", ["major"])],
                SearchStabilityConfig(history_schedule=(3, 3, 8)),
            )


if __name__ == "__main__":
    unittest.main()
