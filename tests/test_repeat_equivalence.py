from __future__ import annotations

import unittest

from helixatlas_path import RepeatEquivalenceConfig, classify_repeat_equivalence


class RepeatEquivalenceTests(unittest.TestCase):
    def test_multi_path_identity_sets_are_retained(self) -> None:
        result = classify_repeat_equivalence({
            "minimum_component_count": 2,
            "optimal_identity_sets_capped": [["a", "b"], ["a", "c"]],
        })
        self.assertEqual(result["status"], "path_set_equivalence")
        self.assertEqual(result["member_sequence_sha256"], ["a", "b", "c"])
        self.assertEqual(result["optimal_identity_set_count_capped"], 2)

    def test_equal_depth_members_remain_an_equivalence_class(self) -> None:
        result = classify_repeat_equivalence({
            "minimum_component_count": 1, "compatible_evidence_mask": 3,
            "path_coverage": [
                {"sequence": "AAAC", "sequence_sha256": "a", "covered_linkage_mask": 3,
                 "event_depth_count": 4, "multiplicity_adjusted_depth_mad": 1.0},
                {"sequence": "AATC", "sequence_sha256": "b", "covered_linkage_mask": 3,
                 "event_depth_count": 4, "multiplicity_adjusted_depth_mad": 1.0},
            ],
        })
        self.assertEqual(result["status"], "repeat_equivalence_class")
        self.assertEqual(result["variable_intervals"], [(2, 3)])

    def test_depth_margin_can_split_a_class(self) -> None:
        result = classify_repeat_equivalence({
            "minimum_component_count": 1, "compatible_evidence_mask": 3,
            "path_coverage": [
                {"sequence": "AAAC", "sequence_sha256": "a", "covered_linkage_mask": 3,
                 "event_depth_count": 4, "multiplicity_adjusted_depth_mad": 0.1},
                {"sequence": "AATC", "sequence_sha256": "b", "covered_linkage_mask": 3,
                 "event_depth_count": 4, "multiplicity_adjusted_depth_mad": 1.0},
            ],
        }, RepeatEquivalenceConfig(minimum_depth_mad_margin=0.5))
        self.assertEqual(result["status"], "depth_band_unique")
        self.assertEqual(result["selected_sequence_sha256"], "a")


if __name__ == "__main__":
    unittest.main()
