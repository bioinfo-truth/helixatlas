from __future__ import annotations

import unittest

from helixatlas_path import (
    FragmentJackknifeConfig,
    build_fragment_error_hypothesis_class,
    resolve_fragment_error_hypothesis_class,
)


def _path(sequence: str, digest: str, mask: int, mad: float = 1.0) -> dict:
    return {
        "sequence": sequence,
        "sequence_sha256": digest,
        "covered_linkage_mask": mask,
        "event_depth_count": 4,
        "multiplicity_adjusted_depth_mad": mad,
    }


def _event(class_id: str) -> dict:
    return {
        "class_id": class_id,
        "kind": "replicated_edge",
        "edges": [("AA", "AC")],
    }


def _linkage(class_id: str, fragments: list[str]) -> dict:
    return {
        "class_id": class_id,
        "kind": "fragment_linkage",
        "edges": [("AA", "AC")],
        "supporting_fragment_count": len(fragments),
        "supporting_fragment_ids": fragments,
    }


class FragmentJackknifeTests(unittest.TestCase):
    def test_hypothesis_class_precedes_resolution_and_retains_alternative(self) -> None:
        joint = {
            "compatible_evidence_mask": 0b111,
            "evidence": {"classes": [
                _event("event"), _linkage("stable", ["f2", "f3"]),
                _linkage("singleton", ["f1"]),
            ]},
            "path_coverage": [
                _path("AAAC", "a", 0b111),
                _path("AATC", "b", 0b011),
            ],
        }
        hypothesis = build_fragment_error_hypothesis_class(joint)
        self.assertEqual(hypothesis["member_sequence_sha256"], ["a", "b"])
        self.assertEqual(hypothesis["tested_singleton_fragment_count"], 1)
        result = resolve_fragment_error_hypothesis_class(joint, hypothesis)
        self.assertEqual(result["status"], "fragment_error_equivalence")
        self.assertEqual(result["member_sequence_sha256"], ["a", "b"])
        self.assertEqual(result["variable_intervals"], [(2, 3)])

    def test_depth_evidence_can_converge_after_class_construction(self) -> None:
        joint = {
            "compatible_evidence_mask": 0b111,
            "evidence": {"classes": [
                _event("event"), _linkage("stable", ["f2", "f3"]),
                _linkage("singleton", ["f1"]),
            ]},
            "path_coverage": [
                _path("AAAC", "a", 0b111, mad=0.1),
                _path("AATC", "b", 0b011, mad=1.0),
            ],
        }
        hypothesis = build_fragment_error_hypothesis_class(joint)
        result = resolve_fragment_error_hypothesis_class(joint, hypothesis)
        self.assertEqual(result["status"], "depth_band_unique")
        self.assertEqual(result["selected_sequence_sha256"], "a")
        self.assertTrue(result["fragment_jackknife_unique"])

    def test_all_classes_owned_by_one_fragment_are_removed_together(self) -> None:
        joint = {
            "compatible_evidence_mask": 0b1111,
            "evidence": {"classes": [
                _event("event"), _linkage("stable", ["f2", "f3"]),
                _linkage("singleton-1", ["f1"]), _linkage("singleton-2", ["f1"]),
            ]},
            "path_coverage": [
                _path("AAAC", "a", 0b1111),
                _path("AATC", "b", 0b0011),
            ],
        }
        hypothesis = build_fragment_error_hypothesis_class(joint)
        removed = next(row for row in hypothesis["states"] if row["state_id"] != "baseline")
        self.assertEqual(removed["removed_class_count"], 2)
        self.assertEqual(hypothesis["member_sequence_sha256"], ["a", "b"])

    def test_unlinked_error_state_reports_class_instead_of_forcing_unique(self) -> None:
        joint = {
            "compatible_evidence_mask": 0b11,
            "evidence": {"classes": [_event("event"), _linkage("singleton", ["f1"])]},
            "path_coverage": [_path("AAAC", "a", 0b11)],
        }
        hypothesis = build_fragment_error_hypothesis_class(joint)
        result = resolve_fragment_error_hypothesis_class(joint, hypothesis)
        self.assertEqual(result["status"], "fragment_error_equivalence")
        self.assertFalse(result["fragment_jackknife_unique"])

    def test_invalid_alternative_cap_is_rejected(self) -> None:
        with self.assertRaises(ValueError):
            build_fragment_error_hypothesis_class(
                {}, FragmentJackknifeConfig(maximum_alternative_identity_sets=1)
            )


if __name__ == "__main__":
    unittest.main()
