from __future__ import annotations

import unittest

from helixatlas_path import (
    PairObservation,
    RepeatGeneralizationConfig,
    RepeatStateConfig,
    collapse_exact_duplicate_families,
    infer_layered_repeat_state,
)


class RepeatGeneralizationTests(unittest.TestCase):
    def test_exact_duplicate_family_contributes_one_molecule(self) -> None:
        pairs = [
            PairObservation("a", "ACGT" * 8, "TGCA" * 8, "I" * 32, "I" * 32),
            PairObservation("b", "ACGT" * 8, "TGCA" * 8, "I" * 32, "I" * 32),
        ]
        collapsed, audit = collapse_exact_duplicate_families(pairs)
        self.assertEqual(len(collapsed), 1)
        self.assertEqual(audit["duplicate_observations_removed"], 1)
        self.assertEqual(audit["maximum_family_size"], 2)

    def test_duplicate_supported_error_collapses_to_center(self) -> None:
        center = "GATTACAGTC" * 8
        values = list(center)
        values[40] = next(base for base in "ACGT" if base != values[40])
        error = "".join(values)
        pairs = [
            PairObservation("dup:1", error, "", "I" * len(error), ""),
            PairObservation("dup:2", error, "", "I" * len(error), ""),
        ]
        rows = [
            {"sequence": center, "edge_score": 10.0, "paired_score_posterior": 0.2},
            {"sequence": error, "edge_score": 9.0, "paired_score_posterior": 0.8},
        ]
        result = infer_layered_repeat_state(
            pairs,
            rows,
            center,
            RepeatGeneralizationConfig(
                repeat_state=RepeatStateConfig(minimum_error_log_surprisal=4.0)
            ),
        )
        self.assertEqual(result["duplicates"]["effective_molecules"], 1)
        self.assertEqual(result["denoised"]["class_count"], 1)
        self.assertEqual(result["denoised"]["classes"][0]["representative_sequence"], center)

    def test_distinct_overlapping_molecules_retain_replicated_event(self) -> None:
        center = "GATTACAGTC" * 10
        values = list(center)
        values[70] = next(base for base in "ACGT" if base != values[70])
        alternate = "".join(values)
        pairs = [
            PairObservation("molecule:1", alternate[45:95], "", "I" * 50, ""),
            PairObservation("molecule:2", alternate[55:100], "", "I" * 45, ""),
        ]
        rows = [
            {"sequence": center, "edge_score": 10.0, "paired_score_posterior": 0.2},
            {"sequence": alternate, "edge_score": 9.0, "paired_score_posterior": 0.8},
        ]
        result = infer_layered_repeat_state(pairs, rows, center)
        alternate_member = next(
            member
            for group in result["denoised"]["classes"]
            for member in group["members"]
            if member["raw_sequence"] == alternate
        )
        self.assertEqual(result["duplicates"]["effective_molecules"], 2)
        self.assertEqual(alternate_member["retained_events"], 1)


if __name__ == "__main__":
    unittest.main()
