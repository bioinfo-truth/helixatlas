from __future__ import annotations

import unittest

from helixatlas_path import (
    ConditionalPathConfig,
    PairObservation,
    ResidualBlockConfig,
    infer_conditional_path_classes,
    sequence_is_compatible,
)
from helixatlas_path.repeat_generalization import collapse_exact_duplicate_families
from pilot import reverse_complement


class ConditionalPathTests(unittest.TestCase):
    def setUp(self) -> None:
        self.major = "ACGT" * 20
        values = list(self.major)
        for position in range(30, 50):
            values[position] = next(base for base in "ACGT" if base != values[position])
        self.truth = "".join(values)
        self.block_config = ResidualBlockConfig(
            expected_insert_mean=80,
            insert_sd=5,
            path_edges=60,
        )
        self.config = ConditionalPathConfig(
            scoring_flank_bases=0,
            minimum_compatible_fragments=2,
        )

    def _pair(self, pair_id: str, start: int, quality_tail: str = "I") -> PairObservation:
        read_length = 40
        right_start = start + 40
        r1 = self.truth[start : start + read_length]
        oriented_r2 = self.truth[right_start : right_start + read_length]
        return PairObservation(
            pair_id,
            r1,
            reverse_complement(oriented_r2),
            "I" * read_length,
            "I" * (read_length - 1) + quality_tail,
        )

    def _artifact(self, pair_ids: list[str], *, passed: bool = True) -> dict:
        return {
            "status": "h1_added" if passed else "h0_sufficient",
            "rows": [{
                "sequence": self.truth,
                "artifact_eligible": passed,
                "fragment_evidence": [{"pair_id": pair_id} for pair_id in pair_ids],
            }],
        }

    @staticmethod
    def _molecule_ids(pairs: list[PairObservation]) -> list[str]:
        molecules, _ = collapse_exact_duplicate_families(pairs)
        return [pair.pair_id for pair in molecules]

    def test_overlapping_pathlets_converge_to_exact_truth(self) -> None:
        pairs = [self._pair("fragment:1", 0), self._pair("fragment:2", 0, "H")]
        result = infer_conditional_path_classes(
            pairs,
            self.major,
            self._artifact(self._molecule_ids(pairs)),
            self.block_config,
            self.config,
        )
        self.assertEqual(result["status"], "exact_identity")
        self.assertEqual(result["classes"][0]["exact_sequence"], self.truth)
        self.assertTrue(sequence_is_compatible(result["classes"][0], self.truth))

    def test_wide_gap_remains_conditional(self) -> None:
        major = "ACGT" * 40
        values = list(major)
        for position in range(50, 110):
            values[position] = next(base for base in "ACGT" if base != values[position])
        truth = "".join(values)
        block = ResidualBlockConfig(
            expected_insert_mean=120,
            insert_sd=5,
            path_edges=60,
        )
        pairs = []
        for pair_id, start, quality_tail in (
            ("fragment:1", 0, "I"), ("fragment:2", 0, "H")
        ):
            read_length = 40
            right_start = start + 80
            pairs.append(PairObservation(
                pair_id,
                truth[start : start + read_length],
                reverse_complement(truth[right_start : right_start + read_length]),
                "I" * read_length,
                "I" * (read_length - 1) + quality_tail,
            ))
        artifact = {
            "status": "h1_added",
            "rows": [{
                "sequence": truth,
                "artifact_eligible": True,
                "fragment_evidence": [
                    {"pair_id": pair_id} for pair_id in self._molecule_ids(pairs)
                ],
            }],
        }
        result = infer_conditional_path_classes(
            pairs,
            major,
            artifact,
            block,
            self.config,
        )
        self.assertEqual(result["status"], "conditional_identity")
        self.assertTrue(result["classes"][0]["unresolved_intervals"])
        self.assertTrue(sequence_is_compatible(result["classes"][0], truth))

    def test_presence_h0_cannot_emit_identity(self) -> None:
        pairs = [self._pair("fragment:1", 0), self._pair("fragment:2", 0, "H")]
        result = infer_conditional_path_classes(
            pairs,
            self.major,
            self._artifact([pair.pair_id for pair in pairs], passed=False),
            self.block_config,
            self.config,
        )
        self.assertEqual(result["status"], "h0_no_conditional_class")
        self.assertEqual(result["classes"], [])

    def test_raw_fragment_ids_are_canonicalized_after_duplicate_collapse(self) -> None:
        pairs = [self._pair("fragment:1", 0), self._pair("fragment:2", 0)]
        result = infer_conditional_path_classes(
            pairs,
            self.major,
            self._artifact([pair.pair_id for pair in pairs]),
            self.block_config,
            self.config,
        )
        self.assertEqual(result["status"], "h1_geometry_unresolved")
        self.assertEqual(result["duplicates"]["effective_molecules"], 1)
        self.assertEqual(result["diagnostics"][0]["compatible_fragments"], 1)

    def test_invalid_anchor_span_is_rejected(self) -> None:
        with self.assertRaises(ValueError):
            infer_conditional_path_classes(
                [],
                "ACGT",
                {"status": "h0_sufficient", "rows": []},
                self.block_config,
                ConditionalPathConfig(),
            )


if __name__ == "__main__":
    unittest.main()
