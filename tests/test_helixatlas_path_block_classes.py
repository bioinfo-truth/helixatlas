from __future__ import annotations

import hashlib
import unittest

from helixatlas_path import rank_block_aware_classes


def _hash(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def _member(sequence: str) -> dict:
    return {"raw_sequence": sequence, "raw_sequence_sha256": _hash(sequence)}


def _class(rank: int, *sequences: str) -> dict:
    representative = sequences[0]
    return {
        "class_id": f"class:{rank}",
        "rank": rank,
        "representative_sequence_sha256": _hash(representative),
        "members": [_member(sequence) for sequence in sequences],
    }


def _row(sequence: str, score: float) -> dict:
    return {
        "sequence": sequence,
        "net_gain": score,
        "eligible": True,
        "supporting_fragments": 1,
        "maximum_fragment_events": 3,
    }


class BlockAwareClassTests(unittest.TestCase):
    def test_block_evidence_overrides_old_mass_rank(self) -> None:
        result = rank_block_aware_classes(
            [_row("AAAA", 1.0), _row("CCCC", 10.0)],
            {"classes": [_class(1, "AAAA"), _class(2, "CCCC")]},
        )
        self.assertEqual(
            result["top_evidence_set"]["representative_sequence"], "CCCC"
        )
        self.assertEqual(result["classes"][0]["old_denoised_rank"], 2)

    def test_near_tie_is_multi_explanation_and_far_class_is_excluded(self) -> None:
        result = rank_block_aware_classes(
            [_row("AAAA", 10.0), _row("CCCC", 8.0), _row("GGGG", 6.0)],
            {"classes": [
                _class(1, "AAAA"), _class(2, "CCCC"), _class(3, "GGGG")
            ]},
        )
        self.assertEqual(result["status"], "multi_explanation")
        self.assertEqual(result["top_evidence_set"]["class_count"], 2)
        self.assertFalse(result["classes"][2]["in_top_evidence_set"])

    def test_weak_member_multiplicity_does_not_change_class_score(self) -> None:
        base = rank_block_aware_classes(
            [_row("AAAA", 5.0), _row("CCCC", 1.0)],
            {"classes": [_class(1, "AAAA", "CCCC")]},
        )
        expanded = rank_block_aware_classes(
            [_row("AAAA", 5.0), _row("CCCC", 1.0), _row("GGGG", 0.5)],
            {"classes": [_class(1, "AAAA", "CCCC", "GGGG")]},
        )
        self.assertEqual(
            base["classes"][0]["class_block_score"],
            expanded["classes"][0]["class_block_score"],
        )
        self.assertEqual(
            expanded["top_evidence_set"]["representative_sequence"], "AAAA"
        )

    def test_representative_is_an_observed_member(self) -> None:
        result = rank_block_aware_classes(
            [_row("AAAA", 5.0), _row("CCCC", 4.0)],
            {"classes": [_class(1, "AAAA", "CCCC")]},
        )
        representative = result["top_evidence_set"]["representative_sequence_sha256"]
        self.assertIn(representative, result["top_evidence_set"]["member_sequence_sha256"])

    def test_empty_classes_abstain(self) -> None:
        result = rank_block_aware_classes([], {"classes": []})
        self.assertEqual(result["status"], "non_identifiable")


if __name__ == "__main__":
    unittest.main()
