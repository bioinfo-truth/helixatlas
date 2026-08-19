from __future__ import annotations

import unittest

from helixatlas_path import (
    ExtractedSphereBubbleEvent,
    ObservedFactorPathlet,
    build_extracted_bubble_relations,
    compile_observed_factor_cover_class,
    joint_inputs_from_extraction,
    SphereBubbleExtractionResult,
)


def extracted(event_id: str, reads: tuple[str, ...], divergent=(20,)):
    return ExtractedSphereBubbleEvent(
        event_id,
        f"factor:{event_id}",
        100,
        21,
        "a" * 64,
        "b" * 64,
        divergent,
        reads,
        ("major:1", "major:2"),
        (27,) * len(reads),
        len(divergent) == 1,
    )


class SphereBubbleExtractionTests(unittest.TestCase):
    def test_partial_pathlets_form_a_complete_two_source_cover(self) -> None:
        rows = (
            ObservedFactorPathlet("left:1", 0, 4, 0, 100),
            ObservedFactorPathlet("left:2", 0, 4, 1, 100),
            ObservedFactorPathlet("right:1", 2, 6, 0, 100),
            ObservedFactorPathlet("right:2", 2, 6, 1, 100),
        )
        result = compile_observed_factor_cover_class("factor", 6, rows)

        self.assertEqual(result.status, "unique_complete_cover")
        self.assertEqual(
            result.complete_alternatives[0].edge_read_support,
            (2, 2, 4, 4, 2, 2),
        )
        self.assertFalse(
            any(row.factor_start_edge == 0 and row.factor_end_edge == 6 for row in rows)
        )

    def test_coordinate_conflict_is_preserved_as_two_cover_explanations(self) -> None:
        rows = tuple(
            ObservedFactorPathlet(f"{coordinate}:{replicate}", 0, 3, 0, coordinate)
            for coordinate in (100, 120)
            for replicate in range(2)
        )
        result = compile_observed_factor_cover_class("factor", 3, rows)

        self.assertEqual(result.status, "multiple_complete_covers")
        self.assertEqual(
            tuple(row.coordinate_start for row in result.complete_alternatives),
            (100, 120),
        )

    def test_duplicate_source_does_not_inflate_edge_support(self) -> None:
        duplicate = ObservedFactorPathlet("same-read", 0, 3, 0, 100)
        result = compile_observed_factor_cover_class(
            "factor", 3, (duplicate, duplicate)
        )

        self.assertEqual(result.status, "incomplete_local_cover")
        self.assertEqual(result.alternatives[0].edge_read_support, (1, 1, 1))

    def test_local_relation_requires_shared_read_provenance(self) -> None:
        events = (extracted("e1", ("r1", "r2")), extracted("e2", ("r1", "r3")))
        local, paired = build_extracted_bubble_relations(events, ())
        self.assertEqual(len(local), 1)
        self.assertEqual(local[0].shared_read_ids, ("r1",))
        self.assertEqual(paired, ())

        broken = (extracted("e1", ("a", "b")), extracted("e2", ("c", "d")))
        local, _ = build_extracted_bubble_relations(broken, ())
        self.assertEqual(local, ())

    def test_paired_relation_connects_existing_opposite_mate_events(self) -> None:
        events = (extracted("e1", ("left",)), extracted("e2", ("right",)))
        local, paired = build_extracted_bubble_relations(
            events, (("fragment", "left", "right"),)
        )
        self.assertEqual(local, ())
        self.assertEqual(len(paired), 1)
        self.assertEqual(paired[0].paired_fragment_ids, ("fragment",))

    def test_compound_event_is_preserved_but_not_adapted_to_v21l(self) -> None:
        single = extracted("single", ("r1", "r2"))
        compound = extracted("compound", ("r1", "r2"), divergent=(20, 21))
        extraction = SphereBubbleExtractionResult(
            (single, compound), (), (), (), "semantic", {"status": "test"}
        )
        events, relations = joint_inputs_from_extraction(extraction)
        self.assertEqual(tuple(row.event_id for row in events), ("single",))
        self.assertEqual(relations, ())


if __name__ == "__main__":
    unittest.main()
