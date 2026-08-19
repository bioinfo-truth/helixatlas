from __future__ import annotations

import unittest

from helixatlas_path import (
    AbstainedSphereFactor,
    ExtractedSphereBubbleEvent,
    SphereBubbleExtractionResult,
    SphereBubblePathRelation,
    infer_joint_bubble_explanations,
    joint_inputs_from_extraction,
    merge_bubble_presence_opinions,
)


def event(factor_id: str, event_id: str, divergent=(20,), reads=("r1", "r2")):
    return ExtractedSphereBubbleEvent(
        event_id,
        factor_id,
        100,
        21,
        "a" * 64,
        "b" * 64,
        divergent,
        reads,
        tuple(f"m{i}" for i in range(7)),
        (27,) * len(reads),
        len(divergent) == 1,
    )


def extraction(events, abstained=(), neutral=()):
    return SphereBubbleExtractionResult(
        tuple(events),
        (),
        (),
        tuple(abstained),
        "semantic",
        {"status": "test"},
        neutral_factor_ids=tuple(neutral),
    )


class BubblePresenceMergeTests(unittest.TestCase):
    def test_neutral_multi_explanation_preserves_input_without_creating_path(self) -> None:
        extracted = extraction((), neutral=("f1",))
        joint = infer_joint_bubble_explanations((), ())
        result = merge_bubble_presence_opinions(("f1",), extracted, joint)

        self.assertTrue(result.h1_emitted)
        self.assertEqual(result.neutral_passthrough_factor_ids, ("f1",))
        self.assertEqual(result.retained_factor_ids, ("f1",))
        self.assertEqual(result.abstained_factor_ids, ())
        self.assertFalse(result.paths_created)
        self.assertFalse(result.audit["presence_created_by_plugin"])

    def test_isolated_unresolved_single_base_factor_cannot_emit_presence(self) -> None:
        extracted = extraction((event("f1", "e1"),))
        events, relations = joint_inputs_from_extraction(extracted)
        joint = infer_joint_bubble_explanations(events, relations)
        result = merge_bubble_presence_opinions(("f1",), extracted, joint)
        self.assertFalse(result.h1_emitted)
        self.assertEqual(result.unresolved_factor_ids, ("f1",))
        self.assertEqual(result.retained_factor_ids, ())
        self.assertTrue(result.output_is_input_subset)

    def test_compound_factor_passes_without_using_single_base_likelihood(self) -> None:
        extracted = extraction((event("f1", "e1", divergent=(20, 21)),))
        events, relations = joint_inputs_from_extraction(extracted)
        joint = infer_joint_bubble_explanations(events, relations)
        result = merge_bubble_presence_opinions(("f1",), extracted, joint)
        self.assertTrue(result.h1_emitted)
        self.assertEqual(result.compound_passthrough_factor_ids, ("f1",))
        self.assertFalse(result.paths_created)

    def test_linked_single_base_events_can_retain_biological_factors(self) -> None:
        extracted = extraction(
            tuple(event(f"f{i}", f"e{i}") for i in range(3))
        )
        events, _ = joint_inputs_from_extraction(extracted)
        relation = SphereBubblePathRelation(
            "path", tuple(row.event_id for row in events), ("r1", "r2")
        )
        joint = infer_joint_bubble_explanations(events, (relation,))
        result = merge_bubble_presence_opinions(
            ("f0", "f1", "f2"), extracted, joint
        )
        self.assertTrue(result.h1_emitted)
        self.assertEqual(result.biological_factor_ids, ("f0", "f1", "f2"))

    def test_abstained_compatible_factor_forces_explicit_abstention(self) -> None:
        extracted = extraction(
            (), (AbstainedSphereFactor("f1", 21, "ambiguous_event_coordinate"),)
        )
        joint = infer_joint_bubble_explanations((), ())
        result = merge_bubble_presence_opinions(("f1",), extracted, joint)
        self.assertFalse(result.h1_emitted)
        self.assertEqual(result.abstained_factor_ids, ("f1",))
        self.assertEqual(result.presence_status, "resource_or_extraction_unresolved")


if __name__ == "__main__":
    unittest.main()
