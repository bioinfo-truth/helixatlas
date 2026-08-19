from __future__ import annotations

import unittest

from helixatlas_path import (
    SphereBubbleEvent,
    SphereBubblePathRelation,
    infer_joint_bubble_explanations,
)


def event(event_id: str, quality: int = 27, molecules=("m1", "m2")):
    return SphereBubbleEvent(event_id, 7, 2, (quality, quality), molecules)


class SphereJointDenoiseTests(unittest.TestCase):
    def test_single_high_quality_bubble_is_unresolved_not_presence(self) -> None:
        result = infer_joint_bubble_explanations((event("e0"),), ())
        self.assertEqual(result.unresolved_event_ids, ("e0",))
        self.assertEqual(result.presence_supported_relation_ids, ())

    def test_shared_molecules_support_one_biological_path(self) -> None:
        events = tuple(event(f"e{i}") for i in range(3))
        relation = SphereBubblePathRelation(
            "path", tuple(row.event_id for row in events), ("m1", "m2")
        )
        result = infer_joint_bubble_explanations(events, (relation,))
        self.assertEqual(result.biological_event_ids, ("e0", "e1", "e2"))
        self.assertEqual(result.presence_supported_relation_ids, ("path",))
        self.assertFalse(result.paths_created)

    def test_paired_links_connect_distant_bubbles_without_creating_them(self) -> None:
        events = (
            event("left", molecules=("l1", "l2")),
            event("right", molecules=("r1", "r2")),
        )
        relation = SphereBubblePathRelation(
            "paired-path", ("left", "right"), paired_link_count=2
        )
        result = infer_joint_bubble_explanations(events, (relation,))
        self.assertEqual(result.presence_supported_relation_ids, ("paired-path",))
        self.assertFalse(result.audit["pair_links_create_events"])
        self.assertEqual(result.audit["reference_candidate_count"], 0)

    def test_unlinked_bubbles_do_not_pool_abundance(self) -> None:
        events = tuple(
            event(f"e{i}", molecules=(f"m{i}a", f"m{i}b")) for i in range(3)
        )
        result = infer_joint_bubble_explanations(events, ())
        self.assertEqual(result.biological_event_ids, ())
        self.assertEqual(result.unresolved_event_ids, ("e0", "e1", "e2"))

    def test_low_quality_single_bubble_is_error_favoring(self) -> None:
        result = infer_joint_bubble_explanations((event("e0", quality=10),), ())
        self.assertEqual(result.error_event_ids, ("e0",))

    def test_relation_order_is_invariant_and_unknown_events_are_rejected(self) -> None:
        events = (event("a"), event("b"))
        relation = SphereBubblePathRelation("path", ("a", "b"), ("m1", "m2"))
        forward = infer_joint_bubble_explanations(events, (relation,))
        reverse = infer_joint_bubble_explanations(tuple(reversed(events)), (relation,))
        self.assertEqual(forward, reverse)
        with self.assertRaises(ValueError):
            infer_joint_bubble_explanations(
                events, (SphereBubblePathRelation("bad", ("a", "missing")),)
            )


if __name__ == "__main__":
    unittest.main()
