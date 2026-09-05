from __future__ import annotations

import unittest
from collections import Counter

from helixatlas_path.lazy_lift import LazyOccurrenceLift, detect_cycle


def _lift() -> LazyOccurrenceLift:
    return LazyOccurrenceLift(
        cycle_offset={"X40": 40, "X0": 0},
        copy_starts=[150, 300],
        repeat_length=150,
        left_anchor_pos={"L1": 40},
        right_anchor_pos={"R2": 450},
    )


class LazyOccurrenceLiftTests(unittest.TestCase):
    def test_occurrences_lifts_cycle_into_copies(self):
        lift = _lift()
        # X40 sits at offset 40 of each of the two copies -> positions 190, 340
        self.assertEqual(lift.occurrences("X40"), [190, 340])
        # not on the cycle -> no occurrences
        self.assertEqual(lift.occurrences("absent"), [])

    def test_backward_anchor_places_last_copy(self):
        lift = _lift()
        # R2 in the right flank (450) propagates -110 to place R1 = X40 in copy 1
        p = lift.place("X40", "R2", partner_offset=+110)
        self.assertTrue(p.resolved)
        self.assertEqual(p.kind, "repeat")
        self.assertEqual(p.occurrence, 1)

    def test_forward_anchor_places_first_copy(self):
        lift = _lift()
        # R1 in the left flank (40) propagates +110 to place R2 = X0 in copy 0
        p = lift.place("X0", "L1", partner_offset=-110)
        self.assertTrue(p.resolved)
        self.assertEqual(p.kind, "repeat")
        self.assertEqual(p.occurrence, 0)

    def test_lone_repeat_read_abstains(self):
        lift = _lift()
        p = lift.place("X40")
        self.assertFalse(p.resolved)
        self.assertEqual(p.kind, "repeat")
        self.assertIsNone(p.occurrence)

    def test_unique_flank_read_resolved(self):
        lift = _lift()
        p = lift.place("L1")
        self.assertTrue(p.resolved)
        self.assertEqual(p.kind, "flank")
        self.assertIsNone(p.occurrence)

    def test_place_is_transient_no_state_stored(self):
        lift = _lift()
        before = set(lift.__dict__)
        lift.place("X40", "R2", partner_offset=+110)
        lift.place("X40")
        self.assertEqual(set(lift.__dict__), before)

    def test_spaced_copies_place_across_spacer(self):
        # natural-repeat layout: flank1(100) + X(123) + spacer(371) + X(123) + flank2
        lift = LazyOccurrenceLift(
            cycle_offset={"X40": 40, "X10": 10},
            copy_starts=[100, 594],
            repeat_length=123,
            left_anchor_pos={"L0": 0},
            right_anchor_pos={"R2": 744},
        )
        # X40 in copy 2 sits at 594 + 40 = 634; R2 at 744 propagates -110
        p = lift.place("X40", "R2", partner_offset=+110)
        self.assertTrue(p.resolved)
        self.assertEqual(p.occurrence, 1)
        # X10 in copy 1 sits at 100 + 10 = 110; L0 at 0 propagates +110
        q = lift.place("X10", "L0", partner_offset=-110)
        self.assertTrue(q.resolved)
        self.assertEqual(q.occurrence, 0)

    def test_detect_cycle_by_flow_ratio(self):
        weight = Counter({"unique": 10, "repeat": 21, "borderline": 11})
        detected = detect_cycle(weight, "unique", threshold=1.5)
        self.assertEqual(detected, {"repeat"})
        # empty reference (no coverage) -> no cycle
        self.assertEqual(detect_cycle(weight, "absent"), set())


if __name__ == "__main__":
    unittest.main()
