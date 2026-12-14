import unittest
from collections import Counter

from scripts import fragment_shape_corridor_controls as corridor
from scripts import fragment_shape_search_controls as ctl
from scripts import fragment_whole_scaling as m4


class PhysicalCrossingTest(unittest.TestCase):
    def test_same_single_arm_marginals_have_different_paired_true_phases(self):
        def score(c):
            p = ctl.crossing_panel(c)
            rows = [r for _, r in m4.rows_for(p)]
            return (
                Counter((r.r1, r.q1) for r in rows),
                Counter((r.r2, r.q2) for r in rows),
                Counter((r.r1, r.r2) for r in rows),
                ctl.phase_truth(p, p.sites),
            )

        cis, trans = map(score, ("cis_crossings", "trans_crossings"))
        self.assertEqual(cis[:2], trans[:2])
        self.assertNotEqual(cis[2], trans[2])
        for r, only in ((cis, ["AA", "GG"]), (trans, ["AG", "GA"])):
            self.assertEqual(r[3]["allowed"], [only])
            self.assertEqual(len(r[3]["bridge_ids"]), 4)
            self.assertEqual(len(r[3]["independent_starts"]), 2)

    def test_unique_physical_owners_are_distinct_from_start_geometry(self):
        for name, owners, starts, count in [("no_phase_bridge", 0, 0, 2), ("one_start_256", 256, 1, 1)]:
            p = ctl.crossing_panel(name)
            raw = ctl.phase_truth(p, p.sites)
            self.assertEqual(len(raw["bridge_ids"]), owners)
            self.assertEqual(len(raw["allowed"]), count)
            self.assertEqual(len(raw["independent_starts"]), starts)

    def test_known_corridor_is_not_crossed_by_a_single_mate(self):
        for case, alt in zip(corridor.CASES, (0, 2), strict=True):
            p = corridor.panel(case)
            self.assertGreater(p.sites[1] - p.sites[0], 150)
            raw = ctl.phase_truth(p, p.sites)
            self.assertEqual(Counter(raw["bridge_ids"].values())["GG"], alt)
            self.assertEqual(Counter(raw["bridge_ids"].values())["AA"], 2)
            for exposed in (True, False):
                results = corridor.known_corridor(p, None, True)["decisions"]
                pred = [
                    v for v in results if v["exposed"] == exposed and v["predicted"] == "different_route"
                ]
                self.assertEqual(
                    {r["name"] for r in pred},
                    {n for n, alleles in raw["bridge_ids"].items() if alleles == "GG"},
                )

    def test_literal_offset_handles_signed_repeat_and_touch(self):
        self.assertEqual(corridor.literal_offsets("CAC", "ACAC", 2), [-1, 1])
        self.assertEqual(corridor.literal_offsets("AA", "CC", 0), [-2, 2])
        self.assertEqual(corridor.literal_offsets("AA", "AA", 3), [])


if __name__ == "__main__":
    unittest.main()
