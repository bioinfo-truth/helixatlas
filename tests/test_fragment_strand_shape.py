import unittest

from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_strand_directions import K, aligned_placements, direction_cloud
from scripts.fragment_strand_shape import window_groups
from scripts.fragment_strand_shape_validation import fixture, run_fixture


class FragmentStrandShapeTests(unittest.TestCase):
    def test_contact_without_observed_second_exit(self):
        seed, rows, _ = fixture(2, linked=True)
        partial = [row for i, row in enumerate(rows) if i % 2 == 0 or i % 4 == 3]
        result, _ = run_fixture(seed, partial)
        self.assertEqual(result["work"]["incoming_junctions"], 1)
        self.assertEqual(result["work"]["outgoing_junctions"], 0)
        self.assertEqual(result["junctions"], [])

    def test_aligned_interior_keeps_both_placements_but_observed_arms_separate_routes(self):
        seed, rows, core = fixture(2, linked=True, extra_links=1)
        pair = seed.r1, seed.r2
        patches, _ = window_groups({seed.pair_id: pair}, rows, K)
        patch = patches[seed.pair_id]
        states, _ = direction_cloud(pair, patch)
        self.assertEqual(states[core[:K]], ["multiple", "no_separation_observed"])
        self.assertEqual(states[core[-K:]], ["no_separation_observed", "multiple"])
        config = GrowthConfig(minimum_insert=216, maximum_insert=216)
        candidates = aligned_placements(seed, patch, states, config)
        self.assertEqual(candidates[rows[1].pair_id], [((-1, 65), False)])
        self.assertEqual(candidates[rows[2].pair_id], [((-2, 64), False)])
        actual, _ = run_fixture(seed, rows)
        self.assertEqual(actual["placements"], {rows[2].pair_id: [((-2, 64), False)]})
