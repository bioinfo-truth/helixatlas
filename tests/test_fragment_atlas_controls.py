"""Validate the replay controls, including the separation of intra- and inter-window savings."""

import unittest

from scripts.fragment_atlas_controls import fingerprint, scientific_task, second_seed_costs


class AtlasControlsTests(unittest.TestCase):
    def test_cross_window_savings_use_fresh_second_window(self):
        def step(executions, across=0):
            return {
                "atlas": {
                    "counters": {
                        "raw_overlap.executions": executions,
                        "raw_overlap.cross_window_hits": across,
                        "raw_overlap.cross_seed_group_hits": across,
                    }
                }
            }

        result = second_seed_costs(step(20), step(3, 4), step(7))["raw_overlap"]
        self.assertEqual(result["warm_saves_vs_fresh_on"], 4)
        self.assertEqual(result["warm_saves_vs_off"], 17)
        self.assertEqual(result["cross_seed_group_hits"], 4)

    def test_digest_keeps_physical_alternatives(self):
        original = {
            "seed": "r1",
            "status": "unresolved",
            "window": {"placements": {"x": [1, 2]}},
            "work": {"hits": 8},
            "timings": {"solve_seconds": 3.1},
        }
        other = original | {"timings": {"solve_seconds": 1.3}}
        self.assertEqual(fingerprint(scientific_task(original)), fingerprint(scientific_task(other)))
        other = original | {"window": {"placements": {"x": [1]}}}
        self.assertNotEqual(fingerprint(scientific_task(original)), fingerprint(scientific_task(other)))
