from __future__ import annotations

import unittest

import numpy as np

from helixatlas_path import PairObservation, geometry_summary, observability, simulate_pairs


class PathBenchmarkTests(unittest.TestCase):
    def test_nominal_250_insert_is_not_clipped_to_300(self) -> None:
        sequence = "ACGT" * 150
        rows = simulate_pairs(
            sequence,
            coverage=50,
            error_rate=0.002,
            insert_mean=250,
            insert_sd=0,
            rng=np.random.default_rng(7),
            prefix="test",
            source="minor",
        )
        self.assertTrue(rows)
        self.assertEqual({row.realized_insert for row in rows}, {250})
        self.assertEqual({row.overlap_bases for row in rows}, {50})
        self.assertEqual({row.unsequenced_gap_bases for row in rows}, {0})
        self.assertEqual(geometry_summary(rows)["mean_realized_insert"], 250.0)

    def test_gapped_fragment_geometry_is_explicit(self) -> None:
        rows = simulate_pairs(
            "ACGT" * 150,
            coverage=20,
            error_rate=0.01,
            insert_mean=500,
            insert_sd=0,
            rng=np.random.default_rng(8),
            prefix="test",
            source="major",
        )
        self.assertEqual({row.unsequenced_gap_bases for row in rows}, {200})
        self.assertEqual({row.overlap_bases for row in rows}, {0})

    def test_observability_is_computed_from_reads_only(self) -> None:
        truth = "A" * 20 + "CGTACGTACG" + "T" * 20
        complete = [PairObservation("p", truth, truth, "I" * len(truth), "I" * len(truth))]
        missing = [PairObservation("p", truth[:24], truth[:24], "I" * 24, "I" * 24)]
        self.assertTrue(observability(complete, truth, 21)["all_truth_edges_observed"])
        result = observability(missing, truth, 21)
        self.assertFalse(result["all_truth_edges_observed"])
        self.assertLess(result["truth_edge_observable_fraction"], 1.0)

    def test_seeded_simulation_is_reproducible(self) -> None:
        arguments = dict(
            sequence="ACGT" * 150,
            coverage=5,
            error_rate=0.01,
            insert_mean=220,
            insert_sd=30,
            prefix="test",
            source="minor",
        )
        left = simulate_pairs(rng=np.random.default_rng(9), **arguments)
        right = simulate_pairs(rng=np.random.default_rng(9), **arguments)
        self.assertEqual(left, right)


if __name__ == "__main__":
    unittest.main()
