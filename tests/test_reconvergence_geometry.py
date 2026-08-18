from __future__ import annotations

import unittest

from helixatlas_path.reconvergence_geometry import (
    ReconvergenceGeometryConfig,
    score_reconvergence_geometry,
)


class ReconvergenceGeometryTests(unittest.TestCase):
    def test_branch_and_merge_create_multiple_histories(self) -> None:
        result = score_reconvergence_geometry(
            ["AAACCCAAA", "AAAGGGAAA"],
            ReconvergenceGeometryConfig(kmer=4, saturation_width=2),
        )
        self.assertTrue(result["geometry_only"])
        self.assertFalse(result["reads_or_caller_outcomes_accepted"])
        self.assertGreaterEqual(result["branch_node_count"], 1)
        self.assertGreaterEqual(result["merge_node_count"], 1)
        self.assertTrue(result["predicted_high_pressure"])

    def test_linear_identical_paths_have_one_walk(self) -> None:
        result = score_reconvergence_geometry(
            ["AAACCCGGG", "AAACCCGGG"],
            ReconvergenceGeometryConfig(kmer=4, saturation_width=2),
        )
        self.assertEqual(result["maximum_total_histories"], 1)
        self.assertEqual(result["complete_walk_count"], 1)
        self.assertFalse(result["predicted_high_pressure"])

    def test_mismatched_corridor_boundaries_are_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "share entrance and exit"):
            score_reconvergence_geometry(
                ["AAACCCAAA", "TTTGGGTTT"],
                ReconvergenceGeometryConfig(kmer=4),
            )


if __name__ == "__main__":
    unittest.main()
