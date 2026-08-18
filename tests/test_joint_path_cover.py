from __future__ import annotations

import unittest

from helixatlas_path.joint_path_cover import (
    JointPathCoverConfig,
    _enumerate_denoised_paths,
    _minimum_path_cover,
    _pair_insert_compatible,
)
from helixatlas_path.residual_path import ResidualPathConfig
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement


class MinimumJointPathCoverTests(unittest.TestCase):
    def test_raw_linkage_ceiling_can_be_disabled_while_state_bounds_remain(self) -> None:
        config = JointPathCoverConfig(
            expected_insert_mean=220,
            maximum_linkage_classes=None,
            maximum_evidence_classes=128,
            maximum_partial_states=100_000,
            maximum_complete_paths=4096,
            maximum_cover_states=100_000,
        )
        self.assertIsNone(config.maximum_linkage_classes)
        self.assertEqual(config.maximum_evidence_classes, 128)
        self.assertEqual(config.maximum_partial_states, 100_000)

    def test_one_path_covering_all_classes_is_unique(self) -> None:
        result = _minimum_path_cover([(0b11, "path-a")], 0b11, 2)
        self.assertEqual(result["status"], "minimum_path_set_unique")
        self.assertEqual(result["minimum_component_count"], 1)
        self.assertEqual(result["witness_sequence_sha256"], ["path-a"])

    def test_two_paths_are_required_for_incompatible_classes(self) -> None:
        result = _minimum_path_cover(
            [(0b01, "path-a"), (0b10, "path-b")], 0b11, 2
        )
        self.assertEqual(result["minimum_component_count"], 2)
        self.assertTrue(result["unique_path_set"])

    def test_same_coverage_with_two_paths_is_not_unique(self) -> None:
        result = _minimum_path_cover(
            [(0b11, "path-a"), (0b11, "path-b")], 0b11, 2
        )
        self.assertEqual(result["minimum_component_count"], 1)
        self.assertEqual(result["status"], "minimum_path_set_multi_explanation")
        self.assertEqual(result["optimal_cover_count_capped"], 2)

    def test_uncovered_class_abstains(self) -> None:
        result = _minimum_path_cover([(0b01, "path-a")], 0b11, 2)
        self.assertEqual(result["status"], "search_incomplete_ambiguous")

    def test_exact_enumeration_keeps_both_unranked_branches(self) -> None:
        graph = {
            "AA": {"AC": object(), "AT": object()},
            "AC": {"CC": object()}, "AT": {"TT": object()},
            "CC": {"CG": object()}, "TT": {"TG": object()},
            "CG": {"GG": object()}, "TG": {"GG": object()},
        }
        edges = {
            (left, right) for left, values in graph.items() for right in values
        }
        result = _enumerate_denoised_paths(
            graph, "AA", "GG", edges,
            ResidualPathConfig(kmer=3, path_edges=4),
            JointPathCoverConfig(expected_insert_mean=10),
        )
        self.assertEqual(result["complete_path_count"], 2)
        self.assertFalse(result["rank_pruning_used"])

    def test_pair_insert_interval_accepts_only_compatible_geometry(self) -> None:
        sequence = "AAACCCGGGTTT"
        edges = [
            (sequence[index:index + 2], sequence[index + 1:index + 3])
            for index in range(len(sequence) - 2)
        ]
        pair = PairObservation(
            "fragment-1", sequence[:4], reverse_complement(sequence[6:10])
        )
        row = {"edges": edges}
        compatible, z_score = _pair_insert_compatible(
            row, {pair.pair_id: pair}, [pair.pair_id],
            JointPathCoverConfig(
                expected_insert_mean=10, insert_sd=1, read_length=4,
                minimum_mapping_kmers=1,
            ),
        )
        self.assertTrue(compatible)
        self.assertEqual(z_score, 0.0)
        incompatible, _ = _pair_insert_compatible(
            row, {pair.pair_id: pair}, [pair.pair_id],
            JointPathCoverConfig(
                expected_insert_mean=30, insert_sd=1, read_length=4,
                minimum_mapping_kmers=1,
            ),
        )
        self.assertFalse(incompatible)


if __name__ == "__main__":
    unittest.main()
