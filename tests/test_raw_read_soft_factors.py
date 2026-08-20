from __future__ import annotations

import itertools
import unittest

from helixatlas_path.raw_read_soft_factors import (
    RawReadSoftFactorConfig,
    build_raw_read_soft_factors,
    extract_raw_read_soft_factor_graph,
    raw_soft_factors_accept_sequence,
)
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement


class RawReadSoftFactorTests(unittest.TestCase):
    @staticmethod
    def _pair(pair_id: str, inward: str, quality: str | None = None) -> PairObservation:
        quality = quality or "I" * len(inward)
        return PairObservation(
            pair_id,
            inward,
            reverse_complement(inward),
            quality,
            quality[::-1],
        )

    def test_single_read_creates_a_soft_local_event_without_replication(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        alternate = "AAAACCTCGGGGTTTT"
        result = build_raw_read_soft_factors(
            [self._pair("fragment-1", alternate)],
            major,
            RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major)),
        )

        self.assertGreater(result.audit["path_event_alternative_count"], 0)
        self.assertTrue(raw_soft_factors_accept_sequence(result, alternate, kmer=3))
        self.assertFalse(result.audit["minimum_read_support_used"])
        self.assertFalse(result.audit["coordinate_vote_threshold_used"])

    def test_repeat_read_retains_every_coordinate_as_one_choice_variable(self) -> None:
        major = "AAAACCCCAAAACCCC"
        read = "AAAACCCC"
        result = build_raw_read_soft_factors(
            [self._pair("fragment-1", read)],
            major,
            RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major)),
        )
        r1 = next(row for row in result.reads if row.mate == "r1")
        placements = [
            row for row in result.placements if row.observation_id == r1.observation_id
        ]
        component = next(
            row for row in result.components
            if row.component_id.startswith("read-placement:")
            and r1.observation_id in row.alternatives[0].source_ids
        )

        self.assertGreater(len(placements), 1)
        self.assertEqual(len(component.alternatives), len(placements))
        self.assertEqual(
            set(result.merge.component_posterior(component.component_id)),
            {row.placement_id for row in placements},
        )

    def test_quality_changes_relative_weight_without_deleting_either_path(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        alternate = "AAAACCTCGGGGTTTT"
        config = RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major))
        high = build_raw_read_soft_factors(
            [self._pair("high", alternate, "I" * len(alternate))], major, config
        )
        low = build_raw_read_soft_factors(
            [self._pair("low", alternate, "+" * len(alternate))], major, config
        )
        high_event = next(
            row for row in high.components
            if row.component_id.startswith("path-event:")
            and row.boundary.start_coordinate == 3
            and row.boundary.end_coordinate == 7
        )
        low_event = next(
            row for row in low.components
            if row.component_id.startswith("path-event:")
            and row.boundary.start_coordinate == 3
            and row.boundary.end_coordinate == 7
        )
        high_posterior = high.merge.component_posterior(high_event.component_id)
        low_posterior = low.merge.component_posterior(low_event.component_id)
        high_alt = next(key for key in high_posterior if key != "major")
        low_alt = next(key for key in low_posterior if key != "major")

        self.assertGreater(high_posterior[high_alt], low_posterior[low_alt])
        self.assertGreater(high_posterior["major"], 0.0)
        self.assertGreater(low_posterior["major"], 0.0)

    def test_unanchored_read_remains_an_explicit_unplaced_component(self) -> None:
        major = "AAAAAAAAAAAAAAAA"
        read = "CCCCCCCC"
        result = build_raw_read_soft_factors(
            [self._pair("fragment-1", read)],
            major,
            RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major)),
        )

        self.assertGreater(result.audit["unplaced_read_count"], 0)
        self.assertTrue(any(row.offset is None for row in result.placements))
        self.assertTrue(all(
            row.applicability == "unresolved" for row in result.opinions
        ))

    def test_pair_and_input_order_do_not_change_pair_independent_state(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        first = self._pair("fragment-1", "AAAACCTCGGGG")
        second = self._pair("fragment-2", "CCCCGGGGTTTT")
        config = RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major))
        forward = extract_raw_read_soft_factor_graph([first, second], major, config)
        reverse = extract_raw_read_soft_factor_graph([second, first], major, config)

        self.assertEqual(forward.to_dict(), reverse.to_dict())
        self.assertEqual(forward.audit, reverse.audit)
        self.assertTrue(all(
            opinion.plugin_id == "raw-read-soft-factor"
            for opinion in forward.opinions
        ))

    def test_multiple_one_sided_reads_form_an_ordered_local_path_cover(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        alternate = "AAAACCTCGGGGTTTT"
        pairs = [
            self._pair("left", alternate[0:8]),
            self._pair("right", alternate[4:12]),
        ]
        config = RawReadSoftFactorConfig(
            kmer=3, path_start=0, path_end=len(major)
        )
        result = build_raw_read_soft_factors(pairs, major, config)

        self.assertTrue(result.pathlets)
        self.assertTrue(all(
            not (row.left_major_anchor and row.right_major_anchor)
            for row in result.pathlets
        ))
        self.assertTrue(any(
            row.start_coordinate == 3
            and row.end_coordinate == 7
            and len(row.observation_ids) > 1
            for row in result.covers
        ))
        self.assertTrue(raw_soft_factors_accept_sequence(result, alternate, kmer=3))
        self.assertGreater(result.audit["multi_read_path_cover_count"], 0)
        self.assertFalse(result.audit["global_path_combinations_materialized"])

    def test_multi_read_path_cover_is_input_order_invariant(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        alternate = "AAAACCTCGGGGTTTT"
        pairs = (
            self._pair("left", alternate[0:8]),
            self._pair("right", alternate[4:12]),
        )
        config = RawReadSoftFactorConfig(
            kmer=3, path_start=0, path_end=len(major)
        )
        outputs = [
            extract_raw_read_soft_factor_graph(list(order), major, config).to_dict()
            for order in itertools.permutations(pairs)
        ]

        self.assertEqual(outputs[0], outputs[1])

    def test_adjacent_pathlets_join_by_one_sphere_shift(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        alternate = "AAAACCTCGGGGTTTT"
        graph = extract_raw_read_soft_factor_graph(
            [
                self._pair("left", alternate[0:7]),
                self._pair("right", alternate[5:12]),
            ],
            major,
            RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major)),
        )

        self.assertGreater(graph.audit["path_cover_shift_join_count"], 0)
        self.assertTrue(any(
            "sphere_shift" in row.join_kinds for row in graph.covers
        ))

    def test_incompatible_partial_walks_do_not_form_the_truth_cover(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        alternate = "AAAACCTCGGGGTTTT"
        incompatible_right = list(alternate[5:12])
        incompatible_right[0] = "A" if incompatible_right[0] != "A" else "C"
        config = RawReadSoftFactorConfig(
            kmer=3, path_start=0, path_end=len(major)
        )
        result = build_raw_read_soft_factors(
            [
                self._pair("left", alternate[0:7]),
                self._pair("right", "".join(incompatible_right)),
            ],
            major,
            config,
        )

        self.assertFalse(raw_soft_factors_accept_sequence(result, alternate, kmer=3))
        self.assertGreater(result.audit["residual_count"], 0)

    def test_no_target_major_placements_do_not_support_a_non_major_cover(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        graph = extract_raw_read_soft_factor_graph(
            [
                self._pair("left", major[0:8]),
                self._pair("right", major[4:12]),
            ],
            major,
            RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major)),
        )

        placements = {row.placement_id: row for row in graph.placements}
        self.assertTrue(graph.proposals)
        self.assertTrue(all(
            placements[row.placement_id].anchor_log_weight < 0.0
            for row in graph.proposals
        ))
        self.assertTrue(all(
            not row.event_ids
            for row in graph.placements if row.anchor_log_weight == 0.0
        ))
        self.assertFalse(graph.audit["minimum_read_support_used"])


if __name__ == "__main__":
    unittest.main()
