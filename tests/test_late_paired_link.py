from __future__ import annotations

import itertools
import unittest

from helixatlas_path.late_paired_link import (
    LatePairedLinkConfig,
    publish_late_paired_link_opinions,
)
from helixatlas_path.local_topk_inference import infer_local_top_k
from helixatlas_path.raw_read_soft_factors import (
    RawReadSoftFactorConfig,
    extract_raw_read_soft_factor_graph,
)
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement


class LatePairedLinkTests(unittest.TestCase):
    @staticmethod
    def _pair(
        pair_id: str,
        first_inward: str,
        second_inward: str | None = None,
    ) -> PairObservation:
        second_inward = second_inward or first_inward
        return PairObservation(
            pair_id,
            first_inward,
            reverse_complement(second_inward),
            "I" * len(first_inward),
            "I" * len(second_inward),
        )

    @staticmethod
    def _config(length: int) -> RawReadSoftFactorConfig:
        return RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=length)

    def test_expected_insert_reweights_two_existing_repeat_placements(self) -> None:
        major = "AAAACCCCAAAACCCC"
        pair = self._pair("molecule-1", "AAAACCCC")
        graph = extract_raw_read_soft_factor_graph(
            [pair], major, self._config(len(major))
        )
        result = publish_late_paired_link_opinions(
            graph, [pair], LatePairedLinkConfig(16.0, 1.0)
        )
        relation = result.opinions[0].relations[0]
        placements = {row.placement_id: row for row in graph.placements}
        weights = {
            (placements[left].offset, placements[right].offset): weight
            for left, right, weight in relation.pair_log_weights
        }

        self.assertGreater(weights[(0, 8)], weights[(0, 0)])
        self.assertFalse(result.audit["candidate_set_changed"])
        self.assertEqual(
            result.audit["candidate_alternative_count_before"],
            result.audit["candidate_alternative_count_after"],
        )
        self.assertEqual(graph.components, result.output_graph.components)

    def test_unique_coordinate_pair_retains_a_symbolic_scaffold(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        pair = self._pair("molecule-1", major)
        graph = extract_raw_read_soft_factor_graph(
            [pair],
            major,
            RawReadSoftFactorConfig(
                kmer=len(major) - 1, path_start=0, path_end=len(major)
            ),
        )
        result = publish_late_paired_link_opinions(
            graph, [pair], LatePairedLinkConfig(16.0, 2.0)
        )

        self.assertEqual(result.audit["fragment_scaffold_count"], 1)
        self.assertEqual(result.audit["relation_count"], 0)
        scaffold = result.scaffolds[0]
        self.assertEqual(len(scaffold.interpretations), 1)
        self.assertEqual(scaffold.status, "registered")
        self.assertIsNotNone(
            scaffold.interpretations[0].unresolved_internal_node_count
        )
        self.assertFalse(
            result.audit["symbolic_bridges_materialized_as_sequences"]
        )

    def test_scaffold_identity_survives_endpoint_lift_as_reads_grow_path(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        scaffold_pair = self._pair(
            "molecule-1", "AAAACCTC", "GGGGTTTT"
        )
        helper_pair = self._pair("molecule-2", "ACCTCGGG")
        config = self._config(len(major))
        sparse_graph = extract_raw_read_soft_factor_graph(
            [scaffold_pair], major, config
        )
        grown_graph = extract_raw_read_soft_factor_graph(
            [scaffold_pair, helper_pair], major, config
        )
        sparse_result = publish_late_paired_link_opinions(
            sparse_graph, [scaffold_pair], LatePairedLinkConfig(16.0, 2.0)
        )
        grown_result = publish_late_paired_link_opinions(
            grown_graph, [scaffold_pair], LatePairedLinkConfig(16.0, 2.0)
        )
        sparse = sparse_result.scaffolds[0]
        grown = grown_result.scaffolds[0]

        self.assertEqual(sparse.scaffold_id, grown.scaffold_id)
        self.assertEqual(grown.status, "lifted")
        self.assertGreater(
            len(grown.endpoint_lifts), len(sparse.endpoint_lifts)
        )
        self.assertGreater(
            len(grown.path_constraints), len(sparse.path_constraints)
        )
        self.assertTrue(any(
            row.bridge_resolution_gain > 0 for row in grown.interpretations
        ))
        self.assertEqual(
            sparse_graph.components, sparse_result.output_graph.components
        )
        self.assertEqual(
            grown_graph.components, grown_result.output_graph.components
        )

    def test_wide_insert_distribution_is_a_softer_opinion(self) -> None:
        major = "AAAACCCCAAAACCCC"
        pair = self._pair("molecule-1", "AAAACCCC")
        graph = extract_raw_read_soft_factor_graph(
            [pair], major, self._config(len(major))
        )
        narrow = publish_late_paired_link_opinions(
            graph, [pair], LatePairedLinkConfig(16.0, 1.0)
        )
        wide = publish_late_paired_link_opinions(
            graph, [pair], LatePairedLinkConfig(16.0, 20.0)
        )

        self.assertLess(
            wide.audit["maximum_relation_log_weight_range"],
            narrow.audit["maximum_relation_log_weight_range"],
        )

    def test_all_equally_incompatible_placements_publish_neutral(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        alternate = "AAAACCTCGGGGTTTT"
        pair = self._pair("molecule-1", alternate)
        graph = extract_raw_read_soft_factor_graph(
            [pair], major, self._config(len(major))
        )
        result = publish_late_paired_link_opinions(
            graph, [pair], LatePairedLinkConfig(30.0, 1.0)
        )

        self.assertEqual(result.opinions[0].applicability, "neutral")
        self.assertFalse(result.opinions[0].relations)
        self.assertEqual(result.audit["relation_count"], 0)

    def test_missing_mate_has_no_jurisdiction(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        pair = PairObservation(
            "molecule-1",
            "AAAACCCC",
            "NNNNNNNN",
            "I" * 8,
            "I" * 8,
        )
        graph = extract_raw_read_soft_factor_graph(
            [pair], major, self._config(len(major))
        )
        result = publish_late_paired_link_opinions(
            graph, [pair], LatePairedLinkConfig(12.0, 2.0)
        )

        self.assertEqual(result.opinions[0].applicability, "unresolved")
        self.assertFalse(result.opinions[0].relations)
        self.assertEqual(result.audit["missing_mate_opinion_count"], 1)

    def test_duplicate_physical_molecule_is_counted_once(self) -> None:
        major = "AAAACCCCAAAACCCC"
        pair = self._pair("molecule-1", "AAAACCCC")
        graph = extract_raw_read_soft_factor_graph(
            [pair], major, self._config(len(major))
        )
        result = publish_late_paired_link_opinions(
            graph, [pair, pair], LatePairedLinkConfig(16.0, 1.0)
        )

        self.assertEqual(result.audit["physical_molecule_input_count"], 2)
        self.assertEqual(result.audit["physical_molecule_count"], 1)
        self.assertEqual(result.audit["opinion_count"], 1)
        self.assertEqual(result.audit["exact_duplicate_molecule_rows_collapsed"], 1)

    def test_pair_and_opinion_order_are_exactly_invariant(self) -> None:
        major = "AAAACCCCAAAACCCC"
        pairs = (
            self._pair("molecule-1", "AAAACCCC"),
            self._pair("molecule-2", "CCCCAAAA"),
        )
        graph = extract_raw_read_soft_factor_graph(
            list(pairs), major, self._config(len(major))
        )
        outputs = [
            publish_late_paired_link_opinions(
                graph,
                list(order),
                LatePairedLinkConfig(16.0, 1.0),
            ).to_dict()
            for order in itertools.permutations(pairs)
        ]

        self.assertEqual(outputs[0], outputs[1])

    def test_local_topk_consumes_paired_placement_relation_once(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        alternate = "AAAACCTCGGGGTTTT"
        pair = self._pair("molecule-1", alternate)
        graph = extract_raw_read_soft_factor_graph(
            [pair], major, self._config(len(major))
        )
        paired = publish_late_paired_link_opinions(
            graph, [pair], LatePairedLinkConfig(16.0, 1.0)
        )
        result = infer_local_top_k(paired.output_graph)

        self.assertEqual(result.audit["paired_placement_relation_count"], 1)
        self.assertEqual(
            result.audit["maximum_placement_network_assignment_count"], 9
        )
        self.assertTrue(all(
            len(row.paired_placement_relation_ids) == 1 for row in result.blocks
        ))
        self.assertFalse(result.audit["global_hypothesis_combinations_materialized"])


if __name__ == "__main__":
    unittest.main()
