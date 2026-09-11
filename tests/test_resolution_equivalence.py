from __future__ import annotations

import unittest

from helixatlas_path import (
    PairObservation,
    ResolutionNode,
    ResolutionPathEquivalence,
    SphereEvidenceConfig,
    build_pair_independent_e0,
    build_resolution_equivalence,
    late_bound_accepts_sequence,
    refine_resolution_with_paired_links,
    resolution_accepts_sequence,
)
from helixatlas_path.resolution_equivalence import coordinate_consensus
from pilot import reverse_complement


class ResolutionEquivalenceTests(unittest.TestCase):
    def setUp(self) -> None:
        self.major = "ACGTTGCACTGATCGTACGAGTCCATGGCATACCTGACTTAGCA"
        self.alternate = self.major[:15] + "A" + self.major[16:]
        self.config = SphereEvidenceConfig(
            kmer=5,
            path_start=0,
            path_end=len(self.major),
            minimum_edge_read_support=2,
            minimum_segment_nodes=5,
            maximum_insert_z=1.0,
            minimum_bridge_edges=5,
            maximum_bridge_edges=5,
        )
        pairs = []
        # Major-context reads make the entrance-to-exit carrier observable.
        for replicate in range(2):
            for index, start in enumerate(range(0, len(self.major) - 24, 10)):
                mate_start = min(start + 10, len(self.major) - 25)
                pairs.append(
                    PairObservation(
                        f"major:{replicate}:{index}",
                        self.major[start : start + 25],
                        reverse_complement(
                            self.major[mate_start : mate_start + 25]
                        ),
                    )
                )
        # Three molecules independently support the alternate local factor and
        # its relation to a downstream pathlet.
        pairs.extend(
            PairObservation(
                f"event:{index}",
                self.alternate[:25],
                reverse_complement(self.alternate[25:]),
            )
            for index in range(3)
        )
        self.pairs = pairs
        self.evidence = build_pair_independent_e0(
            self.pairs, self.major, self.config
        )
        self.resolution, self.audit = build_resolution_equivalence(
            self.evidence, self.major, self.config
        )

    def test_coordinate_lift_is_pair_independent_and_acyclic(self) -> None:
        self.assertFalse(self.resolution.pair_identity_used)
        self.assertFalse(self.audit["paths_materialized"])
        self.assertTrue(self.resolution.factor_classes)
        self.assertTrue(self.resolution.factor_classes[0].compatible)
        self.assertTrue(
            resolution_accepts_sequence(self.resolution, self.alternate)
        )
        self.assertTrue(
            all(
                edge.right.position == edge.left.position + 1
                for edge in self.resolution.observed_edges
            )
        )
        self.assertEqual(
            self.resolution.stored_state_count,
            len(self.resolution.nodes)
            + len(self.resolution.observed_edges)
            + len(self.resolution.transitions),
        )

    def test_same_sphere_node_can_exist_at_distinct_resolution_coordinates(self) -> None:
        repeated = ResolutionPathEquivalence(
            k=3,
            path_node_count=3,
            nodes=(ResolutionNode(0, "ATA"), ResolutionNode(2, "ATA")),
            observed_edges=(),
            start_nodes=(ResolutionNode(0, "ATA"),),
            accept_nodes=(ResolutionNode(2, "ATA"),),
            blocks=(),
            transitions=(),
            lifted_walks=(),
            factor_classes=(),
        )
        self.assertEqual(len(repeated.nodes), 2)
        self.assertEqual({node.kmer for node in repeated.nodes}, {"ATA"})

    def test_coordinate_consensus_matches_major(self) -> None:
        consensus = coordinate_consensus(self.resolution)
        self.assertEqual(consensus, self.major)

    def test_paired_opinions_refine_but_never_change_the_carrier(self) -> None:
        result = refine_resolution_with_paired_links(
            self.resolution,
            self.evidence,
            self.pairs,
            expected_insert_mean=44,
            insert_sd=1,
            config=self.config,
        )

        self.assertEqual(result.input_equivalence, self.resolution)
        self.assertTrue(result.output_factor_ids)
        self.assertTrue(result.output_is_input_subset)
        self.assertFalse(result.audit["carrier_changed_by_pair_plugin"])
        self.assertFalse(result.paths_materialized)
        factor = result.factor_results[0]
        self.assertEqual(factor.relevant_opinion_count, 3)
        self.assertEqual(factor.required_consensus, 3)
        self.assertEqual(factor.maximum_satisfied, 3)
        self.assertGreater(factor.compatibility_cache_hits, 0)
        self.assertGreater(factor.compatibility_cache_misses, 0)
        self.assertTrue(late_bound_accepts_sequence(result, self.alternate))

    def test_incompatible_fragment_geometry_does_not_create_a_path(self) -> None:
        result = refine_resolution_with_paired_links(
            self.resolution,
            self.evidence,
            self.pairs,
            expected_insert_mean=50,
            insert_sd=1,
            config=self.config,
        )

        self.assertFalse(result.output_factor_ids)
        self.assertTrue(result.output_is_input_subset)
        self.assertEqual(result.audit["opinions_with_members"], 0)
        self.assertFalse(late_bound_accepts_sequence(result, self.alternate))


if __name__ == "__main__":
    unittest.main()
