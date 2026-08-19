from __future__ import annotations

import unittest

from helixatlas_path import (
    PairObservation,
    SphereEvidenceConfig,
    SpherePathEquivalence,
    build_pair_independent_e0,
    contract_e0_with_paired_links,
)
from kmer_sphere_v21e_pair_geometry import _broken_links
from pilot import reverse_complement


class PairIndependentSphereEvidenceTests(unittest.TestCase):
    def setUp(self) -> None:
        self.major = "AACCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGGTT"
        self.alternate = self.major[:8] + "T" + self.major[9:]
        self.config = SphereEvidenceConfig(
            kmer=3,
            path_start=0,
            path_end=len(self.major),
            minimum_edge_read_support=2,
            minimum_segment_nodes=5,
            maximum_insert_z=1.0,
            maximum_filter_states=10_000,
        )
        event_left = self.alternate[:15]
        event_right = reverse_complement(self.alternate[25:40])
        self.pairs = [
            PairObservation("event:1", event_left, event_right),
            PairObservation(
                "bridge",
                self.alternate[10:25],
                reverse_complement(self.alternate[20:35]),
            ),
            PairObservation("event:2", event_left, event_right),
        ]

    def test_e0_hides_mate_identity_and_retains_replicated_local_branch(self) -> None:
        correct = build_pair_independent_e0(self.pairs, self.major, self.config)
        broken = build_pair_independent_e0(
            _broken_links(self.pairs), self.major, self.config
        )

        self.assertEqual(
            correct.language.membership_sha256,
            broken.language.membership_sha256,
        )
        self.assertEqual(correct.language.state_sha256, broken.language.state_sha256)
        self.assertTrue(correct.replicated_specific_edges)
        self.assertTrue(correct.language.accepts_sequence(self.alternate))
        self.assertFalse(correct.audit["pair_identity_used"])

    def test_correct_pairs_contract_e0_without_expanding_graph(self) -> None:
        evidence = build_pair_independent_e0(self.pairs, self.major, self.config)
        result = contract_e0_with_paired_links(
            evidence,
            self.pairs,
            expected_insert_mean=40,
            insert_sd=1,
            config=self.config,
        )

        self.assertTrue(result.constraints)
        self.assertEqual(result.audit["pair_witness_width"], 2)
        self.assertGreaterEqual(result.audit["input_alternative_count"], 1)
        self.assertGreaterEqual(result.audit["output_alternative_count"], 1)
        self.assertEqual(
            result.audit["merge_rule"],
            "per_local_factor_maximum_paired_link_consensus_with_bounded_null_fraction",
        )
        self.assertEqual(
            result.audit["compatibility"]["maximum_pair_null_fraction"], 0.2
        )
        self.assertTrue(
            all(
                count >= 2
                for count in result.audit["compatibility"][
                    "factor_scoped_constraint_counts"
                ].values()
            )
        )
        self.assertTrue(result.language.accepts_sequence(self.alternate))
        self.assertTrue(result.merge.output_is_input_subset)
        self.assertEqual(
            result.audit["graph_states_before"], result.audit["graph_states_after"]
        )
        self.assertFalse(result.audit["paths_materialized"])

    def test_one_tandem_read_cannot_manufacture_replicated_edge_support(self) -> None:
        repeated = "ATATATATATATATAT"
        language = SpherePathEquivalence.from_ungrouped_reads(
            (repeated,),
            3,
            entrance_kmers=(repeated[:3],),
            exit_kmers=(repeated[-3:],),
        )
        self.assertEqual(max(row[2] for row in language.edge_support), 1)


if __name__ == "__main__":
    unittest.main()
