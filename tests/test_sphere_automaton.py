from __future__ import annotations

import inspect
import random
import unittest

from helixatlas_path import (
    OrderedSphereWalkConstraint,
    OrderedSphereWalkPlugin,
    PairedSphereLinkConstraint,
    PairedSphereLinkPlugin,
    SpherePathAlternative,
    SpherePathEquivalence,
    SpherePathUnionEquivalence,
    SphereBridgeWalk,
    bounded_sphere_bridge_walks,
    merge_sphere_constraint_opinions,
    publish_sphere_constraint_opinions,
    sequence_to_kmer_walk,
)


class SpherePathEquivalenceTests(unittest.TestCase):
    def setUp(self) -> None:
        # The observed edge union contains four A-to-C explanations, including
        # two recombinant walks.  No candidate genome is supplied.
        self.reads = ("AACGTT", "AACCGGTT")
        self.e0 = SpherePathEquivalence.from_ungrouped_reads(
            self.reads,
            2,
            entrance_kmers=("AA",),
            exit_kmers=("TT",),
        )

    def test_read_spells_an_ordered_sphere_walk_without_alignment(self) -> None:
        self.assertEqual(
            sequence_to_kmer_walk("AACGTT", 2),
            ("AA", "AC", "CG", "GT", "TT"),
        )

    def test_e0_is_pair_independent_and_read_order_invariant(self) -> None:
        relinked = SpherePathEquivalence.from_ungrouped_reads(
            reversed(self.reads),
            2,
            entrance_kmers=("AA",),
            exit_kmers=("TT",),
        )
        self.assertEqual(self.e0.membership_sha256, relinked.membership_sha256)
        self.assertEqual(self.e0.state_sha256, relinked.state_sha256)
        self.assertEqual(self.e0.path_count(), 4)

    def test_a_to_c_contracts_to_a_b_c_without_materializing_paths(self) -> None:
        checkpoint = OrderedSphereWalkConstraint(
            "read:B",
            ("AC", "CC", "CG", "GG"),
            ("read:B:1", "read:B:2"),
        )
        contracted = self.e0.with_ordered_constraints((checkpoint,))

        self.assertEqual(contracted.state_count, self.e0.state_count)
        self.assertEqual(contracted.edge_count, self.e0.edge_count)
        self.assertEqual(contracted.path_count(), 1)
        self.assertTrue(contracted.accepts_sequence("AACCGGTT"))
        self.assertFalse(contracted.accepts_sequence("AACGTT"))
        self.assertFalse(contracted.summary()["paths_materialized"])

    def test_paths_are_only_exposed_by_a_lazy_generator(self) -> None:
        paths = self.e0.iter_paths()
        self.assertTrue(inspect.isgenerator(paths))
        self.assertEqual(next(paths).sequence, "AACCGGTT")
        self.assertFalse(self.e0.summary()["paths_materialized"])

    def test_bounded_bridge_keeps_all_theoretical_paths_as_macro_edges(self) -> None:
        walks = bounded_sphere_bridge_walks("AA", "TT", 3, maximum_walks=4)
        self.assertEqual(len(walks), 4)
        bridged = self.e0.with_bridge_walks(
            tuple(
                SphereBridgeWalk("coordinate-gap:3", walk) for walk in walks
            ),
            maximum_used=1,
        )

        self.assertEqual(bridged.state_count, self.e0.state_count)
        self.assertEqual(bridged.bridge_walk_count, 4)
        self.assertEqual(bridged.path_count(), self.e0.path_count() + 4)
        self.assertTrue(bridged.accepts_sequence("AACTT"))
        self.assertIn("AACTT", {row.sequence for row in bridged.iter_paths()})
        self.assertFalse(bridged.summary()["paths_materialized"])

    def test_bounded_bridge_refuses_unbounded_middle_sequence_space(self) -> None:
        self.assertEqual(
            bounded_sphere_bridge_walks("AA", "TT", 6, maximum_walks=4),
            (),
        )

    def test_theoretical_bridge_interior_cannot_manufacture_evidence(self) -> None:
        bridge = SphereBridgeWalk(
            "coordinate-gap:3",
            sequence_to_kmer_walk("AACTT", 2),
        )
        bridged = self.e0.with_bridge_walks((bridge,), maximum_used=1)
        constrained = bridged.with_ordered_constraints(
            (OrderedSphereWalkConstraint("unobserved-interior", ("AC", "CT")),)
        )

        self.assertTrue(bridged.accepts_sequence("AACTT"))
        self.assertFalse(constrained.accepts_sequence("AACTT"))

    def test_narrow_pair_is_a_subset_of_wide_pair_and_e0(self) -> None:
        narrow_link = PairedSphereLinkConstraint(
            "pair:narrow",
            ("AA", "AC"),
            ("GT", "TT"),
            1,
            1,
            ("fragment:1",),
        )
        wide_link = PairedSphereLinkConstraint(
            "pair:wide",
            ("AA", "AC"),
            ("GT", "TT"),
            1,
            3,
            ("fragment:1",),
        )
        narrow = self.e0.with_paired_constraints((narrow_link,))
        wide = self.e0.with_paired_constraints((wide_link,))
        e0_paths = {row.sequence for row in self.e0.iter_paths()}
        narrow_paths = {row.sequence for row in narrow.iter_paths()}
        wide_paths = {row.sequence for row in wide.iter_paths()}

        self.assertEqual(narrow_paths, {"AACGTT"})
        self.assertEqual(wide_paths, e0_paths)
        self.assertLessEqual(narrow_paths, wide_paths)
        self.assertLessEqual(wide_paths, e0_paths)
        self.assertEqual(narrow.state_count, self.e0.state_count)
        self.assertEqual(wide.state_count, self.e0.state_count)

    def test_pair_only_cannot_create_a_local_path_class(self) -> None:
        empty = SpherePathEquivalence.empty(2)
        link = PairedSphereLinkConstraint("pair:orphan", ("AA",), ("TT",), 0, 10)
        contracted = empty.with_paired_constraints((link,))
        self.assertFalse(contracted.compatibility())
        self.assertEqual(list(contracted.iter_paths()), [])

    def test_outer_union_preserves_alternatives_without_multiplying_support(
        self,
    ) -> None:
        short = self.e0.with_ordered_constraints(
            (OrderedSphereWalkConstraint("short", ("AC", "CG")),)
        )
        long = self.e0.with_ordered_constraints(
            (OrderedSphereWalkConstraint("long", ("AC", "CC", "CG", "GG")),)
        )
        union = SpherePathUnionEquivalence(
            self.e0,
            tuple(
                sorted(
                    (
                        SpherePathAlternative("long", long, ("factor:long",)),
                        SpherePathAlternative("short", short, ("factor:short",)),
                    )
                )
            ),
        )

        self.assertTrue(union.accepts_sequence("AACGTT"))
        self.assertTrue(union.accepts_sequence("AACCGGTT"))
        self.assertEqual(union.supporting_alternative_count("AACGTT"), 1)
        self.assertEqual(union.supporting_alternative_count("AACCGGTT"), 1)
        self.assertEqual(union.state_count, self.e0.state_count)
        self.assertFalse(
            union.summary()["evidence_weights_combined_across_alternatives"]
        )

    def test_maximum_paired_support_selects_consensus_without_subset_enumeration(
        self,
    ) -> None:
        constraints = (
            PairedSphereLinkConstraint("short:1", ("AA", "AC"), ("GT", "TT"), 1, 1),
            PairedSphereLinkConstraint("short:2", ("AA", "AC"), ("GT", "TT"), 1, 1),
            PairedSphereLinkConstraint("long", ("AA", "AC"), ("GG", "GT"), 2, 2),
        )
        scored = self.e0.with_paired_constraints(
            constraints
        ).with_paired_support_threshold(0)
        audit = scored.maximum_paired_support_audit()
        consensus = scored.with_paired_support_threshold(audit["maximum_satisfied"])

        self.assertEqual(audit["maximum_satisfied"], 2)
        self.assertTrue(consensus.accepts_sequence("AACGTT"))
        self.assertFalse(consensus.accepts_sequence("AACCGGTT"))
        self.assertEqual(consensus.state_count, self.e0.state_count)

    def test_plugins_publish_on_one_snapshot_and_merge_symbolically(self) -> None:
        checkpoint = OrderedSphereWalkPlugin(
            "local",
            (OrderedSphereWalkConstraint("read:B", ("AC", "CC", "CG", "GG")),),
        )
        pair = PairedSphereLinkPlugin(
            "pair",
            (
                PairedSphereLinkConstraint(
                    "pair:wide", ("AA", "AC"), ("GT", "TT"), 1, 3
                ),
            ),
        )
        opinions = publish_sphere_constraint_opinions(self.e0, (checkpoint, pair))
        self.assertEqual(
            {row.input_membership_sha256 for row in opinions},
            {self.e0.membership_sha256},
        )

        forward, first = merge_sphere_constraint_opinions(self.e0, opinions)
        reverse, second = merge_sphere_constraint_opinions(self.e0, reversed(opinions))
        self.assertEqual(forward.membership_sha256, reverse.membership_sha256)
        self.assertEqual(first, second)
        self.assertTrue(first.output_is_input_subset)
        self.assertFalse(first.paths_materialized)
        self.assertEqual(first.graph_state_count_before, first.graph_state_count_after)
        self.assertEqual(forward.path_count(), 1)

    def test_merge_rejects_stale_opinion(self) -> None:
        plugin = OrderedSphereWalkPlugin(
            "local",
            (OrderedSphereWalkConstraint("read:B", ("AC", "CG")),),
        )
        opinions = publish_sphere_constraint_opinions(self.e0, (plugin,))
        changed = self.e0.with_ordered_constraints(
            (OrderedSphereWalkConstraint("read:other", ("CG", "GT")),)
        )
        with self.assertRaisesRegex(ValueError, "stale sphere constraint opinion"):
            merge_sphere_constraint_opinions(changed, opinions)

    def test_cycles_remain_symbolic_and_require_a_bounded_output_request(self) -> None:
        cyclic = SpherePathEquivalence.from_ungrouped_reads(
            ("AACAA", "AATT"),
            2,
            entrance_kmers=("AA",),
            exit_kmers=("TT",),
        )
        self.assertFalse(cyclic.is_acyclic)
        self.assertTrue(cyclic.compatibility())
        with self.assertRaisesRegex(ValueError, "maximum edge bound"):
            list(cyclic.iter_paths())
        bounded = list(cyclic.iter_paths(maximum_edges=8))
        self.assertTrue(bounded)
        self.assertLessEqual(cyclic.state_count, 5)

    def test_exponential_member_count_does_not_expand_stored_graph(self) -> None:
        dense = SpherePathEquivalence(
            k=1,
            node_labels=("A", "C", "G", "T"),
            transitions=tuple(
                sorted(
                    {
                        (0, 1),
                        (0, 2),
                        (1, 1),
                        (1, 2),
                        (1, 3),
                        (2, 1),
                        (2, 2),
                        (2, 3),
                    }
                )
            ),
            start_states=(0,),
            accept_states=(3,),
        )
        self.assertEqual(
            dense.path_count(cap=1_000_000, maximum_edges=24),
            1_000_000,
        )
        self.assertEqual(dense.state_count, 4)
        self.assertEqual(
            len(list(dense.iter_paths(limit=3, maximum_edges=24))),
            3,
        )
        self.assertFalse(dense.summary()["paths_materialized"])

    def test_streaming_a_long_linear_walk_does_not_use_python_recursion(self) -> None:
        generator = random.Random(20260819)
        sequence = "".join(generator.choice("ACGT") for _ in range(2_000))
        language = SpherePathEquivalence.from_ungrouped_reads((sequence,), 21)
        streamed = next(language.iter_paths(limit=1))
        self.assertEqual(streamed.sequence, sequence)
        self.assertEqual(language.path_count(), 1)


if __name__ == "__main__":
    unittest.main()
