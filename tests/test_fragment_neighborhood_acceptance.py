"""Independent semantic/oracle checks for fragment-defined local neighborhoods."""
from dataclasses import replace
import itertools
import math
import unittest

from helixatlas_path.fragment_neighborhood import (
    NeighborhoodConfig,
    NeighborQuery,
    RegionId,
    build_fragment_neighborhood,
    refine_fragment_neighborhood,
    implicit_neighbors,
    evaluate_neighbors,
    evaluate_neighbor_combinations,
)
from helixatlas_path.solver import PairObservation


class FragmentNeighborhoodAcceptanceTests(unittest.TestCase):
    seed = PairObservation("seed", "ACG", "CCC")  # Oriented R2=GGG, not a shared frame.

    def build(self, observations=(), seed=None, **config):
        return build_fragment_neighborhood(
            seed or self.seed, observations, NeighborhoodConfig(k=3, radius=16, **config)
        )

    @staticmethod
    def response(result, targets, molecule):
        combo = next(c for c in result.combinations if c.successors == targets)
        return next(r for r in combo.responses if r.molecule_id == molecule)

    def test_lazy_sphere_neighbors_agree_with_direct_strings(self):
        for letters in itertools.product("ACGT", repeat=3):
            node = "".join(letters)
            self.assertEqual(implicit_neighbors(node, "outgoing"), tuple(node[1:] + b for b in "ACGT"))
            self.assertEqual(implicit_neighbors(node, "incoming"), tuple(b + node[:-1] for b in "ACGT"))
        with self.assertRaises(ValueError):
            implicit_neighbors("ACN", "outgoing")
        with self.assertRaises(ValueError):
            implicit_neighbors("ACG", "sideways")

    def test_unobserved_neighbors_remain_one_class_of_four_legal_members(self):
        initial = self.build()
        region = RegionId("R1", 0, "ACG")
        for direction in ("incoming", "outgoing"):
            result = evaluate_neighbors(initial, region, direction)
            self.assertEqual(len(result.combinations), 4)
            self.assertEqual(len(result.classes), 1)
            self.assertEqual(len(result.classes[0].members), 4)
            self.assertTrue(all(r.applicability == "neutral" for c in result.combinations for r in c.responses))
        self.assertIsNone(initial.skeleton.bridge.sequence)

    def test_partial_overlap_informs_an_internal_region_without_full_seed(self):
        seed = PairObservation("seed", "AACGTACG", "CCC")
        partial = PairObservation("partial", "CGTT", "TTTTT")
        self.assertNotIn(seed.r1, partial.r1)
        updated = self.build([partial], seed=seed)
        region = RegionId("R1", 2, "CGT")
        self.assertTrue(any(r.region_id == region and r.successor == "GTT" and r.molecule_id == "partial"
                            for r in updated.observed_relations))
        result = evaluate_neighbors(updated, region)
        self.assertEqual({c.successors for c in result.combinations}, {("GTA",), ("GTC",), ("GTG",), ("GTT",)})
        self.assertEqual(self.response(result, ("GTT",), "partial").log_weight, 0)
        self.assertLess(self.response(result, ("GTA",), "partial").log_weight, 0)
        self.assertEqual(updated.seed_origin_status, "unresolved")

    def test_repeated_kmer_occurrences_and_off_region_layouts_are_preserved(self):
        seed = PairObservation("seed", "AACGTACG", "CCC")
        repeat = PairObservation("repeat", "ACGT", "TTTTT")
        problem = self.build([repeat], seed=seed)
        self.assertTrue({RegionId("R1", 1, "ACG"), RegionId("R1", 5, "ACG")}
                        <= {r.region_id for r in problem.regions})
        self.assertEqual({p.start for p in problem.placements if p.molecule_id == "repeat" and p.mate == "R1"}, {1, 5})
        result = evaluate_neighbors(problem, RegionId("R1", 1, "ACG"))
        opinion = self.response(result, ("CGT",), "repeat")
        self.assertEqual(opinion.applicability, "ambiguous_scope")
        self.assertTrue(any(o.log_weight is None for o in opinion.layout_opinions))
        self.assertEqual(problem.genome_copy_status, "unresolved")

    def test_joint_profile_cannot_combine_winners_from_different_repeat_placements(self):
        # One physical read offers AA OR CC flanks around two ACG occurrences.
        # The AC/CA combinations require choosing a different placement per side.
        molecule = PairObservation("dual", "AACGATTTTCACGC", "TTTTT")
        problem = self.build([molecule])
        region = RegionId("R1", 0, "ACG")
        left = evaluate_neighbors(problem, region, "incoming")
        right = evaluate_neighbors(problem, region, "outgoing")
        for incoming in ("AAC", "CAC"):
            self.assertEqual(self.response(left, (incoming,), "dual").log_weight, 0)
        for outgoing in ("CGA", "CGC"):
            self.assertEqual(self.response(right, (outgoing,), "dual").log_weight, 0)
        joint = evaluate_neighbor_combinations(problem, (
            NeighborQuery(region, "incoming"), NeighborQuery(region, "outgoing"),
        ))
        self.assertEqual(len(joint.combinations), 16)
        self.assertEqual(self.response(joint, ("AAC", "CGA"), "dual").log_weight, 0)
        self.assertEqual(self.response(joint, ("CAC", "CGC"), "dual").log_weight, 0)
        expected_one_error = math.log((0.01 / 3) / 0.99)
        self.assertAlmostEqual(self.response(joint, ("AAC", "CGC"), "dual").log_weight, expected_one_error)
        self.assertAlmostEqual(self.response(joint, ("CAC", "CGA"), "dual").log_weight, expected_one_error)
        self.assertIsNone(problem.skeleton.bridge.sequence)

    def test_all_overlapping_conditional_kmers_obey_a_direct_base_coordinate_oracle(self):
        seed = PairObservation("seed", "ACGAA", "CCC")
        problem = self.build(seed=seed)
        queries = (NeighborQuery(RegionId("R1", 0, "ACG")), NeighborQuery(RegionId("R1", 2, "GAA")))
        result = evaluate_neighbor_combinations(problem, queries)
        self.assertEqual(len(result.combinations), 16)
        for combo in result.combinations:
            coordinates = {}
            consistent = True
            # Independent spelling oracle, including source overlap and neighbor nodes.
            for offset, source, neighbor in ((0, "ACG", combo.successors[0]), (2, "GAA", combo.successors[1])):
                for begin, sequence in ((offset, source), (offset + 1, neighbor)):
                    for index, base in enumerate(sequence, begin):
                        if index in coordinates and coordinates[index] != base:
                            consistent = False
                        coordinates[index] = base
            self.assertEqual(combo.status == "conditional_compatible", consistent)

    def test_two_relation_descriptions_of_one_base_do_not_double_count_its_evidence(self):
        seed = PairObservation("seed", "ACGTACG", "CCC")
        problem = self.build(seed=seed)
        outgoing = NeighborQuery(RegionId("R1", 0, "ACG"), "outgoing")
        incoming = NeighborQuery(RegionId("R1", 4, "ACG"), "incoming")
        single = evaluate_neighbor_combinations(problem, (outgoing,))
        both = evaluate_neighbor_combinations(problem, (outgoing, incoming))
        single_response = self.response(single, ("CGA",), "seed")
        joint_response = self.response(both, ("CGA", "AAC"), "seed")
        self.assertLess(single_response.log_weight, 0)
        self.assertAlmostEqual(single_response.log_weight, joint_response.log_weight)

    def test_independent_raw_frames_cannot_turn_into_a_measured_bridge(self):
        problem = self.build()
        self.assertTrue(problem.joint_layouts)
        self.assertTrue(all(layout.implied_insert is None and layout.relation_status == "symbolic_unresolved"
                            for layout in problem.joint_layouts))
        self.assertIsNone(problem.skeleton.bridge.sequence)

    def test_fragment_geometry_matches_direct_seed_relative_coordinates(self):
        observed_seed = "ACGTTGCA"
        seed = PairObservation("seed", observed_seed, "CCC")
        first, oriented_second = "ACGA", "TGCA"
        new = PairObservation("new", first, "TGCA")
        problem = self.build([new], seed=seed, expected_insert=5, insert_sd=2)
        layouts = [layout for layout in problem.joint_layouts if layout.molecule_id == "new"]
        self.assertEqual(len(layouts), 1)
        # Direct positions of the exact ACG/TGC anchors, independent of placement generation.
        direct_insert = observed_seed.index("TGC") + len(oriented_second) - observed_seed.index("ACG")
        expected = math.log(0.05 + 0.95 * math.exp(-0.5 * ((direct_insert - 5) / 2) ** 2))
        self.assertEqual(layouts[0].implied_insert, direct_insert)
        self.assertAlmostEqual(layouts[0].geometry_log_weight, expected)
        result = evaluate_neighbors(problem, RegionId("R1", 0, "ACG"))
        self.assertAlmostEqual(self.response(result, ("CGA",), "new").log_weight, expected)
        self.assertIsNone(problem.skeleton.bridge.sequence)

    def test_zero_quality_is_neutral_and_cannot_delete_legal_neighbors(self):
        seed = PairObservation("seed", "AACGTACG", "CCC")
        new = PairObservation("zero", "CGTT", "TTTTT", "!!!!")
        result = evaluate_neighbors(self.build([new], seed=seed), RegionId("R1", 2, "CGT"))
        self.assertEqual(len(result.combinations), 4)
        self.assertTrue(all(self.response(result, (target,), "zero").log_weight == 0
                            for target in implicit_neighbors("CGT")))

    def test_identical_reads_with_distinct_molecule_ids_preserve_independent_ownership(self):
        a = PairObservation("a", "ACGT", "TTTTT")
        b = replace(a, pair_id="b")
        one, two = self.build([a]), self.build([a, b])
        self.assertEqual(one.regions, two.regions)
        result = evaluate_neighbors(two, RegionId("R1", 0, "ACG"))
        self.assertTrue(all({r.molecule_id for r in c.responses} == {"seed", "a", "b"}
                            for c in result.combinations))
        for target in implicit_neighbors("ACG"):
            self.assertEqual(self.response(result, (target,), "a").log_weight,
                             self.response(result, (target,), "b").log_weight)

    def test_refinement_grows_observed_regions_without_implicit_unobserved_edges(self):
        initial = self.build()
        observation = PairObservation("extension", "ACGTT", "TTTTT")
        updated = refine_fragment_neighborhood(initial, [observation])
        self.assertTrue({r.region_id for r in initial.regions} < {r.region_id for r in updated.regions})
        # Every reported observed edge must literally occur in its original read.
        read_index = {r.observation_id: r for r in updated.reads}
        for relation in updated.observed_relations:
            read = read_index[relation.observation_id]
            if relation.direction == "outgoing":
                self.assertEqual(read.sphere_walk[relation.read_index], relation.region_id.node)
                self.assertEqual(read.sphere_walk[relation.read_index + 1], relation.successor)
            else:
                self.assertEqual(read.sphere_walk[relation.read_index], relation.region_id.node)
                self.assertEqual(read.sphere_walk[relation.read_index - 1], relation.successor)

    def test_duplicates_order_and_batches_do_not_change_the_problem(self):
        a = PairObservation("a", "AACGA", "TTTTT")
        b = PairObservation("b", "CACGC", "TTTTT")
        one = self.build([a, b])
        self.assertEqual(one, self.build([b, a, a, b]))
        self.assertEqual(one, refine_fragment_neighborhood(refine_fragment_neighborhood(self.build(), [a]), [b]))
        with self.assertRaises(ValueError):
            refine_fragment_neighborhood(one, [replace(a, r1="CACGA")])

    def test_unrelated_observation_does_not_change_seed_response_partition(self):
        initial = self.build()
        unrelated = PairObservation("unrelated", "TTTTT", "TTTTT")
        updated = refine_fragment_neighborhood(initial, [unrelated])
        region = RegionId("R1", 0, "ACG")
        before, after = evaluate_neighbors(initial, region), evaluate_neighbors(updated, region)
        self.assertEqual([c.members for c in before.classes], [c.members for c in after.classes])
        self.assertTrue(all(self.response(after, (target,), "unrelated").applicability == "neutral"
                            for target in implicit_neighbors("ACG")))

    def test_outside_radius_bases_cannot_secretly_vote_in_a_local_query(self):
        problem = build_fragment_neighborhood(
            self.seed, [PairObservation("beyond", "ACGT", "TTTTT")],
            NeighborhoodConfig(k=3, radius=0),
        )
        self.assertTrue(any(r.reason == "outside_seed_relative_radius" for r in problem.residuals))
        result = evaluate_neighbors(problem, RegionId("R1", 0, "ACG"))
        self.assertEqual(len(result.classes), 1)
        self.assertTrue(all(self.response(result, (target,), "beyond").applicability == "neutral"
                            for target in implicit_neighbors("ACG")))

    def test_invalid_region_identity_cannot_alias_a_real_integer_offset(self):
        for args in (("R1", True, "ACG"), ("R1", 0.0, "ACG"),
                     ("other", 0, "ACG"), ("R1", 0, "ACN")):
            with self.subTest(args=args), self.assertRaises(ValueError):
                RegionId(*args)

    def test_build_and_query_budgets_never_return_partial_answers(self):
        over = self.build(max_regions=1)
        self.assertEqual(over.status, "resource_unresolved")
        self.assertFalse(over.regions)
        self.assertIsNone(over.skeleton.bridge.sequence)
        queries = (NeighborQuery(RegionId("R1", 0, "ACG"), "incoming"),
                   NeighborQuery(RegionId("R1", 0, "ACG"), "outgoing"))
        for cap in ({"max_combinations": 4}, {"max_evaluations": 4}):
            result = evaluate_neighbor_combinations(self.build(**cap), queries)
            self.assertEqual(result.status, "resource_unresolved")
            self.assertFalse(result.combinations)
            self.assertFalse(result.classes)


if __name__ == "__main__":
    unittest.main()
