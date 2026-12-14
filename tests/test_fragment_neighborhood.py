"""Semantic fixtures, not a biological qualification of local inference."""
import math
import unittest
from dataclasses import replace

from pilot import reverse_complement
from helixatlas_path.solver import PairObservation
from helixatlas_path.fragment_neighborhood import (
    NeighborhoodConfig, RegionId, NeighborQuery, implicit_neighbors,
    build_fragment_neighborhood, refine_fragment_neighborhood,
    evaluate_neighbors, evaluate_neighbor_combinations,
)


def pair(name, first, second="TTT", q1="", q2=""):
    return PairObservation(name, first, reverse_complement(second), q1, q2[::-1])


def response(combo, name):
    return next(r for r in combo.responses if r.molecule_id == name)


class NeighborhoodTest(unittest.TestCase):
    def test_implicit_sphere_neighbors_without_support(self):
        self.assertEqual(implicit_neighbors("ACG"), ("CGA", "CGC", "CGG", "CGT"))
        self.assertEqual(implicit_neighbors("ACG", "incoming"), ("AAC", "CAC", "GAC", "TAC"))
        p = build_fragment_neighborhood(pair("seed", "ACG"))
        region = RegionId("R1", 0, "ACG")
        for direction in ("incoming", "outgoing"):
            e = evaluate_neighbors(p, region, direction)
            self.assertEqual(len(e.combinations), 4)
            self.assertEqual(len(e.classes), 1)
            self.assertEqual(len(e.classes[0].members), 4)
            self.assertTrue(all(response(c, "seed").applicability == "neutral" for c in e.combinations))
        self.assertEqual(p.observed_relations, ())
        self.assertIsNone(p.skeleton.bridge.sequence)

    def test_every_seed_internal_occurrence_is_a_distinct_region(self):
        p = build_fragment_neighborhood(pair("seed", "AACGTACG"))
        regions = {r.region_id for r in p.regions}
        self.assertIn(RegionId("R1", 1, "ACG"), regions)
        self.assertIn(RegionId("R1", 5, "ACG"), regions)
        self.assertEqual({r.region_id.offset for r in p.regions if r.region_id.node == "ACG"}, {1, 5})

    def test_partial_read_recruits_internal_branch_without_full_seed(self):
        seed = pair("seed", "AACGTACG")
        initial = build_fragment_neighborhood(seed)
        p = refine_fragment_neighborhood(initial, [pair("new", "CGTT")])
        source = RegionId("R1", 2, "CGT")
        self.assertTrue(any(r.region_id == source and r.neighbor == "GTT" and
                            r.molecule_id == "new" for r in p.observed_relations))
        self.assertIn(RegionId("R1", 3, "GTT"), {r.region_id for r in p.regions})
        result = evaluate_neighbors(p, source)
        self.assertEqual(len(result.combinations), 4)
        scores = {c.neighbors[0]: response(c, "new").log_weight for c in result.combinations}
        self.assertEqual(scores["GTT"], 0)
        self.assertLess(scores["GTA"], 0)
        self.assertEqual(result.status, "conflicting_conditional_evidence_unresolved")
        self.assertEqual(p.seed_origin_status, "unresolved")

    def test_same_molecule_mutually_exclusive_repeat_placements_joint_oracle(self):
        seed = pair("seed", "ACG")
        # Exact raw read provides AA and CC layouts, not AC or CA phase.
        observation = pair("repeat", "AACGATTTTCACGC")
        p = build_fragment_neighborhood(seed, [observation])
        region = RegionId("R1", 0, "ACG")
        self.assertEqual(len([x for x in p.placements if x.molecule_id == "repeat" and x.mate == "R1" and x.seed_mate == "R1"]), 2)
        incoming = evaluate_neighbors(p, region, "incoming")
        outgoing = evaluate_neighbors(p, region, "outgoing")
        self.assertEqual([response(c, "repeat").log_weight for c in incoming.combinations][:2], [0, 0])
        self.assertEqual([response(c, "repeat").log_weight for c in outgoing.combinations][:2], [0, 0])
        joint = evaluate_neighbor_combinations(p, [NeighborQuery(region, "incoming"), NeighborQuery(region)])
        weights = {c.neighbors: response(c, "repeat").log_weight for c in joint.combinations}
        self.assertEqual(len(weights), 16)
        self.assertEqual(weights["AAC", "CGA"], 0)
        self.assertEqual(weights["CAC", "CGC"], 0)
        self.assertLess(weights["AAC", "CGC"], 0)
        self.assertLess(weights["CAC", "CGA"], 0)
        self.assertIsNone(p.skeleton.bridge.sequence)
        self.assertEqual(p.genome_copy_status, "unresolved")

    def test_off_region_layouts_are_not_zero_weight_counterevidence(self):
        seed = pair("seed", "ACGTTACG")
        p = build_fragment_neighborhood(seed, [pair("new", "ACGA")])
        q = evaluate_neighbors(p, RegionId("R1", 0, "ACG"))
        for combo in q.combinations:
            r = response(combo, "new")
            self.assertEqual(r.applicability, "ambiguous_scope")
            self.assertTrue(any(o.log_weight is None and o.applicability == "neutral" for o in r.layout_opinions))
        mismatch = next(c for c in q.combinations if c.neighbors == ("CGT",))
        self.assertLess(response(mismatch, "new").log_weight, 0)

    def test_pair_geometry_is_evaluated_in_same_joint_layout(self):
        seed = pair("seed", "ACGTTGCA")
        p = build_fragment_neighborhood(seed, [pair("new", "ACGA", "TGCA")],
            NeighborhoodConfig(expected_insert=8, insert_sd=2))
        layout = next(x for x in p.joint_layouts if x.molecule_id == "new")
        self.assertEqual(layout.implied_insert, 8)
        self.assertEqual(layout.geometry_log_weight, 0)
        self.assertEqual(layout.relation_status, "conditional_same_seed_frame")
        q = evaluate_neighbors(p, RegionId("R1", 0, "ACG"))
        self.assertTrue(all(response(c, "new").layout_opinions[0].layout == layout for c in q.combinations))

    def test_logic_oracle_checks_nonadjacent_overlapping_assignments(self):
        p = build_fragment_neighborhood(pair("seed", "ACGAA"))
        q = evaluate_neighbor_combinations(p, [RegionId("R1", 0, "ACG"), RegionId("R1", 2, "GAA")])
        candidate = next(c for c in q.combinations if c.neighbors == ("CGT", "AAA"))
        self.assertEqual(candidate.status, "conditional_logical_incompatible")
        self.assertEqual(candidate.responses, ())
        self.assertEqual(len(q.combinations), 16)

    def test_id_duplicate_order_and_incremental_invariance(self):
        seed = pair("seed", "ACG")
        a, b = pair("a", "AACGA"), pair("b", "CACGC")
        p = build_fragment_neighborhood(seed, [a, b, a])
        rebuilt = refine_fragment_neighborhood(build_fragment_neighborhood(seed, [b]), [a])
        self.assertEqual(p, rebuilt)
        q = evaluate_neighbors(p, RegionId("R1", 0, "ACG"))
        self.assertTrue(all(len(c.responses) == 3 for c in q.combinations))
        with self.assertRaises(ValueError):
            refine_fragment_neighborhood(p, [pair("a", "AACGT")])

    def test_unrelated_evidence_has_no_local_relations(self):
        p = build_fragment_neighborhood(pair("seed", "ACG"), [pair("far", "CCC", "GGG")])
        self.assertTrue(any(r.reason == "no_seed_kmer_anchor" and r.molecule_id == "far" for r in p.residuals))
        q = evaluate_neighbors(p, RegionId("R1", 0, "ACG"))
        self.assertTrue(all(response(c, "far").applicability == "neutral" for c in q.combinations))
        self.assertEqual(len(q.classes), 1)

    def test_radius_cycle_residual_does_not_fabricate_bridge(self):
        p = build_fragment_neighborhood(pair("seed", "ACG"), [pair("repeat", "ACGACGACG")],
                                        NeighborhoodConfig(radius=0))
        reasons = {r.reason for r in p.residuals}
        self.assertIn("outside_seed_relative_radius", reasons)
        self.assertIn("repeat_or_cycle_origin_unresolved", reasons)
        self.assertIsNone(p.skeleton.bridge.sequence)
        self.assertTrue(all(r.region_id.offset == 0 for r in p.regions))

    def test_all_resource_budgets_explicit_no_prefix(self):
        seed = pair("seed", "ACG")
        for config in (NeighborhoodConfig(max_regions=1), NeighborhoodConfig(max_placements=1),
                       NeighborhoodConfig(max_joint_layouts=1)):
            p = build_fragment_neighborhood(seed, [pair("a", "AACGA")], config)
            self.assertEqual(p.status, "resource_unresolved")
            self.assertEqual(p.regions, ())
            self.assertEqual(p.joint_layouts, ())
        for config in (NeighborhoodConfig(max_combinations=3), NeighborhoodConfig(max_evaluations=3)):
            p = build_fragment_neighborhood(seed, config=config)
            q = evaluate_neighbors(p, RegionId("R1", 0, "ACG"))
            self.assertEqual(q.status, "resource_unresolved")
            self.assertEqual(q.combinations, ())
            self.assertEqual(q.classes, ())

    def test_radius_zero_does_not_score_hidden_outside_base(self):
        p = build_fragment_neighborhood(pair("seed", "ACG"), [pair("new", "ACGT")],
                                        NeighborhoodConfig(radius=0))
        q = evaluate_neighbors(p, RegionId("R1", 0, "ACG"))
        self.assertEqual(len(q.classes), 1)
        for combo in q.combinations:
            r = response(combo, "new")
            self.assertEqual(r.applicability, "neutral")
            self.assertEqual(r.log_weight, 0)
            self.assertTrue(r.layout_opinions[0].out_of_range_queries)
            self.assertEqual(r.layout_opinions[0].evidence_atoms, ())

    def test_one_base_represented_by_two_queries_is_one_atom(self):
        p = build_fragment_neighborhood(pair("seed", "ACGTACG"))
        q = evaluate_neighbor_combinations(p, [RegionId("R1", 0, "ACG"),
            NeighborQuery(RegionId("R1", 4, "ACG"), "incoming")])
        combo = next(c for c in q.combinations if c.neighbors == ("CGA", "AAC"))
        r = response(combo, "seed")
        self.assertEqual(len(r.layout_opinions[0].evidence_atoms), 1)
        self.assertEqual(r.layout_opinions[0].evidence_atoms[0].coordinate, 3)
        self.assertAlmostEqual(r.log_weight, math.log((0.01 / 3) / 0.99))

    def test_extreme_geometry_and_invalid_inputs(self):
        p = build_fragment_neighborhood(pair("seed", "ACGTTGCA"), [pair("a", "ACGA", "TGCA")],
             NeighborhoodConfig(expected_insert=1e308, insert_sd=1e-308))
        self.assertTrue(all(math.isfinite(l.geometry_log_weight) for l in p.joint_layouts))
        for kwargs in (dict(k=True), dict(radius=-1), dict(max_evaluations=0), dict(expected_insert=float("nan"))):
            with self.assertRaises(ValueError):
                NeighborhoodConfig(**kwargs)
        with self.assertRaises(ValueError):
            build_fragment_neighborhood(pair("bad", "ACN"))
        with self.assertRaises(ValueError):
            build_fragment_neighborhood(pair("bad", "ACG", q1="!"))


if __name__ == "__main__":
    unittest.main()
