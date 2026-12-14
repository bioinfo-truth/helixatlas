from dataclasses import replace
from random import Random
import unittest

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_strand_shape_validation import fixture
from scripts.fragment_trunk_links import Hit, Junction, Source, discover, placement_options, route_status, trunk_patches, verify_registered


def pair(genome, name, first, second):
    return PairObservation(name, genome[first:first + 150], reverse_complement(genome[second:second + 150]))


def run(seed, rows, config):
    first, expanded, _ = trunk_patches({seed.pair_id: (seed.r1, seed.r2)}, rows)
    return discover(seed, first[seed.pair_id], expanded[seed.pair_id], config)


CONFIG = GrowthConfig(overlap=38, minimum_insert=164, maximum_insert=620, minimum_start=-350, maximum_start=400)


class FragmentTrunkTests(unittest.TestCase):
    def test_one_registered_end_extends_and_its_unregistered_partner_cannot_bootstrap(self):
        genome = "".join(Random(391).choices("ACGT", k=1500))
        root = pair(genome, "seed", 400, 466)
        carrier = pair(genome, "carrier", 560, 910)
        child = pair(genome, "child", 640, 706)
        far = pair(genome, "far", 935, 1001)
        rows = [root, carrier, child, far]
        result = run(root, rows, CONFIG)
        self.assertIn(((240, 306), False), result["placements"]["child"])
        self.assertNotIn("carrier", result["placements"])
        self.assertNotIn("far", result["placements"])
        self.assertTrue(any(end["start"] == 160 for record in result["evidence"] if "carrier" in record["ids"]
                            for end in record["open_ends"]))
        self.assertNotIn("child", run(root, [root, child, far], CONFIG)["placements"])
        reverse = replace(child, r1=child.r2, r2=child.r1)
        copies = [root, carrier, reverse, replace(reverse, pair_id="other_id"), reverse]
        replicated = run(root, list(reversed(copies)), CONFIG)
        self.assertEqual(replicated["placements"]["child"], [((240, 306), True)])
        self.assertEqual(replicated["placements"]["child"], replicated["placements"]["other_id"])

    def test_competing_positions_survive_self_overlap(self):
        genome = "".join(Random(44).choices("ACGT", k=400))
        target = pair(genome, "target", 0, 66)
        witness = Hit(Source("parent", 0, target.r1), True, True)
        ends = {(s, m): {} for s in (False, True) for m in (0, 1)}
        ends[False, 0] = {0: {witness}, 15: {witness}}
        calls, _, pending = placement_options((target.r1, target.r2), ends, CONFIG, ())
        self.assertEqual(calls["observed_mate_overlap"], {((0, 66), False), ((15, 81), False)})
        self.assertEqual(len(pending), 2)

    def test_shared_interior_is_not_a_route_and_later_junctions_are_checked(self):
        seed, rows, core = fixture(2, linked=True, extra_links=1)
        result = run(seed, rows, replace(CONFIG, minimum_insert=216, maximum_insert=216))
        self.assertNotIn(rows[1].pair_id, result["placements"])
        self.assertIn(((-2, 64), False), result["placements"][rows[2].pair_id])
        record, = [r for r in result["evidence"] if rows[1].pair_id in r["ids"]]
        self.assertIn("different_route", record["other_hypotheses"])
        junction = Junction(1, core[:38], "A", "C")
        later = replace(junction, start=100)
        positioned = [(99, "G" + core[:38] + "T")]
        self.assertEqual(route_status(iter(positioned), [junction, later], True), "different_route")
        self.assertEqual(route_status([(1, core[:38])], [junction], False), "shared_only")

    def test_budget_exhaustion_abstains(self):
        seed, rows, _ = fixture(2, linked=True, extra_links=1)
        result = run(seed, rows, replace(CONFIG, budget=1))
        self.assertEqual(result["status"], "resource_unresolved")
        self.assertFalse(result["placements"])


class VerifiedTrunkTests(unittest.TestCase):
    def test_unconfirmed_carrier_is_kept_as_conditional_evidence(self):
        genome = "".join(Random(391).choices("ACGT", k=1500))
        seed = pair(genome, "seed", 400, 466)
        rows = [seed, pair(genome, "carrier", 560, 910), pair(genome, "child", 640, 706)]
        result = run(seed, rows, CONFIG)
        verify_registered(seed, CONFIG, result, {r.pair_id: r for r in rows})
        self.assertEqual(result["conditional_placements"]["child"], [((240, 306), False)])
        self.assertNotIn("child", result["placements"])
        rows.extend([pair(genome, "bridge1", 495, 568), pair(genome, "bridge2", 555, 631)])
        linked = run(seed, rows, CONFIG)
        verify_registered(seed, CONFIG, linked, {r.pair_id: r for r in rows})
        self.assertEqual(linked["placements"]["child"], [((240, 306), False)])
        proof, = [receipt for receipt in linked["paired_proofs"] if "child" in receipt["ids"]]
        self.assertEqual(proof["proofs"][0]["depth"], 3)

    def test_direct_receipt_survives_recursive_budget_and_preserves_duplex_identity(self):
        genome = "".join(Random(52).choices("ACGT", k=1200))
        seed = pair(genome, "seed", 400, 466)
        child = pair(genome, "child", 408, 490)
        rows = [seed, child, replace(child, pair_id="other_child")]
        result = run(seed, rows, CONFIG)
        verify_registered(seed, replace(CONFIG, budget=3), result, {r.pair_id: r for r in rows})
        self.assertEqual(result["status"], "resource_unresolved")
        self.assertEqual(result["placements"], {r.pair_id: [((8, 90), False)] for r in rows[1:]})
        receipt, = result["paired_proofs"]
        self.assertEqual(set(receipt["ids"]), {"child", "other_child"})
        self.assertEqual(receipt["proofs"][0]["depth"], 1)

    def test_verified_crossing_and_alternative_observed_routes(self):
        seed, rows, _ = fixture(2, linked=True, extra_links=1)
        conf = replace(CONFIG, minimum_insert=216, maximum_insert=216)
        result = run(seed, rows, conf)
        verify_registered(seed, conf, result, {r.pair_id: r for r in rows})
        self.assertNotIn(rows[1].pair_id, result["placements"])
        self.assertEqual(result["placements"][rows[2].pair_id], [((-2, 64), False)])
        contact, = result["contacts"]
        for name, expected in [(seed.pair_id, ("A", "A")), (rows[1].pair_id, ("C", "C"))]:
            self.assertIn(expected, next(g["readings"] for g in contact["observations"] if name in g["ids"]))
