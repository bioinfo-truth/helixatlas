from dataclasses import replace
from random import Random
import unittest

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_real_fastq import audit_detached_seed, seed_offset
from scripts.fragment_seed_geometry import SeedBridge, find_seed_bridges


class SeedGeometryTests(unittest.TestCase):
    def setUp(self):
        rng = Random(180002)
        self.source = "".join(rng.choices("ACGT", k=700))
        self.alternate = self.source[:373] + "".join(rng.choices("ACGT", k=40)) + self.source[373:]
        self.seed = self.pair(self.source, "seed", 210, 410)
        self.bridge = self.pair(self.source, "bridge", 280, 375)
        self.config = GrowthConfig(overlap=38, minimum_insert=150, maximum_insert=450,
                                   minimum_start=-150, maximum_start=400)

    @staticmethod
    def pair(source, name, left, right):
        return PairObservation(name, source[left:left + 150], reverse_complement(source[right:right + 150]))

    def test_nonoverlapping_mates_can_be_witnessed_by_an_independent_fragment(self):
        self.assertIsNone(seed_offset(self.seed, self.config.overlap))
        high_quality = replace(self.bridge, q1="D" * 150, q2="D" * 150)
        duplicate = replace(self.bridge, pair_id="duplicate_start", q1="-" * 150, q2="-" * 150)
        report = audit_detached_seed(self.seed, (high_quality, duplicate), frozenset(), self.config, False)
        self.assertTrue(report["symbolic_seed_frame_retained"])
        self.assertEqual(report["witnessed_seed_offsets"], [200])
        frame = report["seed_frame_alternatives"][0]
        self.assertEqual(frame["status"], "bounded_complete")
        self.assertEqual(frame["distinct_bridge_start_count"], 1)
        self.assertEqual(frame["q20_distinct_bridge_start_count"], 1)
        self.assertEqual(len(frame["bridges_retained_by_local_growth"]), 2)

    def test_multiple_witnessed_coordinates_survive(self):
        alternate = self.pair(self.alternate, "alternate", 300, 400)
        report = audit_detached_seed(self.seed, (alternate, self.bridge), frozenset(), self.config, False)
        self.assertEqual(report["witnessed_seed_offsets"], [200, 240])
        self.assertTrue(report["symbolic_seed_frame_retained"])
        self.assertEqual([frame["status"] for frame in report["seed_frame_alternatives"]],
                         ["bounded_complete", "bounded_complete"])

    def test_uncalibrated_coordinate_is_not_a_certificate(self):
        detached_witness = self.pair(self.source, "detached", 230, 400)
        self.assertEqual(find_seed_bridges(self.seed, (self.seed, detached_witness), self.config), {})
        self.assertEqual(find_seed_bridges(self.seed, (self.bridge,), replace(self.config, maximum_insert=349)), {})
        with self.assertRaisesRegex(ValueError, "could not be verified"):
            infer_occurrences(self.seed, (self.bridge,), self.config, seed_bridge=SeedBridge("bridge", (70, 165), 201))

    def test_one_molecule_at_repeated_placements_is_not_independent_start_support(self):
        source = self.source[:460] + "ACGT" * 23 + self.source[552:]
        seed = self.pair(source, "seed", 210, 460)
        bridge = self.pair(source, "same_molecule", 280, 370)
        report = audit_detached_seed(seed, (bridge,), frozenset(), self.config, False)
        self.assertIn(250, report["witnessed_seed_offsets"])
        self.assertGreater(len(report["seed_frame_alternatives"]), 1)
        self.assertTrue(all(not frame["distinct_bridge_start_count"] for frame in report["seed_frame_alternatives"]))

    def test_independent_r1_rooted_fragments_support_a_gap_beyond_a_direct_bridge(self):
        rng = Random(181903)
        genome = "".join(rng.choices("ACGT", k=900))
        seed = self.pair(genome, "seed", 200, 650)
        rows = tuple(self.pair(genome, str(index), a, b) for index, (a, b) in enumerate(
            ((220, 290), (330, 395), (455, 500), (560, 600))))
        config = replace(self.config, maximum_insert=650)
        self.assertEqual(find_seed_bridges(seed, rows, config), {})
        audit = audit_detached_seed(seed, rows, frozenset(), config, False, rooted_fallback=True)
        self.assertEqual(audit["witnessed_seed_offsets"], [450])
        frame = audit["seed_frame_alternatives"][0]
        self.assertEqual(frame["bridge_kind"], "r1_rooted_layouts")
        self.assertEqual(frame["status"], "bounded_complete")
        self.assertTrue(frame["bridges_retained_by_local_growth"])
        self.assertEqual({row["molecule"] for row in frame["bridge_certificates"][0]["required_layouts"]},
                         {"0", "1", "2", "3"})
