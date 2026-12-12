import json
import unittest

from helixatlas_sphere.fastq import FastqRecord
from scripts.m1_4_genome_sim import PANEL, fragment_truth, plan, requested_pairs, seed_bytes


def record(sequence):
    return FastqRecord("@test", sequence, "+", "I" * len(sequence))


class GenomeSimulationTests(unittest.TestCase):
    def test_panel_retains_every_unregistered_slot_within_budget(self):
        receipt = plan(json.loads(PANEL.read_text()))
        keys = {(row["family"], row["condition"]) for row in receipt["slots"]}
        self.assertEqual(len(keys), 36)
        self.assertTrue(all(row["reason"] for row in receipt["slots"]))
        self.assertEqual(receipt["upper_pairs_including_calibration_and_smoke"], 684828)

    def test_pair_counts_use_both_read_lengths_and_individual_rounding(self):
        self.assertEqual(requested_pairs(0.2, 20000), 13)
        self.assertEqual(requested_pairs(5, 6000000), 100000)

    def test_seed_derivation_separates_purpose_and_source(self):
        key = bytes(32)
        self.assertEqual(seed_bytes(key, "wgsim", "case", "a"), seed_bytes(key, "wgsim", "case", "a"))
        self.assertNotEqual(seed_bytes(key, "wgsim", "case", "a"), seed_bytes(key, "wgsim", "case", "b"))
        self.assertNotEqual(seed_bytes(key, "wgsim", "case", "a"), seed_bytes(key, "shuffle", "case", "a"))

    def test_wgsim_coordinates_use_inclusive_header_end_and_both_mate_orders(self):
        bases = "G" + "A" * 150 + "C" * 150 + "A"
        header = "source_with_underscores_2_301_0:0:0_0:0:0_2a"
        first, second = record("A" * 150), record("G" * 150)
        for forward, mates in ((1, (first, second)), (2, (second, first))):
            with self.subTest(forward=forward):
                self.assertEqual(fragment_truth(header, "source_with_underscores", bases, 1000, *mates),
                                 {"start0": 1001, "end0": 1301, "forward_mate": forward})

    def test_wgsim_rejects_mutation_bounds_sequence_mismatch_and_ambiguous_orientation(self):
        for coords, errors, bases, first, second in (
            ("1_300", "0:1:0", "A" * 150 + "C" * 150, "A", "G"),
            ("1_301", "0:0:0", "A" * 150 + "C" * 150, "A", "G"),
            ("1_300", "0:0:0", "A" * 150 + "C" * 150, "A", "C"),
            ("1_300", "0:0:0", "A" * 150 + "T" * 150, "A", "A"),
        ):
            with self.subTest(coords=coords, errors=errors, second=second):
                with self.assertRaises(ValueError):
                    fragment_truth(f"source_{coords}_{errors}_0:0:0_1", "source", bases, 0,
                                   record(first * 150), record(second * 150))
