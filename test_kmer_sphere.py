import unittest

import numpy as np

from kmer_sphere_test import (
    build_observed_sphere,
    decode_kmer,
    encode_kmer,
    genome_walk_diagnostics,
    sequence_path,
    shift_code,
    toy_sphere_diagnostics,
)
from pilot import ReadRecord


class KmerSphereTests(unittest.TestCase):
    def test_encode_decode_round_trip(self):
        for word in ("AAAA", "ACGT", "TTTT", "GATT"):
            self.assertEqual(decode_kmer(encode_kmer(word), len(word)), word)

    def test_sequence_is_exact_shift_walk(self):
        sequence = "ACGTTACGTA"
        path = sequence_path(sequence, 4)
        self.assertEqual(len(path), len(sequence) - 4 + 1)
        for left, right in zip(path[:-1], path[1:], strict=True):
            self.assertEqual(shift_code(left, right & 3, 4), right)

    def test_toy_universal_sphere_has_expected_structure(self):
        diagnostics = toy_sphere_diagnostics(3)
        self.assertEqual(diagnostics["nodes"], 4**3)
        self.assertEqual(diagnostics["edges"], 4**4)
        self.assertEqual(diagnostics["min_in_degree"], 4)
        self.assertEqual(diagnostics["max_out_degree"], 4)
        self.assertTrue(diagnostics["strongly_connected"])
        self.assertEqual(diagnostics["directed_diameter"], 3)

    def test_complete_walk_diagnostic_handles_ambiguous_gap(self):
        diagnostics = genome_walk_diagnostics("ACGTACGTNACGTACGT", 3)
        self.assertEqual(diagnostics["valid_segments"], 2)
        self.assertEqual(diagnostics["shift_violations"], 0)

    def test_observed_sphere_uses_fixed_shift_edges(self):
        reads = [
            ReadRecord(
                name="read0/1",
                sequence="ACGT" * 40,
                strain=0,
                start=0,
                midpoint=80,
                mate=1,
                overlaps_variant=False,
            )
        ]
        sphere = build_observed_sphere(reads, kmer=7)
        self.assertGreater(sphere.graph.number_of_edges(), 0)
        self.assertTrue(
            all(
                shift_code(left, right & 3, 7) == right
                for left, right in sphere.graph.edges
            )
        )


if __name__ == "__main__":
    unittest.main()
