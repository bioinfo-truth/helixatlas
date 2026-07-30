import unittest

import numpy as np

from pilot import (
    countsketch_reads,
    mutate_tract,
    reverse_complement,
    simulate_mixture,
    tiled_probe_reads,
)
from vectorizers import build_specs, vectorize_reads


class PilotTests(unittest.TestCase):
    def test_reverse_complement_invariant_sketch(self):
        sequence = "ACGTTGCA" * 20
        reads = tiled_probe_reads(
            sequence,
            reverse_complement(sequence),
            read_length=len(sequence),
            step=1,
            variant_start=0,
            variant_end=0,
        )
        sketch = countsketch_reads(reads, kmer=15, sketch_dim=1024)
        difference = sketch[0] - sketch[1]
        self.assertEqual(difference.nnz, 0)

    def test_mutations_are_confined_to_tract(self):
        sequence = "A" * 1000
        mutated, positions = mutate_tract(
            sequence,
            tract_start=400,
            tract_length=200,
            mutation_rate=0.05,
            rng=np.random.default_rng(7),
        )
        changed = [i for i, (a, b) in enumerate(zip(sequence, mutated)) if a != b]
        self.assertEqual(changed, positions)
        self.assertEqual(len(changed), 10)
        self.assertTrue(all(400 <= position < 600 for position in changed))

    def test_paired_end_mixture_shape(self):
        sequence = "ACGT" * 1000
        reads = simulate_mixture(
            sequence,
            sequence,
            coverage=30,
            strain_b_fraction=0.25,
            read_length=100,
            fragment_mean=250,
            fragment_sd=10,
            variant_start=1800,
            variant_end=2200,
            error_rate=0,
            rng=np.random.default_rng(11),
        )
        expected_pairs = round(30 * len(sequence) / 200)
        self.assertEqual(len(reads), 2 * expected_pairs)
        self.assertTrue(all(len(read.sequence) == 100 for read in reads))
        pair_ids = {read.name.rsplit("/", 1)[0] for read in reads}
        self.assertEqual(len(pair_ids), expected_pairs)

    def test_all_vectorizers_are_reverse_complement_invariant(self):
        sequence = ("ACGTTGCAATGC" * 13)[:150]
        reverse = reverse_complement(sequence)
        reads = tiled_probe_reads(
            sequence,
            reverse,
            read_length=150,
            step=1,
            variant_start=0,
            variant_end=0,
        )
        for spec in build_specs():
            with self.subTest(vectorizer=spec.name):
                self.assertEqual(spec.dimension, 8192)
                sketch = vectorize_reads(reads, spec)
                difference = sketch[0] - sketch[1]
                self.assertTrue(
                    np.allclose(difference.data, 0, atol=1e-6)
                )
                norms = np.sqrt(sketch.multiply(sketch).sum(axis=1))
                self.assertTrue(np.allclose(norms, 1, atol=1e-6))


if __name__ == "__main__":
    unittest.main()
