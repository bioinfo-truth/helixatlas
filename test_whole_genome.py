import unittest
from pathlib import Path

import numpy as np

from pilot import reverse_complement
from whole_genome_benchmark import (
    ANCHOR_KMER,
    Assembly,
    PanelEntry,
    iter_oriented_codes,
    oriented_read,
    shared_unique_anchors,
    simulate_assembly_pairs,
)


class WholeGenomeBenchmarkTests(unittest.TestCase):
    def test_oriented_read_is_reverse_complement_invariant(self):
        rng = np.random.default_rng(19)
        sequence = "".join(rng.choice(list("ACGT"), size=800))
        position = 300
        code_by_position = {
            item[0]: item[1:] for item in iter_oriented_codes(sequence, ANCHOR_KMER)
        }
        forward, reverse = code_by_position[position]
        canonical_forward = forward <= reverse
        observed, _ = oriented_read(
            sequence,
            position,
            canonical_forward,
            offset=10,
        )

        reversed_sequence = reverse_complement(sequence)
        reversed_position = len(sequence) - position - ANCHOR_KMER
        reversed_codes = {
            item[0]: item[1:]
            for item in iter_oriented_codes(reversed_sequence, ANCHOR_KMER)
        }
        reversed_forward, reversed_reverse = reversed_codes[reversed_position]
        reversed_canonical_forward = reversed_forward <= reversed_reverse
        reversed_observed, _ = oriented_read(
            reversed_sequence,
            reversed_position,
            reversed_canonical_forward,
            offset=10,
        )
        self.assertEqual(observed, reversed_observed)

    def test_shared_unique_anchors_handle_reverse_orientation(self):
        rng = np.random.default_rng(23)
        anchor = "".join(rng.choice(list("ACGT"), size=20_000))
        target = reverse_complement(anchor)
        matches = shared_unique_anchors(
            anchor,
            target,
            max_loci=20,
            seed=31,
        )
        self.assertEqual(len(matches), 20)
        self.assertTrue(
            all(match.anchor_forward != match.target_forward for match in matches)
        )
        for match in matches:
            anchor_read, _ = oriented_read(
                anchor,
                match.anchor_position,
                match.anchor_forward,
                offset=0,
            )
            target_read, _ = oriented_read(
                target,
                match.target_position,
                match.target_forward,
                offset=0,
            )
            self.assertEqual(anchor_read, target_read)

    def test_pair_simulation_stays_within_contigs(self):
        entry = PanelEntry(
            accession="test",
            isolate="test-isolate",
            role="target",
            assembly_level="Complete Genome",
            assembly_name="test",
            expected_length=8_000,
            expected_sha256="unused",
            path=Path("unused"),
        )
        assembly = Assembly(
            entry=entry,
            contig_ids=("one", "two"),
            contigs=("ACGT" * 1_000, "TGCA" * 1_000),
            sha256="unused",
        )
        reads = simulate_assembly_pairs(
            assembly,
            label=1,
            n_pairs=50,
            rng=np.random.default_rng(37),
            prefix="test",
            error_rate=0,
        )
        self.assertEqual(len(reads), 100)
        self.assertTrue(all(len(read.sequence) == 150 for read in reads))
        self.assertEqual(
            len({read.name.rsplit("/", 1)[0] for read in reads}),
            50,
        )


if __name__ == "__main__":
    unittest.main()
