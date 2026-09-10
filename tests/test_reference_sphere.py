"""Tests for the multiplicity-aware reference sphere (multi-owner k-mer index)."""

from __future__ import annotations

import unittest

from helixatlas_path.reference_sphere import (
    ReferenceSphere,
    decode_kmer,
    encode_kmer,
)


class TestEncodeDecode(unittest.TestCase):
    def test_round_trip_various_lengths(self):
        for kmer in ["ACGT", "GATTACA", "TTTTTTTTTTTTTTTTTTTT", "A" * 20, "CGTACGTA" * 3]:
            enc = encode_kmer(kmer)
            self.assertEqual(decode_kmer(enc, len(kmer)), kmer)

    def test_round_trip_20mer(self):
        kmer = "ACGTACGTACGTACGTACGT"
        self.assertEqual(decode_kmer(encode_kmer(kmer)), kmer)

    def test_encode_rejects_ambiguous(self):
        with self.assertRaises(KeyError):
            encode_kmer("ACGN")

    def test_encode_is_deterministic_and_distinct(self):
        self.assertEqual(encode_kmer("ACGT"), encode_kmer("ACGT"))
        self.assertNotEqual(encode_kmer("ACGT"), encode_kmer("ACGC"))


class TestMultiOwnerIndex(unittest.TestCase):
    def _sphere(self, stride: int = 1) -> ReferenceSphere:
        s = ReferenceSphere(k=4)
        s.add_genome("ACGTAAAA", "A", stride)  # k-mers: ACGT CGTA GTAA TAAA AAAA
        s.add_genome("ACGTTTTT", "B", stride)  # k-mers: ACGT CGTT GTTT TTTT
        return s

    def test_shared_kmer_has_two_owners(self):
        s = self._sphere()
        self.assertEqual(s.owners(encode_kmer("ACGT")), (0, 1))
        self.assertEqual(s.multiplicity(encode_kmer("ACGT")), 2)

    def test_unique_kmer_has_one_owner(self):
        s = self._sphere()
        self.assertEqual(s.owners(encode_kmer("AAAA")), (0,))
        self.assertEqual(s.owners(encode_kmer("TTTT")), (1,))

    def test_multiplicity_distribution(self):
        s = self._sphere()
        # A has 5 k-mers, B has 4, union = 8 with exactly 1 shared
        self.assertEqual(s.multiplicity_distribution(), {1: 7, 2: 1})

    def test_identical_genomes_never_split_shared_kmers(self):
        # Value-based sampling: two IDENTICAL genomes must record every sampled
        # k-mer as shared (multiplicity 2), never as unique to one genome.
        s = ReferenceSphere(k=4)
        s.add_genome("ACGTACGTACGT", "A", stride=3)
        s.add_genome("ACGTACGTACGT", "B", stride=3)
        dist = s.multiplicity_distribution()
        self.assertTrue(set(dist.keys()) <= {2})
        for enc in s._owners:
            self.assertEqual(s.owners(enc), (0, 1))

    def test_to_last_wins_picks_last_owner(self):
        s = self._sphere()
        lw = s.to_last_wins()
        # shared k-mer ACGT overwritten to B (added last)
        self.assertEqual(lw[encode_kmer("ACGT")], 1)
        self.assertEqual(lw[encode_kmer("AAAA")], 0)

    def test_pairwise_jaccards(self):
        s = self._sphere()
        mat = s.pairwise_jaccards()
        self.assertEqual(mat[0][0], 1.0)
        self.assertEqual(mat[1][1], 1.0)
        # |A|=5, |B|=4, |A∩B|=1 -> J = 1/(5+4-1) = 1/8
        self.assertAlmostEqual(mat[0][1], 1 / 8)
        self.assertEqual(mat[0][1], mat[1][0])


class TestStrandAwareMatching(unittest.TestCase):
    def test_matched_encodings_prefers_better_orientation(self):
        s = ReferenceSphere(k=4)
        s.add_genome("ACGTAAAA", "A", 1)  # AAAA unique to A, ACGT shared
        s.add_genome("ACGTTTTT", "B", 1)  # TTTT unique to B, ACGT shared
        # A forward read of genome A matches its forward k-mers (all contain owner 0).
        encs = s.matched_encodings("ACGTAAAA")
        self.assertTrue(all(0 in s.owners(e) for e in encs))
        self.assertEqual(len(encs), 5)  # ACGT CGTA GTAA TAAA AAAA

    def test_matched_encodings_handles_reverse_strand(self):
        s = ReferenceSphere(k=4)
        s.add_genome("ACGTAAAA", "A", 1)
        s.add_genome("ACGTTTTT", "B", 1)
        # reverse_complement("ACGTAAAA") = "TTTTACGT": its rc orientation is
        # genome A, so the read is attributed to A (5 hits), not B (1 hit).
        encs = s.matched_encodings("TTTTACGT")
        self.assertTrue(all(0 in s.owners(e) for e in encs))

    def test_matched_encodings_ignores_absent(self):
        s = ReferenceSphere(k=4)
        s.add_genome("ACGTAAAA", "A", 1)
        s.add_genome("ACGTTTTT", "B", 1)
        # "GGGG" is in neither genome -> no matched k-mers
        self.assertEqual(s.matched_encodings("GGGG"), [])


class TestOverlapAwareAnnotation(unittest.TestCase):
    def _sphere(self) -> ReferenceSphere:
        s = ReferenceSphere(k=4)
        s.add_genome("ACGTAAAA", "A", 1)
        s.add_genome("ACGTTTTT", "B", 1)
        return s

    def test_no_match_returns_empty(self):
        s = self._sphere()
        self.assertEqual(s.annotate([]), ())
        self.assertEqual(s.annotate([encode_kmer("GGGG")]), ())

    def test_shared_only_is_overlap_cluster(self):
        s = self._sphere()
        # ACGT is shared by both; support(A)=support(B)=1.0 >= 0.95
        self.assertEqual(s.annotate([encode_kmer("ACGT")]), (0, 1))

    def test_unique_kmer_pins_singleton(self):
        s = self._sphere()
        self.assertEqual(s.annotate([encode_kmer("AAAA")]), (0,))
        self.assertEqual(s.annotate([encode_kmer("TTTT")]), (1,))

    def test_unique_evidence_overrides_shared(self):
        # A read with one unique-to-A k-mer plus the shared k-mer: support(A)=1.0
        # (kept), support(B)=0.5 < 0.95 (dropped) -> pinned to A.
        s = self._sphere()
        got = s.annotate([encode_kmer("AAAA"), encode_kmer("ACGT")])
        self.assertEqual(got, (0,))


if __name__ == "__main__":
    unittest.main()
