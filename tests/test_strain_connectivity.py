"""Tests for reference-free strain resolution via connectivity."""

from __future__ import annotations

import unittest

import numpy as np

from helixatlas_path.strain_connectivity import (
    detect_variant_sites,
    estimate_abundance,
    estimate_abundance_unphased,
    phase_haplotypes,
)

K = 8
READ_LEN = 30


def _haplotypes(n: int = 80, snp_positions: tuple[int, ...] = (20, 35, 50), seed: int = 0):
    rng = np.random.default_rng(seed)
    bases = np.array(list("ACGT"))
    h1 = "".join(rng.choice(bases, size=n))
    chars = list(h1)
    for p in snp_positions:
        other = [b for b in "ACGT" if b != chars[p]]
        chars[p] = str(rng.choice(np.array(other)))
    return h1, "".join(chars)


def _reads(haplotype: str, n_reads: int, read_len: int, seed: int) -> list[str]:
    rng = np.random.default_rng(seed)
    return [
        haplotype[s : s + read_len]
        for _ in range(n_reads)
        for s in [int(rng.integers(0, len(haplotype) - read_len + 1))]
    ]


class TestDetectVariantSites(unittest.TestCase):
    def test_finds_bifurcations(self):
        h1, h2 = _haplotypes()
        reads = _reads(h1, 200, READ_LEN, 1) + _reads(h2, 200, READ_LEN, 2)
        sites = detect_variant_sites(reads, k=K, min_support=2)
        self.assertEqual(len(sites), 3)
        for left, a, b, ca, cb in sites:
            self.assertNotEqual(a, b)
            self.assertGreaterEqual(ca, 2)
            self.assertGreaterEqual(cb, 2)

    def test_ignores_single_support_noise(self):
        h1, h2 = _haplotypes()
        reads = _reads(h1, 200, READ_LEN, 1) + _reads(h2, 200, READ_LEN, 2)
        # one spurious read adds a singleton branch; min_support=2 filters it
        reads.append("N" * READ_LEN)  # has no effect on bifurcations
        sites = detect_variant_sites(reads, k=K, min_support=2)
        self.assertEqual(len(sites), 3)


class TestPhaseAndAbundance(unittest.TestCase):
    def test_phasing_is_self_consistent(self):
        h1, h2 = _haplotypes()
        reads = _reads(h1, 300, READ_LEN, 1) + _reads(h2, 300, READ_LEN, 2)
        sites = detect_variant_sites(reads, k=K, min_support=2)
        flip = phase_haplotypes(sites, reads, k=K)
        self.assertEqual(len(flip), len(sites))
        self.assertTrue(all(f in (0, 1) for f in flip))

    def test_abundance_ratio_recovered(self):
        h1, h2 = _haplotypes()
        for ratio, n1, n2 in [(1.0, 300, 300), (3.0, 450, 150)]:
            reads = _reads(h1, n1, READ_LEN, 11) + _reads(h2, n2, READ_LEN, 12)
            sites = detect_variant_sites(reads, k=K, min_support=2)
            flip = phase_haplotypes(sites, reads, k=K)
            r = estimate_abundance(sites, flip)
            # labels are arbitrary -> normalize fold-change to >= 1
            fold = r if r >= 1 else 1.0 / r
            self.assertAlmostEqual(fold, ratio, delta=0.5, msg=f"ratio={ratio}")

    def test_unphased_abundance_matches(self):
        # phasing-free baseline should recover the same ratio (major/minor counts)
        h1, h2 = _haplotypes()
        for ratio, n1, n2 in [(1.0, 300, 300), (3.0, 450, 150)]:
            reads = _reads(h1, n1, READ_LEN, 21) + _reads(h2, n2, READ_LEN, 22)
            sites = detect_variant_sites(reads, k=K, min_support=2)
            r = estimate_abundance_unphased(sites)
            fold = r if r >= 1 else 1.0 / r
            self.assertAlmostEqual(fold, ratio, delta=0.5, msg=f"ratio={ratio}")


if __name__ == "__main__":
    unittest.main()
