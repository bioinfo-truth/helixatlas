"""Production E8 — long-edge connectivity (paired-end phasing), revealed dev.

E7 phased variants that co-occur on ONE read (short-edge, <= read length).  Real
strains have variants farther apart than a read; the weighted sphere's LONG
edges (paired-end ~110bp links) extend the phaseable distance to the insert
length.  This demonstrates that reference-free: a 100bp single-end read cannot
link variants 150bp apart, but a 210bp-insert paired fragment can, so
``phase_haplotypes_fragments`` recovers K=2 haplotypes + abundance where
``phase_haplotypes`` (single-end) stays trivial.

Prereg: docs/production-e8-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_path.read_errors import apply_read_errors
from helixatlas_path.strain_connectivity import (
    detect_variant_sites,
    estimate_abundance,
    estimate_abundance_unphased,
    phase_haplotypes,
    phase_haplotypes_fragments,
)

RESULT = Path("results/kmer_sphere_production_e8_connectivity.json")

HAP_LEN = 20_000
SNP_SPACING = 150
READ_LEN = 100
INSERT = 210
COVERAGE = 20
KMER = 20
MIN_SUPPORT = 5
SEED = 7


def _haplotypes() -> tuple[str, str, dict[str, tuple[int, str, str]]]:
    rng = np.random.default_rng(SEED)
    bases = np.array(list("ACGT"))
    h1 = "".join(rng.choice(bases, size=HAP_LEN))
    chars = list(h1)
    truth: dict[str, tuple[int, str, str]] = {}
    p = SNP_SPACING
    while p < HAP_LEN - 1:
        other = [b for b in "ACGT" if b != chars[p]]
        alt = str(rng.choice(np.array(other)))
        truth[h1[p - KMER : p]] = (p, chars[p], alt)
        chars[p] = alt
        p += SNP_SPACING
    return h1, "".join(chars), truth


def _simulate_fragments(hap: str, n: int, seed: int) -> list[tuple[str, str]]:
    """Return ``(r1, r2)`` where r2 is the reverse-complement of the forward mate."""
    rng = np.random.default_rng(seed)
    frags: list[tuple[str, str]] = []
    max_start = len(hap) - INSERT
    while len(frags) < n:
        s = int(rng.integers(0, max_start + 1))
        r1 = hap[s : s + READ_LEN]
        r2_fwd = hap[s + INSERT - READ_LEN : s + INSERT]
        r1 = apply_read_errors(r1, rng)
        r2_fwd = apply_read_errors(r2_fwd, rng)
        frags.append((r1, reverse_complement(r2_fwd)))
    return frags


def _score(fragments: list[tuple[str, str]], truth: dict[str, tuple[int, str, str]]) -> dict:
    # forward-orient the mates; all reads = r1 + r2_forward
    oriented = [(r1, reverse_complement(r2)) for r1, r2 in fragments]
    all_reads = [r for pair in oriented for r in pair]

    sites = detect_variant_sites(all_reads, k=KMER, min_support=MIN_SUPPORT)
    flip_pe = phase_haplotypes_fragments(sites, oriented, k=KMER)
    flip_se = phase_haplotypes(sites, all_reads, k=KMER)

    mapped = 0
    agree = 0
    for (left, a, _b, _ca, _cb), f in zip(sites, flip_pe):
        if left not in truth:
            continue
        p, h1b, _h2b = truth[left]
        h1_idx = 0 if a[-1] == h1b else 1
        mapped += 1
        agree += 1 if f == h1_idx else 0

    return {
        "n_detected_sites": len(sites),
        "n_mapped_to_true_snp": mapped,
        "variant_recall": round(mapped / len(truth), 4),
        "paired_end_phasing_accuracy": round(
            max(agree, mapped - agree) / mapped, 4
        ) if mapped else 0.0,
        "single_end_phasing_trivial": len(set(flip_se)) == 1,
        "phased_abundance_ratio": round(estimate_abundance(sites, flip_pe), 4),
        "unphased_abundance_ratio": round(estimate_abundance_unphased(sites), 4),
    }


def run() -> dict:
    h1, h2, truth = _haplotypes()
    n_snps = len(truth)
    reads_per_1x = HAP_LEN // READ_LEN
    base = COVERAGE * reads_per_1x

    arms = {}
    for label, r, n1, n2 in [
        ("r=1", 1.0, base, base),
        ("r=3", 3.0, 3 * base // 2, base // 2),
    ]:
        frags = _simulate_fragments(h1, n1, SEED) + _simulate_fragments(h2, n2, SEED + 1)
        score = _score(frags, truth)
        score["true_ratio"] = r
        score["n_fragments"] = len(frags)
        arms[label] = score

    payload = {
        "experiment": "production_e8_connectivity",
        "qualification_claimed": False,
        "haplotype_length": HAP_LEN,
        "n_snps": n_snps,
        "snp_spacing": SNP_SPACING,
        "read_length": READ_LEN,
        "insert": INSERT,
        "coverage": COVERAGE,
        "arms": arms,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
