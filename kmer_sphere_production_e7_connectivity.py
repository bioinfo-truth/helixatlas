"""Production E7 — reference-free strain resolution via connectivity (revealed dev).

Two near-identical strains differ only by scattered SNPs; a single SNP cannot
name a strain, but the co-occurrence of alleles on the SAME read chains them
into two haplotypes.  This demonstrates that connectivity resolves strains
reference-free where coverage (F4) and composition (F6) both failed.

Controlled 2-strain synthetic haplotypes (20kb, 500 SNPs, ~1/40bp), reads
100bp simulated at known ratios r in {1, 3}.  The algorithm consumes ONLY the
reads; the haplotypes are used solely to score the result (never inside the
algorithm).  A TNF contrast arm re-runs F6's composition on the same haplotypes
to show it stays at chance level.

Prereg: docs/production-e7-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from helixatlas_path.composition import tetranucleotide_frequency
from helixatlas_path.read_errors import apply_read_errors
from helixatlas_path.strain_connectivity import (
    detect_variant_sites,
    estimate_abundance,
    estimate_abundance_unphased,
    phase_haplotypes,
)

RESULT = Path("results/kmer_sphere_production_e7_connectivity.json")

HAP_LEN = 20_000
N_SNPS = 500
READ_LEN = 100
COVERAGE = 20
KMER = 20
MIN_SUPPORT = 5
SEED = 7
CONTIG_LEN = 2000
N_CONTIGS = 1000


def _haplotypes() -> tuple[str, str, dict[str, tuple[int, str, str]]]:
    rng = np.random.default_rng(SEED)
    bases = np.array(list("ACGT"))
    h1 = "".join(rng.choice(bases, size=HAP_LEN))
    chars = list(h1)
    # SNP positions 20, 60, 100, ... (40bp apart), true allele bookkeeping
    truth: dict[str, tuple[int, str, str]] = {}
    for i in range(N_SNPS):
        p = 20 + 40 * i
        other = [b for b in "ACGT" if b != chars[p]]
        alt = str(rng.choice(np.array(other)))
        truth[h1[p - KMER : p]] = (p, chars[p], alt)
        chars[p] = alt
    return h1, "".join(chars), truth


def _simulate(haplotype: str, n_reads: int, seed: int) -> list[str]:
    rng = np.random.default_rng(seed)
    reads: list[str] = []
    max_start = len(haplotype) - READ_LEN
    while len(reads) < n_reads:
        start = int(rng.integers(0, max_start + 1))
        reads.append(apply_read_errors(haplotype[start : start + READ_LEN], rng))
    return reads


def _contigs(haplotype: str) -> list[str]:
    return [
        haplotype[s : s + CONTIG_LEN]
        for s in range(0, len(haplotype) - CONTIG_LEN + 1, CONTIG_LEN)
        if "N" not in haplotype[s : s + CONTIG_LEN]
    ][:N_CONTIGS]


def _tnf_accuracy(h1: str, h2: str) -> float:
    x1 = np.asarray([tetranucleotide_frequency(c) for c in _contigs(h1)])
    x2 = np.asarray([tetranucleotide_frequency(c) for c in _contigs(h2)])
    c1 = x1.mean(axis=0)
    c2 = x2.mean(axis=0)
    pred = np.where(
        np.linalg.norm(np.vstack([x1, x2]) - c1, axis=1)
        < np.linalg.norm(np.vstack([x1, x2]) - c2, axis=1),
        0,
        1,
    )
    truth = np.array([0] * len(x1) + [1] * len(x2))
    return float((pred == truth).mean())


def _score(reads: list[str], h1: str, truth: dict[str, tuple[int, str, str]]) -> dict:
    sites = detect_variant_sites(reads, k=KMER, min_support=MIN_SUPPORT)
    flip = phase_haplotypes(sites, reads, k=KMER)

    # map detected sites to true SNPs; allele -> haplotype via last base
    mapped = 0
    agree = 0
    total_true_alleles_matched = 0
    for (left, a, b, _ca, _cb), f in zip(sites, flip):
        if left not in truth:
            continue
        p, h1_base, h2_base = truth[left]
        mapped += 1
        # which allele index carries h1's base?
        h1_idx = 0 if a[-1] == h1_base else 1
        h2_idx = 1 - h1_idx
        # verify both alleles are the true bases (sanity)
        if (a[-1], b[-1]) == (h1_base, h2_base) or (a[-1], b[-1]) == (h2_base, h1_base):
            total_true_alleles_matched += 1
        # haplotype 0 carries allele f; correct if f == h1_idx (up to global flip)
        agree += 1 if f == h1_idx else 0

    recall = mapped / N_SNPS
    accuracy = max(agree / mapped, 1 - agree / mapped) if mapped else 0.0
    ratio = estimate_abundance(sites, flip)
    return {
        "n_detected_sites": len(sites),
        "n_mapped_to_true_snp": mapped,
        "variant_recall": round(recall, 4),
        "allele_matched": total_true_alleles_matched,
        "phasing_accuracy": round(accuracy, 4),
        "recovered_abundance_ratio": round(ratio, 4),
    }


def run() -> dict:
    h1, h2, truth = _haplotypes()

    arms = {}
    for label, r, n1, n2 in [("r=1", 1.0, COVERAGE * (HAP_LEN // READ_LEN), COVERAGE * (HAP_LEN // READ_LEN)),
                             ("r=3", 3.0, 3 * COVERAGE * (HAP_LEN // READ_LEN) // 2, COVERAGE * (HAP_LEN // READ_LEN) // 2)]:
        reads = _simulate(h1, n1, SEED) + _simulate(h2, n2, SEED + 1)
        score = _score(reads, h1, truth)
        score["true_ratio"] = r
        score["n_reads"] = len(reads)
        # phasing-free (assembly-free) abundance: per-site major/minor counts,
        # with a lower support threshold so the minor strain is not dropped.
        unphased_sites = detect_variant_sites(reads, k=KMER, min_support=2)
        score["phasing_free_abundance"] = {
            "n_sites_min_support_2": len(unphased_sites),
            "abundance_ratio": round(estimate_abundance_unphased(unphased_sites), 4),
        }
        arms[label] = score

    tnf_acc = _tnf_accuracy(h1, h2)

    payload = {
        "experiment": "production_e7_connectivity",
        "qualification_claimed": False,
        "haplotype_length": HAP_LEN,
        "n_snps": N_SNPS,
        "read_length": READ_LEN,
        "coverage": COVERAGE,
        "arms": arms,
        "composition_contrast": {
            "tnf_nearest_centroid_accuracy": round(tnf_acc, 4),
            "chance_level": 0.5,
        },
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
