"""Strain-level abundance calibration — reusable cross-contamination correction.

The strain discriminator's raw read counts are contaminated: a read from strain A
can, via a single sequencing error, hit a strain-B-specific k-mer.  The
correction is decomposed into *reusable* pieces rather than black-box constants:

- ``epsilon_base``: per-base sequencing error rate — a single platform constant
  (Illumina ~1%), calibrated once and reused across strain pairs;
- ``bridgable_fraction``: fraction of a strain's specific k-mers that are one
  substitution away from the other genome — computed from the two reference
  genomes, not measured;
- ``probe_efficiency``: geometric hit rate of a probe set — computed from probe
  count, read length and genome size.

Then ``epsilon_AB = epsilon_base * bridgable_fraction * probe_efficiency`` and the
observed counts are corrected before the abundance ratio is taken.
"""

from __future__ import annotations

from collections import Counter

from .occurrence_index import reverse_complement

KMER = 20
BASES = "ACGT"
_ENCODE = {"A": 0, "C": 1, "G": 2, "T": 3}


def _encode(kmer: str) -> int:
    v = 0
    for b in kmer:
        v = (v << 2) | _ENCODE[b]
    return v


def _kmer_set(genome: str, k: int = KMER) -> set[int]:
    return {_encode(genome[i : i + k]) for i in range(len(genome) - k + 1)}


def uniform_probes(genome: str, other_genome: str, n: int, k: int = KMER) -> list[str]:
    """``n`` strain-specific k-mers sampled uniformly across the whole genome.

    Collects every strain-specific k-mer (present in ``genome``, absent from
    ``other_genome``) in position order, then takes ``n`` evenly spaced ones, so
    the probes span the full genome rather than a dense window.
    """
    other = _kmer_set(other_genome, k)
    specific: list[str] = []
    seen: set[int] = set()
    for i in range(len(genome) - k + 1):
        kmer = genome[i : i + k]
        enc = _encode(kmer)
        if enc not in other and enc not in seen:
            specific.append(kmer)
            seen.add(enc)
    if len(specific) <= n:
        return specific
    stride = len(specific) // n
    return [specific[i] for i in range(0, len(specific), stride)][:n]


def read_hits(seq: str, probes: set[str], k: int = KMER) -> bool:
    """Whether ``seq`` contains any probe k-mer on EITHER strand.

    Reads are double-stranded: a reverse-strand read matches a forward-literal
    probe only through its reverse complement (forward-canonicalization, per
    ``occurrence_index``).  A single read is one observation either way.
    """
    fwd = [seq[i : i + k] for i in range(len(seq) - k + 1)]
    if any(km in probes for km in fwd):
        return True
    rc = reverse_complement(seq)
    return any(rc[i : i + k] in probes for i in range(len(rc) - k + 1))


def probe_efficiency(n_probes: int, read_length: int, k: int, genome_size: int) -> float:
    """Geometric fraction of reads expected to hit any of ``n_probes``."""
    return (n_probes * (read_length - k + 1)) / genome_size


def bridgable_fraction(probes: list[str], other_genome: str, k: int = KMER) -> float:
    """Fraction of ``probes`` one substitution away from ``other_genome``.

    A probe one substitution away from the other genome can be produced by a
    single sequencing error (rate ``epsilon_base``); a probe two substitutions
    away needs two independent errors and is neglected.
    """
    if not probes:
        return 0.0
    bridgable = 0
    for probe in probes:
        for pos in range(k):
            for alt in BASES:
                if alt != probe[pos]:
                    neighbor = probe[:pos] + alt + probe[pos + 1 :]
                    if neighbor in other_genome:
                        bridgable += 1
                        break
            else:
                continue
            break
    return bridgable / len(probes)


def cross_rate(
    probes: list[str],
    other_genome: str,
    epsilon_base: float,
    n_probes: int,
    read_length: int,
    genome_size: int,
    k: int = KMER,
) -> float:
    """epsilon_AB = epsilon_base * bridgable_fraction * probe_efficiency."""
    return (
        epsilon_base
        * bridgable_fraction(probes, other_genome, k)
        * probe_efficiency(n_probes, read_length, k, genome_size)
    )


def correct_abundance(
    n_A_obs: float,
    n_B_obs: float,
    n_A_reads: float,
    n_B_reads: float,
    p_A: float,
    p_B: float,
    eps_AB: float,
    eps_BA: float,
) -> float:
    """Correct observed hits for cross-contamination, then normalize by efficiency.

    Returns the abundance ratio r = (A reads) / (B reads).
    """
    n_A_true = n_A_obs - n_B_reads * eps_BA
    n_B_true = n_B_obs - n_A_reads * eps_AB
    if n_B_true <= 0 or p_B <= 0:
        return float("nan")
    return (n_A_true / p_A) / (n_B_true / p_B)
