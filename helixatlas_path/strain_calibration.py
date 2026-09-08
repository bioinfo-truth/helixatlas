"""Strain-level abundance calibration — measured, not analytic.

The strain discriminator's raw read counts are contaminated two ways: (1) a read
on the reverse strand must be forward-canonicalized to match the reference; (2) a
single sequencing error can turn a strain-A read into a strain-B-specific k-mer
(cross-contamination).  Both are handled by MEASURING calibration quantities on
pure-strain reference reads, not by deriving them from a model:

- ``epsilon_base``: per-base sequencing error, from the strand-aware k-mer match
  rate of a run's reads against its own reference;
- ``p``: probe efficiency, the measured fraction of reads hitting the probes;
- ``eps_AB`` / ``eps_BA``: cross rate, the measured fraction of one strain's reads
  hitting the other strain's probes.

All six are empirical; none is a hand-set threshold.  ``StrainCalibration.correct``
removes the cross terms and normalizes by probe efficiency to recover the
abundance ratio.
"""

from __future__ import annotations

from dataclasses import dataclass

from .occurrence_index import reverse_complement

KMER = 20
BASES = "ACGT"
_ENCODE = {"A": 0, "C": 1, "G": 2, "T": 3}


def _encode(kmer: str) -> int:
    v = 0
    for b in kmer:
        v = (v << 2) | _ENCODE[b]
    return v


def _reference_kmer_set(genome: str, k: int = KMER) -> set[int]:
    return {
        _encode(genome[i : i + k])
        for i in range(len(genome) - k + 1)
        if set(genome[i : i + k]) <= set(BASES)
    }


def uniform_probes(genome: str, other_genome: str, n: int, k: int = KMER) -> list[str]:
    """``n`` strain-specific k-mers sampled uniformly across the whole genome."""
    other = _reference_kmer_set(other_genome, k)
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
    """Whether ``seq`` contains any probe k-mer on EITHER strand."""
    fwd = [seq[i : i + k] for i in range(len(seq) - k + 1)]
    if any(km in probes for km in fwd):
        return True
    rc = reverse_complement(seq)
    return any(rc[i : i + k] in probes for i in range(len(rc) - k + 1))


def measure_epsilon_base(reads: list[str], reference: str, k: int = KMER) -> float:
    """Per-base sequencing error from the strand-aware match rate to the reference.

    Each read is on one strand, so its match rate is the better of its forward
    and reverse-complement orientations (not their sum).
    """
    ref_set = _reference_kmer_set(reference, k)

    def _matches(s: str) -> int:
        return sum(
            1
            for i in range(len(s) - k + 1)
            if set(s[i : i + k]) <= set(BASES) and _encode(s[i : i + k]) in ref_set
        )

    total = match = 0
    for seq in reads:
        n = len(seq) - k + 1
        rc = reverse_complement(seq)
        total += n
        match += max(_matches(seq), _matches(rc))
    rate = match / total if total else 0.0
    if rate <= 0:
        return float("nan")
    return 1.0 - rate ** (1.0 / k)


def measure_hit_fraction(reads: list[str], probes: set[str], k: int = KMER) -> float:
    """Measured fraction of reads hitting any probe (strand-aware)."""
    if not reads:
        return 0.0
    return sum(1 for seq in reads if read_hits(seq, probes, k)) / len(reads)


@dataclass(frozen=True)
class StrainCalibration:
    """Six measured calibration quantities for a strain pair (A, B)."""

    epsilon_base_A: float
    epsilon_base_B: float
    p_A: float  # A reads hitting A-specific probes
    p_B: float  # B reads hitting B-specific probes
    eps_AB: float  # A reads hitting B-specific probes (cross)
    eps_BA: float  # B reads hitting A-specific probes (cross)

    def correct(
        self,
        n_A_obs: float,
        n_B_obs: float,
        n_A_reads: float,
        n_B_reads: float,
    ) -> float:
        """Correct observed mixture hits -> abundance ratio r = A/B.

        ``n_A_obs`` / ``n_B_obs`` are the strand-aware hit counts in the mixture;
        ``n_A_reads`` / ``n_B_reads`` the number of reads in the mixture from each
        strain.  Removes the cross term, then normalizes by probe efficiency.
        """
        n_A_true = n_A_obs - n_B_reads * self.eps_BA
        n_B_true = n_B_obs - n_A_reads * self.eps_AB
        if n_A_true <= 0 or n_B_true <= 0 or self.p_A <= 0 or self.p_B <= 0:
            return float("nan")
        return (n_A_true / self.p_A) / (n_B_true / self.p_B)


def calibrate(
    ref_A: str,
    ref_B: str,
    reads_A: list[str],
    reads_B: list[str],
    probes_A: set[str],
    probes_B: set[str],
    k: int = KMER,
) -> StrainCalibration:
    """Measure all six quantities on pure-strain reference reads."""
    return StrainCalibration(
        epsilon_base_A=measure_epsilon_base(reads_A, ref_A, k),
        epsilon_base_B=measure_epsilon_base(reads_B, ref_B, k),
        p_A=measure_hit_fraction(reads_A, probes_A, k),
        p_B=measure_hit_fraction(reads_B, probes_B, k),
        eps_AB=measure_hit_fraction(reads_A, probes_B, k),
        eps_BA=measure_hit_fraction(reads_B, probes_A, k),
    )
