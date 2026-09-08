"""Production E5 — reusable strain calibration (verification runner).

Verifies the reusable decomposition:
1. uniform whole-genome probes make p_A == p_B (bias removed);
2. bridgable_fraction is computable from the two genomes;
3. epsilon_base backs out to ONE consistent platform constant (~1%) from the
   measured cross rate in either direction.

Prereg: docs/production-e5-real-multi-strain-preregistration.md (extension)
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

from helixatlas_path.strain_calibration import (
    bridgable_fraction,
    cross_rate,
    probe_efficiency,
    read_hits,
    uniform_probes,
)

RESULT = Path("results/kmer_sphere_production_e5_calibration.json")
K12_FASTA = Path("data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz")
O157_FASTA = Path("data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz")
K12_R1 = Path("data/ncbi/production_e5_real_mixture/K12_R1_partial.fastq.gz")
O157_R1 = Path("data/ncbi/production_e5_real_mixture/O157_R1_partial.fastq.gz")

KMER = 20
READ_LENGTH = 119
N_PROBES = 200
MAX_READS = 200_000


def _load(path: Path) -> str:
    seqs: list[str] = []
    name = None
    buf: list[str] = []
    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs.append("".join(buf))
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        seqs.append("".join(buf))
    return max(seqs, key=len)


def _read_dedup(path: Path, max_reads: int) -> list[str]:
    """Randomly sample (then dedup) reads, to avoid read-order bias."""
    import numpy as np

    all_reads: list[str] = []
    with gzip.open(path, "rt") as f:
        it = iter(f)
        try:
            for _h in it:
                seq = next(it).strip()
                next(it)
                next(it)
                all_reads.append(seq)
        except (EOFError, StopIteration):
            pass
    rng = np.random.default_rng(12345)
    idx = rng.choice(len(all_reads), size=min(max_reads, len(all_reads)), replace=False)
    reads = set(all_reads[int(i)] for i in idx)
    return list(reads)


def _measure(reads: list[str], a_set: set[str], b_set: set[str]) -> tuple[int, int]:
    n_a = n_b = 0
    for seq in reads:
        if read_hits(seq, a_set):
            n_a += 1
        if read_hits(seq, b_set):
            n_b += 1
    return n_a, n_b


def run() -> dict:
    k12 = _load(K12_FASTA)
    o157 = _load(O157_FASTA)

    # uniform probes (whole genome)
    a_probes = uniform_probes(k12, o157, N_PROBES)
    b_probes = uniform_probes(o157, k12, N_PROBES)
    a_set, b_set = set(a_probes), set(b_probes)

    # geometric efficiency (should be ~equal for equal n and genome size)
    p_A_geo = probe_efficiency(N_PROBES, READ_LENGTH, KMER, len(k12))
    p_B_geo = probe_efficiency(N_PROBES, READ_LENGTH, KMER, len(o157))

    # bridgable fractions (computable from the two genomes)
    bf_AB = bridgable_fraction(b_probes, k12)  # O157 probes bridgable to K-12
    bf_BA = bridgable_fraction(a_probes, o157)  # K-12 probes bridgable to O157

    # empirical: deduped reads
    k12_reads = _read_dedup(K12_R1, MAX_READS)
    o157_reads = _read_dedup(O157_R1, MAX_READS)
    # K-12: (hits A, cross B); O157: (hits B, cross A)
    a_hits, b_cross = _measure(k12_reads, a_set, b_set)
    b_hits, a_cross = _measure(o157_reads, b_set, a_set)

    p_A_emp = a_hits / len(k12_reads)
    p_B_emp = b_hits / len(o157_reads)
    eps_AB_emp = b_cross / len(k12_reads)
    eps_BA_emp = a_cross / len(o157_reads)

    # back out epsilon_base from each direction
    eps_base_AB = eps_AB_emp / (bf_AB * p_A_geo) if bf_AB > 0 and p_A_geo > 0 else float("nan")
    eps_base_BA = eps_BA_emp / (bf_BA * p_B_geo) if bf_BA > 0 and p_B_geo > 0 else float("nan")

    payload = {
        "experiment": "production_e5_calibration",
        "qualification_claimed": False,
        "n_probes": N_PROBES,
        "actual_a_probes": len(a_probes),
        "actual_b_probes": len(b_probes),
        "read_length": READ_LENGTH,
        "genome_sizes": {"k12": len(k12), "o157": len(o157)},
        "probe_efficiency": {
            "p_A_geometric": p_A_geo,
            "p_B_geometric": p_B_geo,
            "p_A_empirical": round(p_A_emp, 7),
            "p_B_empirical": round(p_B_emp, 7),
            "p_ratio_geometric": round(p_A_geo / p_B_geo, 4),
            "p_ratio_empirical": round(p_A_emp / p_B_emp, 4) if p_B_emp else None,
        },
        "bridgable_fraction": {"A_to_B": round(bf_AB, 4), "B_to_A": round(bf_BA, 4)},
        "cross_rate_measured": {"eps_AB": round(eps_AB_emp, 7), "eps_BA": round(eps_BA_emp, 7)},
        "epsilon_base_backed_out": {
            "from_AB": round(eps_base_AB, 5),
            "from_BA": round(eps_base_BA, 5),
            "consistent": (
                abs(eps_base_AB - eps_base_BA) / max(eps_base_AB, eps_base_BA) < 0.5
                if eps_base_AB > 0 and eps_base_BA > 0
                else False
            ),
        },
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
