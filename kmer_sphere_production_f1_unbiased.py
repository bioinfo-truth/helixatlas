"""Production F1 — unbiased real reads (reservoir sample of FULL runs).

Streams the FULL ENA runs with reservoir sampling (uniform across the whole
run, not the read-order-biased first N), then re-runs the measured strain
calibration and confirms it recovers the abundance ratio.

Prereg: docs/production-e5-calibration-findings.md (extension)
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np

from helixatlas_path.strain_calibration import calibrate, uniform_probes

RESULT = Path("results/kmer_sphere_production_f1_unbiased.json")
K12_FASTA = Path("data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz")
O157_FASTA = Path("data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz")
K12_R1 = Path("data/ncbi/production_f1_unbiased/K12_full_R1.fastq.gz")
O157_R1 = Path("data/ncbi/production_f1_unbiased/O157_full_R1.fastq.gz")

KMER = 20
N_PROBES = 200
SAMPLE = 150_000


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


def _reservoir_sample(path: Path, k: int, seed: int) -> list[str]:
    """Uniform reservoir sample of ``k`` reads from a (full) FASTQ, then dedup."""
    rng = np.random.default_rng(seed)
    reservoir: list[str] = []
    i = 0
    with gzip.open(path, "rt") as f:
        it = iter(f)
        try:
            for _h in it:
                seq = next(it).strip()
                next(it)
                next(it)
                if i < k:
                    reservoir.append(seq)
                else:
                    j = int(rng.integers(0, i + 1))
                    if j < k:
                        reservoir[j] = seq
                i += 1
        except (EOFError, StopIteration):
            pass
    return list(set(reservoir))  # dedup


def run() -> dict:
    k12 = _load(K12_FASTA)
    o157 = _load(O157_FASTA)
    a_probes = set(uniform_probes(k12, o157, N_PROBES))
    b_probes = set(uniform_probes(o157, k12, N_PROBES))
    k12_reads = _reservoir_sample(K12_R1, SAMPLE, 42)
    o157_reads = _reservoir_sample(O157_R1, SAMPLE, 43)

    cal = calibrate(k12, o157, k12_reads, o157_reads, a_probes, b_probes)

    arms = {}
    for r in (1.0, 3.0):
        M = 20000
        n_A_reads = M * r / (r + 1.0)
        n_B_reads = M / (r + 1.0)
        n_A_obs = n_A_reads * cal.p_A + n_B_reads * cal.eps_BA
        n_B_obs = n_B_reads * cal.p_B + n_A_reads * cal.eps_AB
        r_hat = cal.correct(n_A_obs, n_B_obs, n_A_reads, n_B_reads)
        arms[f"r{r}"] = {
            "expected": r,
            "recovered_ratio": round(r_hat, 3) if r_hat == r_hat else None,
        }

    payload = {
        "experiment": "production_f1_unbiased",
        "qualification_claimed": False,
        "n_probes": N_PROBES,
        "reads_sampled": {"k12": len(k12_reads), "o157": len(o157_reads)},
        "calibration": {
            "epsilon_base_A": round(cal.epsilon_base_A, 5),
            "epsilon_base_B": round(cal.epsilon_base_B, 5),
            "p_A": round(cal.p_A, 7),
            "p_B": round(cal.p_B, 7),
            "eps_AB": round(cal.eps_AB, 7),
            "eps_BA": round(cal.eps_BA, 7),
        },
        "arms": arms,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
