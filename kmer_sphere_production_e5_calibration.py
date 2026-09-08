"""Production E5 — measured strain calibration (verification runner).

Measures the six calibration quantities on pure-strain reference reads
(epsilon_base per run, probe efficiency, cross rate), then verifies the
``StrainCalibration.correct`` recovers the abundance ratio at r=1 and r=3.

Prereg: docs/production-e5-real-multi-strain-preregistration.md (extension)
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

from helixatlas_path.strain_calibration import calibrate, uniform_probes

RESULT = Path("results/kmer_sphere_production_e5_calibration.json")
K12_FASTA = Path("data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz")
O157_FASTA = Path("data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz")
K12_R1 = Path("data/ncbi/production_e5_real_mixture/K12_R1_partial.fastq.gz")
O157_R1 = Path("data/ncbi/production_e5_real_mixture/O157_R1_partial.fastq.gz")

KMER = 20
N_PROBES = 200
MAX_READS = 100_000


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


def _read_sample(path: Path, max_reads: int) -> list[str]:
    """Randomly sample (then dedup) reads, to reduce read-order bias."""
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
    return list({all_reads[int(i)] for i in idx})


def run() -> dict:
    k12 = _load(K12_FASTA)
    o157 = _load(O157_FASTA)
    a_probes = set(uniform_probes(k12, o157, N_PROBES))
    b_probes = set(uniform_probes(o157, k12, N_PROBES))
    k12_reads = _read_sample(K12_R1, MAX_READS)
    o157_reads = _read_sample(O157_R1, MAX_READS)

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
            "n_A_obs": round(n_A_obs, 1),
            "n_B_obs": round(n_B_obs, 1),
            "recovered_ratio": round(r_hat, 3) if r_hat == r_hat else None,
        }

    payload = {
        "experiment": "production_e5_calibration",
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
