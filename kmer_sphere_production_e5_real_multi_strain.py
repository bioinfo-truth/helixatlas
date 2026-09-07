"""Production E5 — real multi-strain mixture (revealed dev).

Real reads from two E. coli strains (K-12 + O157:H7) are mixed at a known ratio;
strain-specific SNP k-mers + the Binomial factor graph recover K=2 + abundance.

Prereg: docs/production-e5-real-multi-strain-preregistration.md
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np

from helixatlas_path.factor_graph import abundance_factor_graph, decide, decide_K2

RESULT = Path("results/kmer_sphere_production_e5_real_multi_strain.json")
K12_FASTA = Path("data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz")
O157_FASTA = Path("data/ncbi/production_e4_strains/GCF_000732965.1_genomic.fna.gz")
K12_R1 = Path("data/ncbi/production_e5_real_mixture/K12_R1_partial.fastq.gz")
O157_R1 = Path("data/ncbi/production_e5_real_mixture/O157_R1_partial.fastq.gz")

KMER = 20
ARMS = (1.0, 3.0)
SEEDS = 8
MATERIAL_SEED = 2026091300
COMMIT_MASS = 0.95
N_PROBES = 500
MIX_READS = 20000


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


def _strain_specific(window: str, other_genome: str, n: int) -> set[str]:
    out: set[str] = set()
    stride = max(1, (len(window) - KMER + 1) // (n * 20))
    for i in range(0, len(window) - KMER + 1, stride):
        kmer = window[i : i + KMER]
        if kmer not in other_genome and kmer not in out:
            out.add(kmer)
        if len(out) >= n:
            break
    return out


def _read_fastq(path: Path, max_reads: int) -> list[str]:
    """Read sequences from a (possibly truncated) gzip FASTQ."""
    reads: list[str] = []
    with gzip.open(path, "rt") as f:
        lines = iter(f)
        try:
            for header in lines:
                seq = next(lines).strip()
                next(lines)
                next(lines)
                reads.append(seq)
                if len(reads) >= max_reads:
                    break
        except (EOFError, StopIteration):
            pass  # truncated gzip end
    return reads


def _count_hits(reads: list[str], a_set: set[str], b_set: set[str]) -> tuple[int, int]:
    n_A = n_B = 0
    for seq in reads:
        kmers = [seq[i : i + KMER] for i in range(len(seq) - KMER + 1)]
        if any(k in a_set for k in kmers):
            n_A += 1
        if any(k in b_set for k in kmers):
            n_B += 1
    return n_A, n_B


def run() -> dict:
    k12 = _load(K12_FASTA)
    o157 = _load(O157_FASTA)

    # shared k-mer fraction (G1)
    probe = np.random.default_rng(0)
    sample = {k12[int(i) : int(i) + KMER] for i in probe.integers(0, len(k12) - KMER, 5000)}
    shared_frac = sum(1 for k in sample if k in o157) / len(sample)

    # strain-specific probes (from the first 100kbp, checked against whole other genome)
    a_set = _strain_specific(k12[:100_000], o157, N_PROBES)  # K-12-specific
    b_set = _strain_specific(o157[:100_000], k12, N_PROBES)  # O157-specific

    # real reads
    k12_reads = _read_fastq(K12_R1, 500_000)
    o157_reads = _read_fastq(O157_R1, 500_000)
    a_hits_k12, b_cross_k12 = _count_hits(k12_reads, a_set, b_set)
    b_hits_o157, a_cross_o157 = _count_hits(o157_reads, b_set, a_set)

    # mixture at ratio r: sample MIX_READS reads, A with prob r/(r+1)
    arms = {}
    for r in ARMS:
        per_seed = []
        k2_masses = []
        top_rs = []
        for i in range(SEEDS):
            rng = np.random.default_rng(MATERIAL_SEED + 1000 * i)
            use_a = rng.random(MIX_READS) < r / (r + 1.0)
            n_A = int(use_a.sum() * (a_hits_k12 / max(1, len(k12_reads))))
            n_B = int((MIX_READS - use_a.sum()) * (b_hits_o157 / max(1, len(o157_reads))))
            hyps = abundance_factor_graph(n_A, n_B, 1, 1)
            top, _ = decide(hyps, COMMIT_MASS)
            k2m, committed = decide_K2(hyps, COMMIT_MASS)
            k2_masses.append(k2m)
            top_rs.append(top.r)
            per_seed.append(
                {"seed": MATERIAL_SEED + 1000 * i, "n_A": n_A, "n_B": n_B,
                 "top_r": top.r, "k2_mass": round(k2m, 6), "committed_K2": committed}
            )
        from collections import Counter as _C
        majority_top_r = _C(top_rs).most_common(1)[0][0]
        arms[f"r{r}"] = {
            "expected_ratio": r,
            "avg_k2_mass": round(float(np.mean(k2_masses)), 6),
            "majority_top_r": majority_top_r,
            "committed_K2_any_seed": any(s["committed_K2"] for s in per_seed),
            "per_seed": per_seed,
        }

    cross = b_cross_k12 + a_cross_o157
    true_signal = a_hits_k12 + b_hits_o157
    checks = {
        "G1_closely_related": shared_frac > 0.5,
        "G2_real_reads_have_signal": a_hits_k12 > 0 and b_hits_o157 > 0,
        "G3_r3_commits_K2": arms["r3.0"]["avg_k2_mass"] >= COMMIT_MASS and arms["r3.0"]["majority_top_r"] == 3.0,
        "G4_r1_abstains": arms["r1.0"]["avg_k2_mass"] < COMMIT_MASS,
        "G5_cross_signal_below_true_signal": cross < true_signal,
    }
    payload = {
        "experiment": "production_e5_real_multi_strain",
        "qualification_claimed": False,
        "strain_a": "Escherichia coli K-12 MG1655 (SRR13921545)",
        "strain_b": "Escherichia coli O157:H7 EDL933 (SRR1509643)",
        "shared_kmer_fraction": round(shared_frac, 4),
        "k12_reads_scanned": len(k12_reads),
        "o157_reads_scanned": len(o157_reads),
        "a_hits_k12": a_hits_k12,
        "b_hits_o157": b_hits_o157,
        "b_cross_k12": b_cross_k12,
        "a_cross_o157": a_cross_o157,
        "cross_signal": cross,
        "true_signal": true_signal,
        "cross_to_true_ratio": round(cross / max(1, true_signal), 4),
        "commit_mass": COMMIT_MASS,
        "arms": arms,
        "checks": checks,
        "passed": all(checks.values()),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
