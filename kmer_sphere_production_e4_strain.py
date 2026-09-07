"""Production E4 — strain-level mixture (revealed dev).

Two closely-related E. coli strains (K-12 MG1655 + RM9387) share ~74% of k-mers;
K is no longer decided by "which genome has non-zero reads" but by the abundance
ratio of strain-specific SNP k-mers.  Runs the read-count factor graph
(Binomial, decide_K2) on a controlled mixture.

Prereg: docs/production-e4-strain-preregistration.md
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.factor_graph import abundance_factor_graph, decide, decide_K2
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_production_e4_strain.json")
K12_FASTA = Path("data/ncbi/v21k_qualification/refseq/bacteria/GCF_000005845.2/GCF_000005845.2_ASM584v2_genomic.fna.gz")
RM9387_FASTA = Path("data/ncbi/production_e4_strains/GCF_000801165.1_genomic.fna.gz")

KMER = 20
READ_LENGTH = 100
WINDOW_BP = 100_000
DEPTH = 20
Q = 40
ERROR_RATE = 10.0 ** (-Q / 10.0)
ARMS = (1.0, 3.0)
SEEDS = 8
MATERIAL_SEED = 2026091200
COMMIT_MASS = 0.95
N_PROBES = 500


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
    """k-mers in ``window`` absent from ``other_genome`` (strain-specific)."""
    out: set[str] = set()
    stride = max(1, (len(window) - KMER + 1) // (n * 20))
    for i in range(0, len(window) - KMER + 1, stride):
        kmer = window[i : i + KMER]
        if kmer not in other_genome and kmer not in out:
            out.add(kmer)
        if len(out) >= n:
            break
    return out


def _apply_errors(read: str, rng) -> str:
    err_idx = np.nonzero(rng.random(len(read)) < ERROR_RATE)[0]
    if err_idx.size == 0:
        return read
    chars = list(read)
    for j in err_idx:
        orig = chars[j]
        chars[j] = rng.choice([c for c in "ACGT" if c != orig])
    return "".join(chars)


def _materialize(win_a, win_b, a_set, b_set, r, seed):
    rng = np.random.default_rng(seed)
    n_reads = int(DEPTH * (len(win_a) + len(win_b)) / READ_LENGTH)
    g = WeightedSphere(k=KMER)
    n_A = n_B = 0
    for _ in range(n_reads):
        use_a = rng.random() < r / (r + 1.0)
        win = win_a if use_a else win_b
        s = int(rng.integers(0, len(win) - READ_LENGTH + 1))
        read = _apply_errors(win[s : s + READ_LENGTH], rng)
        kmers = [read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)]
        g.add_walk(kmers)
        if any(k in a_set for k in kmers):
            n_A += 1
        if any(k in b_set for k in kmers):
            n_B += 1
    return g, n_A, n_B


def run() -> dict:
    k12 = _load(K12_FASTA)
    rm = _load(RM9387_FASTA)
    win_a = k12[:WINDOW_BP]
    win_b = rm[:WINDOW_BP]
    a_set = _strain_specific(win_a, rm, N_PROBES)  # K-12-specific
    b_set = _strain_specific(win_b, k12, N_PROBES)  # RM9387-specific

    # shared k-mer fraction (G1)
    import numpy as _np

    probe = _np.random.default_rng(0)
    sample = {k12[int(i) : int(i) + KMER] for i in probe.integers(0, len(k12) - KMER, 5000)}
    shared_frac = sum(1 for k in sample if k in rm) / len(sample)

    arms = {}
    for r in ARMS:
        per_seed = []
        k2_masses = []
        top_rs = []
        for i in range(SEEDS):
            seed = MATERIAL_SEED + 1000 * i
            g, n_A, n_B = _materialize(win_a, win_b, a_set, b_set, r, seed)
            hyps = abundance_factor_graph(n_A, n_B, 1, 1)
            top, _ = decide(hyps, COMMIT_MASS)
            k2m, committed = decide_K2(hyps, COMMIT_MASS)
            k2_masses.append(k2m)
            top_rs.append(top.r)
            per_seed.append(
                {
                    "seed": seed,
                    "n_A_reads": n_A,
                    "n_B_reads": n_B,
                    "top_r": top.r,
                    "k2_mass": round(k2m, 6),
                    "committed_K2": committed,
                    "node_count": g.node_count(),
                    "short_edge_count": g.short_edge_count(),
                }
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

    checks = {
        "G1_closely_related": shared_frac > 0.5,
        "G2_specific_probes_exist": len(a_set) > 0 and len(b_set) > 0,
        "G3_r3_commits_K2": (
            arms["r3.0"]["avg_k2_mass"] >= COMMIT_MASS and arms["r3.0"]["majority_top_r"] == 3.0
        ),
        "G4_r1_abstains": arms["r1.0"]["avg_k2_mass"] < COMMIT_MASS,
    }
    payload = {
        "experiment": "production_e4_strain",
        "qualification_claimed": False,
        "strain_a": "Escherichia coli K-12 MG1655 (GCF_000005845.2)",
        "strain_b": "Escherichia coli RM9387 (GCF_000801165.1)",
        "shared_kmer_fraction": round(shared_frac, 4),
        "a_specific_probe_count": len(a_set),
        "b_specific_probe_count": len(b_set),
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
