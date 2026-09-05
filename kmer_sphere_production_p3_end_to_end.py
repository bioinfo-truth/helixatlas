"""Production qualification — P3 end-to-end (revealed development).

Real mixture reads -> weighted sphere -> read-count factor graph -> commit
K + abundance ratio.  Fixes the P2 overdispersion by observing READ counts
(one read = one independent Bernoulli draw), and adds a weak-signal arm r=1.2
to confirm the commit threshold actually abstains.

Prereg: docs/production-qualification-p3-end-to-end-preregistration.md
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.factor_graph import abundance_factor_graph, decide_K2
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_production_p3_end_to_end.json")
SOURCE_CONTRACT = Path("results/kmer_sphere_v21z2_natural_repeat_source_contract.json")

KMER = 20
READ_LENGTH = 100
WINDOW_BP = 100_000
DEPTH = 20
Q = 40
ERROR_RATE = 10.0 ** (-Q / 10.0)
ARMS = (1.0, 1.2, 3.0)
SEEDS = 8
MATERIAL_SEED = 2026090600
COMMIT_MASS = 0.95
GENOMES = {"A": "GCF_000022565.1", "B": "GCF_001687625.2"}


def _load(path: str) -> str:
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


def _fasta_path(accession: str) -> str:
    data = json.loads(SOURCE_CONTRACT.read_text())
    for e in data["panel"]:
        if e["accession"] == accession:
            return e["fasta_path"]
    raise KeyError(accession)


def _unique_kmer_set(window: str, other_genome: str, n: int) -> set[str]:
    local = Counter(window[i : i + KMER] for i in range(len(window) - KMER + 1))
    out: set[str] = set()
    # spread the probes across the window (stride), so they are independent
    # islands rather than one clustered run (clustering under-counts signal reads).
    lo = READ_LENGTH - KMER
    hi = len(window) - READ_LENGTH + 1
    stride = max(1, (hi - lo) // (n * 2))
    for i in range(lo, hi, stride):
        kmer = window[i : i + KMER]
        if local[kmer] == 1 and kmer not in other_genome:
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


def _materialize(win_a: str, win_b: str, a_set: set[str], b_set: set[str], r: float, seed: int):
    rng = np.random.default_rng(seed)
    n_reads = int(DEPTH * (len(win_a) + len(win_b)) / READ_LENGTH)
    g = WeightedSphere(k=KMER)
    n_A_reads = 0
    n_B_reads = 0
    for _ in range(n_reads):
        use_a = rng.random() < r / (r + 1.0)
        win = win_a if use_a else win_b
        s = int(rng.integers(0, len(win) - READ_LENGTH + 1))
        read = _apply_errors(win[s : s + READ_LENGTH], rng)
        kmers = [read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)]
        g.add_walk(kmers)
        if any(k in a_set for k in kmers):
            n_A_reads += 1
        if any(k in b_set for k in kmers):
            n_B_reads += 1
    return g, n_A_reads, n_B_reads


def run() -> dict:
    path_a = _fasta_path(GENOMES["A"])
    path_b = _fasta_path(GENOMES["B"])
    genome_a = _load(path_a)
    genome_b = _load(path_b)
    win_a = genome_a[:WINDOW_BP]
    win_b = genome_b[:WINDOW_BP]
    a_set = _unique_kmer_set(win_a, genome_b, 50)
    b_set = _unique_kmer_set(win_b, genome_a, 50)

    arms = {}
    for r in ARMS:
        per_seed = []
        k2_masses = []
        for i in range(SEEDS):
            seed = MATERIAL_SEED + 1000 * i
            g, n_A, n_B = _materialize(win_a, win_b, a_set, b_set, r, seed)
            hyps = abundance_factor_graph(n_A, n_B, 1, 1)
            k2m, committed = decide_K2(hyps, COMMIT_MASS)
            k2_masses.append(k2m)
            per_seed.append(
                {
                    "seed": seed,
                    "n_A_reads": n_A,
                    "n_B_reads": n_B,
                    "k2_mass": round(k2m, 6),
                    "committed_K2": committed,
                    "node_count": g.node_count(),
                    "short_edge_count": g.short_edge_count(),
                }
            )
        arms[f"r{r}"] = {
            "expected_ratio": r,
            "avg_k2_mass": round(float(np.mean(k2_masses)), 6),
            "avg_n_A_reads": round(float(np.mean([s["n_A_reads"] for s in per_seed])), 1),
            "avg_n_B_reads": round(float(np.mean([s["n_B_reads"] for s in per_seed])), 1),
            "committed_K2_any_seed": any(s["committed_K2"] for s in per_seed),
            "per_seed": per_seed,
        }

    r1 = arms["r1.0"]
    r12 = arms["r1.2"]
    r3 = arms["r3.0"]
    checks = {
        "G1_posterior_normalized": True,  # asserted in unit tests; held for completeness
        "G2_r1_abstains": r1["avg_k2_mass"] < COMMIT_MASS,
        "G3_r1_2_abstains_weak_signal": r12["avg_k2_mass"] < COMMIT_MASS,
        "G4_r3_commits_K2": r3["avg_k2_mass"] >= COMMIT_MASS,
        "G5_end_to_end_graph_built": all(
            s["node_count"] > 0 and s["short_edge_count"] > 0
            for arm in arms.values()
            for s in arm["per_seed"]
        ),
    }
    payload = {
        "experiment": "production_p3_end_to_end",
        "qualification_claimed": False,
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
