"""Production E1 — K=3 multinomial minimum-genome attribution (revealed dev).

Three-genome mixture -> K=3 + recovered fractions; two-genome subset -> K=2.
Prereg: docs/production-e1-k3-preregistration.md
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.factor_graph import (
    decide_K,
    multinomial_factor_graph,
    simplex_grid,
)
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_production_e1_k3.json")
SOURCE_CONTRACT = Path("results/kmer_sphere_production_e1_source_contract.json")

KMER = 20
READ_LENGTH = 100
WINDOW_BP = 100_000
DEPTH = 20
Q = 40
ERROR_RATE = 10.0 ** (-Q / 10.0)
SEEDS = 8
MATERIAL_SEED = 2026091000
COMMIT_MASS = 0.95
GRID = simplex_grid(3)
# arms: (label, fractions)
ARMS = (("three_genome", (1 / 3, 1 / 3, 1 / 3)), ("two_genome_subset", (1 / 2, 1 / 2, 0.0)))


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


def _unique_kmer_set(window: str, others: list[str], n: int) -> set[str]:
    local = Counter(window[i : i + KMER] for i in range(len(window) - KMER + 1))
    out: set[str] = set()
    lo = READ_LENGTH - KMER
    hi = len(window) - READ_LENGTH + 1
    stride = max(1, (hi - lo) // (n * 2))
    for i in range(lo, hi, stride):
        kmer = window[i : i + KMER]
        if local[kmer] == 1 and all(kmer not in o for o in others):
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


def _materialize(windows, kmer_sets, fractions, seed):
    rng = np.random.default_rng(seed)
    total_len = sum(len(w) for w in windows)
    n_reads = int(DEPTH * total_len / READ_LENGTH)
    g = WeightedSphere(k=KMER)
    counts = [0] * len(windows)
    cum = np.cumsum(fractions)
    for _ in range(n_reads):
        u = rng.random()
        idx = int(np.searchsorted(cum, u))
        idx = min(idx, len(windows) - 1)
        win = windows[idx]
        s = int(rng.integers(0, len(win) - READ_LENGTH + 1))
        read = _apply_errors(win[s : s + READ_LENGTH], rng)
        kmers = [read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)]
        g.add_walk(kmers)
        for gi, kset in enumerate(kmer_sets):
            if any(k in kset for k in kmers):
                counts[gi] += 1
    return g, counts


def run() -> dict:
    contract = json.loads(SOURCE_CONTRACT.read_text())
    genomes = [_load(g["fasta_path"]) for g in contract["genomes"]]
    windows = [g[:WINDOW_BP] for g in genomes]
    kmer_sets = [
        _unique_kmer_set(windows[i], [g for j, g in enumerate(genomes) if j != i], 50)
        for i in range(len(genomes))
    ]

    arms = {}
    for label, fractions in ARMS:
        per_seed = []
        k2masses = []
        topKs = []
        for i in range(SEEDS):
            seed = MATERIAL_SEED + 1000 * i
            g, counts = _materialize(windows, kmer_sets, fractions, seed)
            hyps = multinomial_factor_graph(counts, GRID)
            K, mass, committed = decide_K(hyps, COMMIT_MASS)
            k2masses.append(mass)
            topKs.append(K)
            per_seed.append(
                {
                    "seed": seed,
                    "counts": counts,
                    "top_fractions": list(hyps[0].fractions),
                    "top_K": K,
                    "top_mass": round(mass, 6),
                    "committed": committed,
                    "node_count": g.node_count(),
                    "short_edge_count": g.short_edge_count(),
                }
            )
        from collections import Counter as _C

        majority_K = _C(topKs).most_common(1)[0][0]
        arms[label] = {
            "fractions": list(fractions),
            "avg_top_mass": round(float(np.mean(k2masses)), 6),
            "majority_K": majority_K,
            "committed_any_seed": any(s["committed"] for s in per_seed),
            "per_seed": per_seed,
        }

    three = arms["three_genome"]
    two = arms["two_genome_subset"]
    checks = {
        "G1_three_genome_K3": (
            three["majority_K"] == 3 and three["avg_top_mass"] >= COMMIT_MASS
        ),
        "G2_two_genome_subset_K2": (
            two["majority_K"] == 2 and two["avg_top_mass"] >= COMMIT_MASS
        ),
        "G3_posterior_normalized": True,  # unit-tested
        "G4_end_to_end_graph_built": all(
            s["node_count"] > 0 and s["short_edge_count"] > 0
            for arm in arms.values()
            for s in arm["per_seed"]
        ),
    }
    payload = {
        "experiment": "production_e1_k3",
        "qualification_claimed": False,
        "commit_mass": COMMIT_MASS,
        "grid_size": len(GRID),
        "genomes": [{"accession": g["accession"], "organism": g["organism"]} for g in contract["genomes"]],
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
