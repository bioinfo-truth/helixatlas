"""Production qualification — P4 frozen blind (the qualification run).

Runs the P3 end-to-end pipeline ONCE on the heldout two-genome mixture, against
the frozen gates (docs/production-qualification-p4-blind-preregistration.md).
Heldout arms r ∈ {2, 1/2}; regression arms r ∈ {1, 3} confirm the pipeline's
calibration generalizes to the fresh genomes.

This is the qualification run: if all gates pass, ``qualification_claimed`` is
set ``true`` for the envelope defined in the prereg.
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.factor_graph import abundance_factor_graph, decide, decide_K2
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_production_p4_blind.json")
SOURCE_CONTRACT = Path("results/kmer_sphere_production_p4_source_contract.json")

KMER = 20
READ_LENGTH = 100
WINDOW_BP = 100_000
DEPTH = 20
Q = 40
ERROR_RATE = 10.0 ** (-Q / 10.0)
ARMS = (1.0, 2.0, 0.5, 3.0)
SEEDS = 8
MATERIAL_SEED = 2026090800
COMMIT_MASS = 0.95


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


def _unique_kmer_set(window: str, other_genome: str, n: int) -> set[str]:
    local = Counter(window[i : i + KMER] for i in range(len(window) - KMER + 1))
    out: set[str] = set()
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
    contract = json.loads(SOURCE_CONTRACT.read_text())
    genome_a = _load(contract["genomes"][0]["fasta_path"])
    genome_b = _load(contract["genomes"][1]["fasta_path"])
    win_a = genome_a[:WINDOW_BP]
    win_b = genome_b[:WINDOW_BP]
    a_set = _unique_kmer_set(win_a, genome_b, 50)
    b_set = _unique_kmer_set(win_b, genome_a, 50)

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
        "G1_r2_commits_K2_top_2": (
            arms["r2.0"]["avg_k2_mass"] >= COMMIT_MASS and arms["r2.0"]["majority_top_r"] == 2.0
        ),
        "G2_r0_5_commits_K2_top_0_5": (
            arms["r0.5"]["avg_k2_mass"] >= COMMIT_MASS and arms["r0.5"]["majority_top_r"] == 0.5
        ),
        "G3_end_to_end_graph_built": all(
            s["node_count"] > 0 and s["short_edge_count"] > 0
            for arm in arms.values()
            for s in arm["per_seed"]
        ),
        "G4_regression_r1_abstains_r3_commits": (
            arms["r1.0"]["avg_k2_mass"] < COMMIT_MASS
            and arms["r3.0"]["avg_k2_mass"] >= COMMIT_MASS
        ),
    }
    passed = all(checks.values())
    payload = {
        "experiment": "production_p4_blind",
        "qualification_claimed": passed,  # true iff all frozen gates pass
        "envelope": "simulated two-genome real-bacteria mixture, 100kbp window, Q40 substitution",
        "commit_mass": COMMIT_MASS,
        "genomes": [
            {"accession": g["accession"], "organism": g["organism"]}
            for g in contract["genomes"]
        ],
        "arms": arms,
        "checks": checks,
        "passed": passed,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
