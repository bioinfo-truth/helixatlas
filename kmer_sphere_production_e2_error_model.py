"""Production E2 — indel + variable-Phred error model (revealed dev).

Re-runs the P4 abundance discriminator on the P4 heldout genomes under the more
realistic E2 error model, to confirm the read-count factor graph still commits /
abstains correctly (robustness).

Prereg: docs/production-e2-error-model-preregistration.md
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_path.factor_graph import abundance_factor_graph, decide, decide_K2
from helixatlas_path.read_errors import apply_read_errors
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_production_e2_error_model.json")
SOURCE_CONTRACT = Path("results/kmer_sphere_production_p4_source_contract.json")

KMER = 20
READ_LENGTH = 100
WINDOW_BP = 100_000
DEPTH = 20
ARMS = (1.0, 2.0, 0.5, 3.0)
SEEDS = 8
MATERIAL_SEED = 2026091100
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


def _materialize(win_a, win_b, a_set, b_set, r, seed):
    rng = np.random.default_rng(seed)
    n_reads = int(DEPTH * (len(win_a) + len(win_b)) / READ_LENGTH)
    g = WeightedSphere(k=KMER)
    n_A_reads = 0
    n_B_reads = 0
    for _ in range(n_reads):
        use_a = rng.random() < r / (r + 1.0)
        win = win_a if use_a else win_b
        s = int(rng.integers(0, len(win) - READ_LENGTH + 1))
        read = apply_read_errors(win[s : s + READ_LENGTH], rng)
        kmers = [read[i : i + KMER] for i in range(len(read) - KMER + 1)]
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
        "G3_r1_abstains": arms["r1.0"]["avg_k2_mass"] < COMMIT_MASS,
        "G4_r3_commits": arms["r3.0"]["avg_k2_mass"] >= COMMIT_MASS,
    }
    payload = {
        "experiment": "production_e2_error_model",
        "qualification_claimed": False,
        "error_model": "position-dependent Phred (Q40 -> Q30 tail) + indel 1e-5",
        "commit_mass": COMMIT_MASS,
        "genomes": [
            {"accession": g["accession"], "organism": g["organism"]}
            for g in contract["genomes"]
        ],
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
