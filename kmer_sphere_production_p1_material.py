"""Production qualification — P1 material (frozen materialization + sanity).

Freezes and materializes the two-genome real mixture: two real genomes (full
species divergence), reads with a Phred-Q40 substitution error model, mixed at a
known abundance ratio r.  This is the INPUT for P2 (factor-graph overlay) and P3
(end-to-end attribution); P1 itself does no inference — it only materializes the
reads and reports a sanity check that the A-unique vs B-unique k-mer flow ratio
tracks r.

Prereg: docs/production-qualification-p1-material-preregistration.md
"""

from __future__ import annotations

import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

RESULT = Path("results/kmer_sphere_production_p1_material.json")
SOURCE_CONTRACT = Path("results/kmer_sphere_v21z2_natural_repeat_source_contract.json")

KMER = 20
READ_LENGTH = 100
INSERT = 210
WINDOW_BP = 100_000
DEPTH = 20
Q = 40
ERROR_RATE = 10.0 ** (-Q / 10.0)
ARMS = (1, 3)
SEEDS = 8
MATERIAL_SEED = 2026090600
GENOMES = {
    "A": "GCF_000022565.1",
    "B": "GCF_001687625.2",
}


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


def _unique_kmers(window: str, other_genome: str, n: int) -> list[str]:
    """k-mers unique in ``window`` (count 1) and absent from ``other_genome``."""
    local = Counter(window[i : i + KMER] for i in range(len(window) - KMER + 1))
    out: list[str] = []
    for i in range(READ_LENGTH - KMER, len(window) - READ_LENGTH + 1):
        kmer = window[i : i + KMER]
        if local[kmer] == 1 and kmer not in other_genome and kmer not in out:
            out.append(kmer)
        if len(out) >= n:
            break
    return out


def _materialize(win_a: str, win_b: str, a_kmers: list[str], b_kmers: list[str], r: float, seed: int) -> tuple[Counter, Counter]:
    rng = np.random.default_rng(seed)
    n_reads = int(DEPTH * (len(win_a) + len(win_b)) / READ_LENGTH)
    flow_a = Counter()
    flow_b = Counter()
    bases = "ACGT"
    for _ in range(n_reads):
        use_a = rng.random() < r / (r + 1.0)
        win = win_a if use_a else win_b
        s = int(rng.integers(0, len(win) - READ_LENGTH + 1))
        read = win[s : s + READ_LENGTH]
        # Phred-Q substitution errors (stream rng, per-base)
        for j, b in enumerate(read):
            if rng.random() < ERROR_RATE:
                read = read[:j] + rng.choice([c for c in bases if c != b]) + read[j + 1 :]
        for kmer in a_kmers:
            flow_a[kmer] += read.count(kmer)
        for kmer in b_kmers:
            flow_b[kmer] += read.count(kmer)
    return flow_a, flow_b


def run() -> dict:
    path_a = _fasta_path(GENOMES["A"])
    path_b = _fasta_path(GENOMES["B"])
    genome_a = _load(path_a)
    genome_b = _load(path_b)
    win_a = genome_a[:WINDOW_BP]
    win_b = genome_b[:WINDOW_BP]

    a_kmers = _unique_kmers(win_a, genome_b, 50)
    b_kmers = _unique_kmers(win_b, genome_a, 50)

    arms = {}
    for r in ARMS:
        ratios = []
        per_seed = []
        for i in range(SEEDS):
            seed = MATERIAL_SEED + 1000 * i
            fa, fb = _materialize(win_a, win_b, a_kmers, b_kmers, r, seed)
            ta = sum(fa.values())
            tb = sum(fb.values())
            ratio = ta / max(1, tb)
            ratios.append(ratio)
            per_seed.append({"seed": seed, "flow_a": ta, "flow_b": tb, "ratio": round(ratio, 4)})
        arms[f"r{r}"] = {
            "expected_ratio": r,
            "measured_ratio": round(float(np.mean(ratios)), 4),
            "per_seed": per_seed,
        }

    payload = {
        "experiment": "production_p1_material",
        "qualification_claimed": False,
        "genomes": {
            "A": {"accession": GENOMES["A"], "path": path_a, "sha256": hashlib.sha256(Path(path_a).read_bytes()).hexdigest()},
            "B": {"accession": GENOMES["B"], "path": path_b, "sha256": hashlib.sha256(Path(path_b).read_bytes()).hexdigest()},
        },
        "window_bp": WINDOW_BP,
        "read_length": READ_LENGTH,
        "insert": INSERT,
        "depth": DEPTH,
        "error_model": {"q": Q, "error_rate": ERROR_RATE, "type": "substitution_only"},
        "material_seed": MATERIAL_SEED,
        "a_unique_kmer_count": len(a_kmers),
        "b_unique_kmer_count": len(b_kmers),
        "arms": arms,
        "sanity": {
            f"r{r}_ratio_within_log2_0_5": bool(
                abs(np.log2(arms[f"r{r}"]["measured_ratio"]) - np.log2(r)) <= 0.5
            )
            for r in ARMS
        },
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
