"""Production F12 — paired long-edge bridging (corrects F11's boundary).

F11 concluded "short reads cannot do reference-free repeat resolution" too
strongly: its sphere was built single-end (add_walk only), discarding the
bridging long edges.  F12 uses the existing add_paired_link machinery to measure
the correct boundary: paired fragments bridge a repeat region up to ~insert
length, so a repeat <= insert is reference-free resolvable, and only > insert is
not.  Synthetic tandem repeat A + R + R + B, sweeping repeat length L.

Prereg: docs/production-f12-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from helixatlas_path.read_errors import apply_read_errors
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_production_f12_bridging.json")

KMER = 20
READ_LEN = 100
INSERT = 210
FLANK = 500
N_FRAGMENTS = 2000
SEED = 7
L_SWEEP = [50, 80, 100, 105, 110, 120, 150, 200, 300, 500]


def _rand_seq(n: int, seed: int) -> str:
    rng = np.random.default_rng(seed)
    return "".join(rng.choice(list("ACGT"), size=n))


def _kmer_set(seq: str, k: int = KMER) -> set[str]:
    return {seq[i : i + k] for i in range(len(seq) - k + 1)}


def _bridging_long_edges(L: int) -> int:
    A = _rand_seq(FLANK, SEED)
    R = _rand_seq(L, SEED + 1)
    B = _rand_seq(FLANK, SEED + 2)
    genome = A + R + R + B
    A_set = _kmer_set(A)
    B_set = _kmer_set(B)

    sphere = WeightedSphere(k=KMER)
    rng = np.random.default_rng(SEED + 3)
    max_start = len(genome) - INSERT
    for _ in range(N_FRAGMENTS):
        s = int(rng.integers(0, max_start + 1))
        r1 = genome[s : s + READ_LEN]
        r2f = genome[s + INSERT - READ_LEN : s + INSERT]
        r1 = apply_read_errors(r1, rng)
        r2f = apply_read_errors(r2f, rng)
        # short edges (single-end treatment, like F11)
        w1 = [r1[i : i + KMER] for i in range(len(r1) - KMER + 1)]
        w2 = [r2f[i : i + KMER] for i in range(len(r2f) - KMER + 1)]
        sphere.add_walk(w1)
        sphere.add_walk(w2)
        # long edge: bridge the two reads (the paired link F11 discarded)
        if w1 and w2:
            sphere.add_paired_link(w1[0], w2[-1])

    # count bridging long edges: left endpoint in unique-A, right endpoint in unique-B
    bridging = 0
    for left, rights in sphere.long.items():
        if left in A_set:
            bridging += sum(1 for r in rights if r in B_set)
    return bridging


def run() -> dict:
    sweep = {L: _bridging_long_edges(L) for L in L_SWEEP}
    payload = {
        "experiment": "production_f12_bridging",
        "qualification_claimed": False,
        "insert": INSERT,
        "read_length": READ_LEN,
        "n_fragments": N_FRAGMENTS,
        "bridging_long_edges_by_repeat_length": sweep,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
