"""Production F13 — ordered-walk copy number (revealed dev).

V23's flow method collapses a read to a k-mer SET, discarding read order and
going blind to tandem structure (the Methylomonas/Bartonella blind-qual failure).
F13 lands the owner-approved fix — copy number = walk re-visit count — on a
minimal carrier: a synthetic tandem repeat A+R+R+B vs a single-copy control
A+R+B.  flow_ratio gives the copy number (~2 vs ~1); the ordered read walk's
re-visit count flags the tandem junction, which the flow-bag cannot localize.

Prereg: docs/production-f13-gate-spec.md (frozen before this run).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from helixatlas_path.sphere_automaton import sequence_to_kmer_walk
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_production_f13_ordered_walk.json")

KMER = 20
FLANK = 500
R_LEN = 80
READ_LEN = 100
N_READS = 4000
SEED = 7


def _rand(n: int, seed: int) -> str:
    rng = np.random.default_rng(seed)
    return "".join(rng.choice(list("ACGT"), size=n))


def _measure(genome: str, r_start: int) -> dict:
    """flow_ratio (copy number) + ordered-walk re-visit counts for one genome."""
    sphere = WeightedSphere(k=KMER)
    rng = np.random.default_rng(SEED)
    revisits = []
    for _ in range(N_READS):
        s = int(rng.integers(0, len(genome) - READ_LEN + 1))
        read = genome[s : s + READ_LEN]
        walk = sequence_to_kmer_walk(read, KMER)
        sphere.add_walk(list(walk))
        revisits.append(len(walk) - len(set(walk)))

    a_ref = genome[FLANK // 2 : FLANK // 2 + KMER]  # interior-unique A k-mer
    r_query = genome[r_start + R_LEN // 2 : r_start + R_LEN // 2 + KMER]  # interior R k-mer
    flow = sphere.flow_ratio(r_query, a_ref)

    return {
        "flow_ratio": round(flow, 3),
        "reads_with_revisit": sum(1 for r in revisits if r > 0),
        "total_reads": len(revisits),
        "revisit_fraction": round(sum(1 for r in revisits if r > 0) / len(revisits), 4),
    }


def run() -> dict:
    A = _rand(FLANK, SEED)
    R = _rand(R_LEN, SEED + 1)
    B = _rand(FLANK, SEED + 2)

    tandem = A + R + R + B  # 2 copies
    single = A + R + B       # 1 copy (control)

    payload = {
        "experiment": "production_f13_ordered_walk",
        "qualification_claimed": False,
        "repeat_length": R_LEN,
        "read_length": READ_LEN,
        "n_reads": N_READS,
        "tandem_2_copies": _measure(tandem, FLANK),
        "single_1_copy_control": _measure(single, FLANK),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
