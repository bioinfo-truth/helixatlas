"""V23 weighted sphere — first-pass demonstration.

Builds the unified graph (short edges + weights from the genome walk, plus one
paired-link long edge) on a synthetic 150bp x 2 tandem repeat, and checks the
representation primitives: loop weight = copy number, long edge is a 110bp jump,
graph size is linear.  Path uniqueness (G4) is exercised in the unit test on a
small case.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_v23_weighted.json")


def run() -> dict:
    rng = np.random.default_rng(7)
    bases = "ACGT"

    def rand(n: int) -> str:
        return "".join(rng.choice(list(bases), n))

    x = rand(150)
    genome = rand(100) + x + x + rand(100)

    g = WeightedSphere(k=20)
    g.add_walk([genome[i : i + 20] for i in range(len(genome) - 19)])

    x_kmer = x[50:70]
    copy_number = g.loop_weight(x_kmer)

    # a paired-link long edge (110bp jump): flank1 -> first copy
    r1_kmer = genome[40:60]
    r2_kmer = genome[150:170]
    g.add_paired_link(r1_kmer, r2_kmer)

    graph_size = g.node_count() + g.short_edge_count() + g.long_edge_count()
    checks = {
        "G1_graph_built": (
            g.node_count() > 0 and g.short_edge_count() > 0 and g.long_edge_count() == 1
        ),
        "G3_loop_weight_is_copy_number": copy_number == 2,
        "G6_linear_size": graph_size <= 4 * len(genome),
    }
    payload = {
        "experiment": "v23_weighted_sphere",
        "qualification_claimed": False,
        "genome_length": len(genome),
        "node_count": g.node_count(),
        "short_edge_count": g.short_edge_count(),
        "long_edge_count": g.long_edge_count(),
        "loop_weight": copy_number,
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
