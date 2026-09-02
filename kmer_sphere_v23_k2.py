"""V23 real two-genome material — genome-vs-copy attribution (G1).

Builds two synthetic contigs whose repeat appears exactly twice (sequence-level
multiplicity 2, so sphere flow recovers copy number 2 in BOTH):

- K1 (one genome, two copies): a tandem ``repeat + flank_X`` duplication — both
  copies share the SAME downstream flank literal;
- K2 (two genomes, one copy each): the two copies have DISTINCT downstream
  flanks.

Flow alone cannot tell them apart (copy number 2 in both); the flank-consistency
discriminator does.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from helixatlas_path.minimum_genome import attribut_by_flank_consistency
from helixatlas_path.occurrence_index import KMER
from helixatlas_path.sphere_flow import (
    genome_multiplicity,
    infer_segments,
    local_multiplicity,
    simulate_flow,
)

RESULT = Path("results/kmer_sphere_v23_k2.json")
SEEDS = list(range(8))


def _rand(n: int, rng) -> str:
    return "".join(rng.choice(list("ACGT"), n))


def _build_scenarios(seed: int = 7) -> dict:
    rng = np.random.default_rng(seed)
    repeat = _rand(150, rng)
    flank_x = _rand(20, rng)
    flank_y = _rand(20, rng)
    left, right, spacer = _rand(100, rng), _rand(100, rng), _rand(80, rng)

    k1 = left + repeat + flank_x + repeat + flank_x + right
    k2 = left + repeat + flank_x + spacer + repeat + flank_y + right
    return {
        "K1_one_genome_two_copies": {
            "contig": k1,
            "junctions": [250, 420],  # repeat -> flank_x boundaries (both flank_x)
            "true_K": 1,
        },
        "K2_two_genomes_one_copy": {
            "contig": k2,
            "junctions": [250, 500],  # repeat -> flank_x, repeat -> flank_y
            "true_K": 2,
        },
    }


def _copy_number(contig: str, depth: int = 20) -> dict:
    local_mu = local_multiplicity(contig, KMER)
    genome_mu = genome_multiplicity([contig], KMER)
    flows = [simulate_flow(contig, 0, len(contig), depth, seed) for seed in SEEDS]
    segs = infer_segments(contig, local_mu, genome_mu, flows, k=KMER)
    twos = [s for s in segs if s.local_multiplicity == 2]
    return {
        "multiplicity_2_segments": len(twos),
        "recovered_copy_number_2": bool(twos) and all(s.m_hat == 2 for s in twos),
    }


def run() -> dict:
    scenarios = _build_scenarios()
    rows = []
    for name, sc in scenarios.items():
        contig = sc["contig"]
        flow = _copy_number(contig)
        junction_literals = [contig[j - 10 : j + 10] for j in sc["junctions"]]
        k = attribut_by_flank_consistency(junction_literals)
        rows.append(
            {
                "scenario": name,
                "true_K": sc["true_K"],
                "flow_copy_number_2": flow["recovered_copy_number_2"],
                "junction_literals_identical": len(set(junction_literals)) == 1,
                "attributed_K": k,
                "correct": k == sc["true_K"],
            }
        )
    payload = {
        "experiment": "v23_real_two_genome_material",
        "qualification_claimed": False,
        "note": (
            "flow/copy number is 2 in both scenarios (ambiguous); the flank-"
            "consistency discriminator attributes K=1 (shared flank) vs K=2 "
            "(distinct flanks) correctly."
        ),
        "rows": rows,
        "passed": all(r["correct"] for r in rows)
        and all(r["flow_copy_number_2"] for r in rows),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    started = time.perf_counter()
    payload = run()
    print(f"elapsed {time.perf_counter() - started:.1f}s  passed={payload['passed']}")
    for r in payload["rows"]:
        print(
            f"{r['scenario']}  true_K={r['true_K']}  flow_copy2={r['flow_copy_number_2']} "
            f"junctions_identical={r['junction_literals_identical']}  attributed_K={r['attributed_K']}"
        )


if __name__ == "__main__":
    main()
