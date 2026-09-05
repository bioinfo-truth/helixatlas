"""V23 weighted sphere — lazy occurrence-lift (disambiguation demo).

Builds the collapsed weighted sphere from simulated reads over

    flank1(150) + X(150) + X(150) + flank2(150)

then demonstrates the lazy occurrence-lift (§5 / decision #3): the collapsed
graph keeps each X k-mer as ONE node (a cycle), and placement of a read that
lands on that cycle is resolved *locally and transiently* by propagating a
unique flank anchor's coordinate through the paired-link insert offset (long
edge).  A repeat read with no uniquely-anchored partner abstains (ambiguous);
nothing is stored back on the graph (the global occurrence graph is never
materialized).

``qualification_claimed`` is ``False`` — revealed development.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from helixatlas_path.lazy_lift import LazyOccurrenceLift, detect_cycle
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_v23_weighted_lazy_lift.json")

KMER = 20
READ_LENGTH = 100
INSERT = 210  # R2 starts +110 after R1
FLANK_LEN = 150
REPEAT_LEN = 150
COPIES = 2
TRUE_COPY = COPIES
LEFT_BOUNDARY = FLANK_LEN
RIGHT_BOUNDARY = FLANK_LEN + REPEAT_LEN * COPIES


def _build_genome(seed: int = 7) -> tuple[str, str]:
    rng = np.random.default_rng(seed)
    bases = "ACGT"

    def rand(n: int) -> str:
        return "".join(rng.choice(list(bases), n))

    x = rand(REPEAT_LEN)
    return rand(FLANK_LEN) + x * COPIES + rand(FLANK_LEN), x


def _simulate(genome: str, rng, depth: int) -> WeightedSphere:
    g = WeightedSphere(k=KMER)
    for _ in range(max(1, depth * len(genome) // READ_LENGTH)):
        s = int(rng.integers(0, len(genome) - READ_LENGTH + 1))
        read = genome[s : s + READ_LENGTH]
        g.add_walk([read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)])
    for _ in range(max(0, depth * len(genome) // INSERT)):
        s = int(rng.integers(0, len(genome) - INSERT + 1))
        g.add_paired_link(genome[s : s + KMER], genome[s + 110 : s + 110 + KMER])
    return g


def _flow_ratio(graph: WeightedSphere, repeat, reference) -> float:
    ref = float(np.mean([graph.weight[k] for k in reference]))
    rep = float(np.mean([graph.weight[k] for k in repeat]))
    return rep / ref if ref else float("nan")


def run() -> dict:
    genome, x = _build_genome(7)
    g = _simulate(genome, np.random.default_rng(42), 32)

    # reference = interior unique flank1 k-mers; repeat = all X k-mers
    reference = {genome[i : i + KMER] for i in range(READ_LENGTH - KMER, FLANK_LEN - KMER + 1)}
    repeat = {x[i : i + KMER] for i in range(REPEAT_LEN - KMER + 1)}
    ratio = _flow_ratio(g, repeat, reference)
    copy_number = int(round(ratio))

    # detect the cycle from the graph alone (flow ratio to a unique reference)
    ref_kmer = genome[80:100]
    detected = detect_cycle(g.weight, ref_kmer, threshold=1.5)
    # the detected cycle must match the true repeat k-mers that are covered
    detected_on_repeat = detected & repeat

    cycle_offset = {x[i : i + KMER]: i for i in range(REPEAT_LEN - KMER + 1)}
    left_anchor_pos = {genome[i : i + KMER]: i for i in range(FLANK_LEN - KMER)}
    right_anchor_pos = {
        genome[RIGHT_BOUNDARY + i : RIGHT_BOUNDARY + i + KMER]: RIGHT_BOUNDARY + i
        for i in range(FLANK_LEN - KMER)
    }
    lift = LazyOccurrenceLift(
        cycle_offset=cycle_offset,
        copy_starts=[LEFT_BOUNDARY + c * REPEAT_LEN for c in range(copy_number)],
        repeat_length=REPEAT_LEN,
        left_anchor_pos=left_anchor_pos,
        right_anchor_pos=right_anchor_pos,
    )

    # ground-truth placements, recovered by anchor + insert propagation:
    # 1) R1 in X2 (occurrence 1), R2 in flank2 -> backward propagation (+110).
    x2_kmer = x[40:60]
    flank2_kmer = genome[RIGHT_BOUNDARY : RIGHT_BOUNDARY + KMER]
    back = lift.place(x2_kmer, flank2_kmer, partner_offset=+110)
    # 2) R1 in flank1, R2 in X1 (occurrence 0) -> forward propagation (-110).
    x1_kmer = x[0:20]
    flank1_kmer = genome[40:60]
    forward = lift.place(x1_kmer, flank1_kmer, partner_offset=-110)
    # 3) lone repeat read -> ambiguous, abstain.
    lone = lift.place(x[50:70])
    # 4) unique flank read -> flank, resolved.
    flank = lift.place(flank1_kmer)

    checks = {
        "G1_cycle_detected": len(detected_on_repeat) > 0,
        "G2_copy_number_from_flow": copy_number == TRUE_COPY,
        "G3_backward_anchor_places_last_copy": (
            back.resolved and back.kind == "repeat" and back.occurrence == COPIES - 1
        ),
        "G4_forward_anchor_places_first_copy": (
            forward.resolved and forward.kind == "repeat" and forward.occurrence == 0
        ),
        "G5_lone_repeat_read_abstains": (
            not lone.resolved and lone.kind == "repeat" and lone.occurrence is None
        ),
        "G6_unique_flank_read_resolved": (
            flank.resolved and flank.kind == "flank" and flank.occurrence is None
        ),
    }
    from dataclasses import asdict

    payload = {
        "experiment": "v23_weighted_sphere_lazy_lift",
        "qualification_claimed": False,
        "genome_length": len(genome),
        "repeat_length": REPEAT_LEN,
        "copy_number": copy_number,
        "flow_ratio": ratio,
        "detected_cycle_kmer_count": len(detected),
        "detected_on_repeat_count": len(detected_on_repeat),
        "backward_placement": asdict(back),
        "forward_placement": asdict(forward),
        "lone_placement": asdict(lone),
        "flank_placement": asdict(flank),
        # transient: the collapsed graph carries no occurrence state after lifting
        "graph_unchanged": {
            "node_count": g.node_count(),
            "short_edge_count": g.short_edge_count(),
            "long_edge_count": g.long_edge_count(),
        },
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
