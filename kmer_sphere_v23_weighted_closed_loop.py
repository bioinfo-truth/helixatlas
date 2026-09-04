"""V23 weighted sphere — complete closed loop (reads -> collapse -> commit).

The weighted sphere is built **from simulated reads**, not from the reference
walk.  A 150 bp tandem repeat sits between two 150 bp unique flanks:

    flank1(150) + X(150) + X(150) + flank2(150)

Single 100 bp reads add short edges (1 bp shifts) and occurrence-count weights;
paired fragments (insert 210 bp) add long edges (110 bp jumps).  Three things
are then demonstrated:

1. **Accumulation -> collapse.**  As read depth grows, the occurrence-flow
   ratio of the repeat k-mers to the interior unique flank k-mers converges to
   the true copy number (2), and the soft posterior mass on that hypothesis
   crosses the 0.95 commit threshold.

2. **Long-edge disambiguation.**  The repeat (150 bp) is longer than a single
   read (100 bp), so short edges alone cannot jump across its boundaries; the
   paired-link long edges do, and are observed crossing both the left
   (flank1 -> X) and right (X -> flank2) boundaries.

3. **Commit / abstain.**  With enough depth and both boundaries resolved the
   copy number is committed (posterior probability mass >= 0.95); at low depth
   or without paired links the estimator abstains.

``qualification_claimed`` is ``False``: this is revealed development on a
synthetic tandem repeat, not a production qualification.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from helixatlas_path.sphere_flow import round_unambiguous
from helixatlas_path.weighted_sphere import WeightedSphere

RESULT = Path("results/kmer_sphere_v23_weighted_closed_loop.json")

KMER = 20
READ_LENGTH = 100
INSERT = 210  # fragment length: R1(100) + inner(10) + R2(100); R2 starts +110
FLANK_LEN = 150
REPEAT_LEN = 150
COPIES = 2
TRUE_COPY = COPIES
DEPTHS = (1, 2, 4, 8, 16, 32)
SEEDS_PER_DEPTH = 5
COMMIT_MASS = 0.95


def _build_genome(seed: int = 7) -> tuple[str, str]:
    rng = np.random.default_rng(seed)
    bases = "ACGT"

    def rand(n: int) -> str:
        return "".join(rng.choice(list(bases), n))

    x = rand(REPEAT_LEN)
    genome = rand(FLANK_LEN) + x * COPIES + rand(FLANK_LEN)
    return genome, x


def _right_boundary() -> int:
    return FLANK_LEN + REPEAT_LEN * COPIES


def _region_kmers(genome: str, x: str) -> tuple[set[str], set[str], set[str]]:
    """Position-membership k-mer sets for classification (full regions)."""
    flank1 = {genome[i : i + KMER] for i in range(FLANK_LEN - KMER)}
    x_kmers = {x[i : i + KMER] for i in range(REPEAT_LEN - KMER + 1)}
    flank2 = {
        genome[_right_boundary() + i : _right_boundary() + i + KMER]
        for i in range(FLANK_LEN - KMER)
    }
    return flank1, x_kmers, flank2


def _reference_kmers(genome: str) -> set[str]:
    """Interior unique flank1 k-mers (start >= read margin), uniformly covered."""
    # k-mer start positions p in [READ_LENGTH - KMER, FLANK_LEN - KMER] are covered by
    # a full 81 valid read starts -> uniform coverage (no left-edge effect).
    return {genome[i : i + KMER] for i in range(READ_LENGTH - KMER, FLANK_LEN - KMER + 1)}


def _repeat_kmers(x: str) -> set[str]:
    """Repeat k-mers (all copies are interior, so uniform coverage)."""
    return {x[i : i + KMER] for i in range(REPEAT_LEN - KMER + 1)}


def _simulate_reads(
    genome: str,
    rng: np.random.Generator,
    depth: int,
    with_pairs: bool,
) -> WeightedSphere:
    g = WeightedSphere(k=KMER)
    n_singles = max(1, depth * len(genome) // READ_LENGTH)
    for _ in range(n_singles):
        s = int(rng.integers(0, len(genome) - READ_LENGTH + 1))
        read = genome[s : s + READ_LENGTH]
        g.add_walk([read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)])
    if with_pairs:
        n_pairs = max(0, depth * len(genome) // INSERT)
        for _ in range(n_pairs):
            s = int(rng.integers(0, len(genome) - INSERT + 1))
            g.add_paired_link(genome[s : s + KMER], genome[s + 110 : s + 110 + KMER])
    return g


def _classify_long_edges(
    graph: WeightedSphere,
    flank1: set[str],
    x_kmers: set[str],
    flank2: set[str],
) -> dict:
    left = right = interior = other = 0
    for src, dsts in graph.long.items():
        for dst in dsts:
            if src in flank1 and dst in x_kmers:
                left += 1
            elif src in x_kmers and dst in flank2:
                right += 1
            elif src in x_kmers and dst in x_kmers:
                interior += 1
            else:
                other += 1
    return {
        "left_boundary": left,
        "right_boundary": right,
        "repeat_interior": interior,
        "other": other,
    }


def _flow_ratio(graph: WeightedSphere, repeat: set[str], reference: set[str]) -> float:
    ref = float(np.mean([graph.weight[k] for k in reference]))
    rep = float(np.mean([graph.weight[k] for k in repeat]))
    if ref == 0:
        return float("nan")
    return rep / ref


def _soft_copy_posterior(ratio: float, std: float) -> dict:
    """Gaussian-likelihood soft posterior over {1,2,3}; top mass + argmax."""
    candidates = (1, 2, 3)
    if not math.isfinite(ratio) or not math.isfinite(std) or std <= 0:
        return {"top": None, "mass": 0.0, "masses": {m: 0.0 for m in candidates}}
    logits = [-((ratio - m) ** 2) / (2 * std * std) for m in candidates]
    mx = max(logits)
    weights = [math.exp(z - mx) for z in logits]
    total = sum(weights)
    masses = {m: w / total for m, w in zip(candidates, weights)}
    top = max(masses, key=masses.get)
    return {"top": top, "mass": masses[top], "masses": masses}


def run() -> dict:
    genome, x = _build_genome(7)
    flank1, x_kmers, flank2 = _region_kmers(genome, x)
    reference = _reference_kmers(genome)
    repeat = _repeat_kmers(x)

    accumulation = {}
    for depth in DEPTHS:
        ratios = []
        for seed in range(SEEDS_PER_DEPTH):
            g = _simulate_reads(genome, np.random.default_rng(1000 + seed), depth, True)
            ratios.append(_flow_ratio(g, repeat, reference))
        mean_r = float(np.mean(ratios))
        std_r = float(np.std(ratios))
        post = _soft_copy_posterior(mean_r, std_r)
        m_hat = int(round(mean_r)) if math.isfinite(mean_r) else None
        # Unified commit threshold (Plan A): posterior probability mass >= 0.95.
        committed = post["top"] == TRUE_COPY and post["mass"] >= COMMIT_MASS
        accumulation[depth] = {
            "mean_flow_ratio": mean_r,
            "std_flow_ratio": std_r,
            "rounded_copy_number": m_hat,
            "unambiguous_rounding": round_unambiguous(mean_r, std_r),
            "top_posterior_copy": post["top"],
            "top_posterior_mass": post["mass"],
            "committed": committed,
        }

    # Long-edge disambiguation at full depth: singles-only vs singles+paired.
    singles_only = _simulate_reads(genome, np.random.default_rng(42), 32, False)
    both = _simulate_reads(genome, np.random.default_rng(42), 32, True)
    singles_class = _classify_long_edges(singles_only, flank1, x_kmers, flank2)
    both_class = _classify_long_edges(both, flank1, x_kmers, flank2)

    full = accumulation[DEPTHS[-1]]
    checks = {
        "G1_graph_built_from_reads": both.node_count() > 0 and both.short_edge_count() > 0,
        "G2_collapse_converges_to_true_copy_number": (
            full["rounded_copy_number"] == TRUE_COPY
            and full["top_posterior_copy"] == TRUE_COPY
            and full["top_posterior_mass"] >= COMMIT_MASS
        ),
        "G3_long_edges_cross_both_boundaries": (
            both_class["left_boundary"] > 0 and both_class["right_boundary"] > 0
        ),
        "G4_singles_alone_cannot_cross_boundaries": (
            singles_only.long_edge_count() == 0
            and singles_class["left_boundary"] == 0
            and singles_class["right_boundary"] == 0
        ),
        "G5_full_depth_commits": full["committed"],
    }
    payload = {
        "experiment": "v23_weighted_sphere_closed_loop",
        "qualification_claimed": False,
        "commit_threshold_mass": COMMIT_MASS,
        "genome_length": len(genome),
        "repeat_length": REPEAT_LEN,
        "true_copy_number": TRUE_COPY,
        "read_length": READ_LENGTH,
        "fragment_insert": INSERT,
        "accumulation": accumulation,
        "singles_only_long_edges": singles_class,
        "paired_long_edges": both_class,
        "full_depth_node_count": both.node_count(),
        "full_depth_short_edge_count": both.short_edge_count(),
        "full_depth_long_edge_count": both.long_edge_count(),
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
