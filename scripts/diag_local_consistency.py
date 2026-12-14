"""F31 Step 0 diagnostic: is local count-consistency separable (error vs true k-mers)?

Builds the SAME graph as ``int_unitigs`` (k=25, forward + reverse-complement),
runs the F30-optimized single-pass degrees/materialization while ALSO recording
each surviving node's max-neighbor weight (over both successors and predecessors),
runs the unitig traversal marking nodes that land in a >=500 bp unitig, then
sweeps beta over the local-consistency rule::

    keep(x) = weight[x] >= min_support AND weight[x] >= beta * max_neighbor_weight(x)

and reports the node-reduction (time lever) vs nodes-in-long-unitigs dropped
(sensitivity) tradeoff. This is a diagnostic, not a production experiment:
``qualification_claimed`` is not in scope.

Usage::

    python scripts/diag_local_consistency.py [N_READS]

Defaults to 300k reads (post-F30 ~11 min). Pass a small N for a smoke test.
"""
from __future__ import annotations

import gzip
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from helixatlas_path.int_debruijn import _add_sequence
from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_path.reference_sphere import decode_kmer

REPO = Path(__file__).resolve().parents[1]
META_R1 = REPO / "data/ncbi/production_f3_metagenome/meta_R1.fastq.gz"
RESULT = REPO / "results/kmer_sphere_production_f31_diagnostic.json"

K = 25
MIN_SUPPORT = 2
MIN_LEN = 500
SEED = 7
BETAS = [0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.4, 0.6, 0.8, 1.0]


def _reservoir(path: Path, n: int, seed: int) -> list[str]:
    rng = np.random.default_rng(seed)
    res: list[str] = []
    i = 0
    with gzip.open(path, "rt") as f:
        it = iter(f)
        try:
            for _h in it:
                seq = next(it).strip()
                next(it)
                next(it)
                if i < n:
                    res.append(seq)
                else:
                    j = int(rng.integers(0, i + 1))
                    if j < n:
                        res[j] = seq
                i += 1
        except (EOFError, StopIteration):
            pass
    return res


def main() -> None:
    n_reads = int(sys.argv[1]) if len(sys.argv) > 1 else 300_000

    t0 = time.time()
    reads = _reservoir(META_R1, n_reads, SEED)
    succ: dict[int, set[int]] = defaultdict(set)
    weight: Counter[int] = Counter()
    for read in reads:
        _add_sequence(read, K, succ, weight)
        _add_sequence(reverse_complement(read), K, succ, weight)
    t_build = time.time() - t0

    nodes = {x for x, w in weight.items() if w >= MIN_SUPPORT}

    # Single pass: materialize filtered successors, degrees, and per-node
    # max-neighbor weight (over BOTH directions). max_neigh_w[y] = max weight
    # among y's surviving predecessors/successors.
    succ_in: dict[int, list[int]] = {x: [] for x in nodes}
    indeg: Counter[int] = Counter()
    outdeg: Counter[int] = Counter()
    max_neigh_w: dict[int, int] = defaultdict(int)
    t0 = time.time()
    for x in nodes:
        sx = succ_in[x]
        wx = weight[x]
        for y in succ[x]:
            if y in nodes:
                sx.append(y)
                indeg[y] += 1
                outdeg[x] += 1
                wy = weight[y]
                if wy > max_neigh_w[x]:
                    max_neigh_w[x] = wy
                if wx > max_neigh_w[y]:
                    max_neigh_w[y] = wx
    t_degrees = time.time() - t0

    def internal(x: int) -> bool:
        return indeg[x] == 1 and outdeg[x] == 1

    # Traversal, marking nodes that land in a >= MIN_LEN unitig.
    in_long: set[int] = set()
    visited: set[tuple[int, int]] = set()
    n_long = 0
    t0 = time.time()
    for u in nodes:
        if internal(u):
            continue
        for v in sorted(succ_in[u]):
            if (u, v) in visited:
                continue
            path = [u, v]
            visited.add((u, v))
            cur = v
            while internal(cur):
                nxt = succ_in[cur][0]
                path.append(nxt)
                visited.add((cur, nxt))
                cur = nxt
            seq = decode_kmer(path[0], K) + "".join(decode_kmer(x, K)[-1] for x in path[1:])
            if len(seq) >= MIN_LEN:
                n_long += 1
                in_long.update(path)
    t_traverse = time.time() - t0

    sweep = []
    for beta in BETAS:
        kept = 0
        kept_in_long = 0
        dropped_in_long = 0
        for x in nodes:
            mn = max_neigh_w[x]
            # No surviving neighbor: isolated; keep (it is <500bp, so it never
            # enters in_long and does not affect the output).
            ok = mn == 0 or weight[x] >= beta * mn
            if ok:
                kept += 1
                if x in in_long:
                    kept_in_long += 1
            elif x in in_long:
                dropped_in_long += 1
        sweep.append({
            "beta": beta,
            "nodes_kept": kept,
            "nodes_kept_frac": round(kept / len(nodes), 4) if nodes else 0.0,
            "nodes_in_long_kept": kept_in_long,
            "nodes_in_long_dropped": dropped_in_long,
        })

    payload = {
        "experiment": "production_f31_diagnostic",
        "reads_sampled": n_reads,
        "distinct_kmers": len(weight),
        "nodes_surviving": len(nodes),
        "nodes_in_long_unitig": len(in_long),
        "n_unitigs_ge_500": n_long,
        "build_s": round(t_build, 1),
        "degrees_s": round(t_degrees, 1),
        "traverse_s": round(t_traverse, 1),
        "beta_sweep": sweep,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
