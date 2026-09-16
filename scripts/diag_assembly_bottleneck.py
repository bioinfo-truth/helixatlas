"""Diagnose where int_unitigs spends its time (F29: 5.9h at 1M real reads).

Runs an INSTRUMENTED copy of int_unitigs (same logic, per-phase timers) on a
reservoir sample of the real metagenome, reporting the phase breakdown so we
optimize the true bottleneck instead of guessing.
"""
from __future__ import annotations

import gzip
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_path.reference_sphere import decode_kmer

REPO = Path(__file__).resolve().parents[1]
META_R1 = REPO / "data/ncbi/production_f3_metagenome/meta_R1.fastq.gz"

K = 25
READS = 300_000
MIN_SUPPORT = 2
MIN_LEN = 500
SEED = 7

_BASE = {"A": 0, "C": 1, "G": 2, "T": 3}


def _reservoir(path: Path, k: int) -> list[str]:
    rng = np.random.default_rng(SEED)
    res: list[str] = []
    i = 0
    with gzip.open(path, "rt") as f:
        it = iter(f)
        try:
            for _h in it:
                seq = next(it).strip()
                next(it)
                next(it)
                if i < k:
                    res.append(seq)
                else:
                    j = int(rng.integers(0, i + 1))
                    if j < k:
                        res[j] = seq
                i += 1
        except (EOFError, StopIteration):
            pass
    return res


def _add_sequence(seq: str, k: int, succ: dict, weight: Counter) -> None:
    mask = (1 << (2 * k)) - 1
    enc = 0
    valid = 0
    prev = None
    for b in seq:
        c = _BASE.get(b)
        if c is None:
            enc = 0
            valid = 0
            prev = None
            continue
        enc = ((enc << 2) | c) & mask
        valid = min(valid + 1, k)
        if valid == k:
            if prev is not None:
                succ[prev].add(enc)
            prev = enc
            weight[enc] += 1


def timed_unitigs(reads: list[str], k: int, min_support: int, min_len: int) -> dict:
    t0 = time.time()
    succ: dict[int, set[int]] = defaultdict(set)
    weight: Counter[int] = Counter()
    for read in reads:
        _add_sequence(read, k, succ, weight)
        _add_sequence(reverse_complement(read), k, succ, weight)
    t_build = time.time() - t0

    t0 = time.time()
    nodes = {x for x, w in weight.items() if w >= min_support}
    t_nodes = time.time() - t0

    t0 = time.time()
    pred: dict[int, set[int]] = {x: set() for x in nodes}
    for x in nodes:
        for y in succ[x]:
            if y in nodes:
                pred[y].add(x)
    indeg = {x: len(pred[x]) for x in nodes}
    outdeg = {x: len([y for y in succ[x] if y in nodes]) for x in nodes}
    t_degrees = time.time() - t0

    def internal(x: int) -> bool:
        return indeg[x] == 1 and outdeg[x] == 1

    t0 = time.time()
    visited: set[tuple[int, int]] = set()
    seqs: list[str] = []
    for u in nodes:
        if internal(u):
            continue
        for v in sorted(succ[u]):
            if v not in nodes or (u, v) in visited:
                continue
            path = [u, v]
            visited.add((u, v))
            cur = v
            while internal(cur):
                nxt = next(iter(y for y in succ[cur] if y in nodes))
                path.append(nxt)
                visited.add((cur, nxt))
                cur = nxt
            seq = decode_kmer(path[0], k) + "".join(decode_kmer(x, k)[-1] for x in path[1:])
            if len(seq) >= min_len:
                seqs.append(seq)
    t_traverse = time.time() - t0

    return {
        "n_reads": len(reads),
        "raw_kmers": sum(len(s) for s in succ.values()),
        "distinct_kmers": len(weight),
        "nodes_surviving": len(nodes),
        "n_unitigs": len(seqs),
        "build_s": round(t_build, 1),
        "node_filter_s": round(t_nodes, 1),
        "degrees_s": round(t_degrees, 1),
        "traverse_s": round(t_traverse, 1),
    }


def main() -> None:
    t0 = time.time()
    reads = _reservoir(META_R1, READS)
    t_reservoir = time.time() - t0
    stats = timed_unitigs(reads, K, MIN_SUPPORT, MIN_LEN)
    stats["reservoir_s"] = round(t_reservoir, 1)
    stats["total_s"] = round(t_reservoir + stats["build_s"] + stats["node_filter_s"] + stats["degrees_s"] + stats["traverse_s"], 1)
    print(stats)


if __name__ == "__main__":
    main()
