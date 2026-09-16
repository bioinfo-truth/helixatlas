"""Memory-efficient int-keyed de Bruijn unitig extraction.

``WeightedSphere.unitigs`` is string-keyed: each 20-mer is a fresh Python string,
hashed twice (in ``short`` and ``weight``), which is ~10x slower and ~3x larger
than 2-bit-packed ints.  This module extracts unitigs (maximal non-branching
paths) over int-keyed edges, reusing ``reference_sphere.encode_kmer`` /
``decode_kmer`` and a rolling 2-bit encode.  It is the scalable variant of
``WeightedSphere.unitigs`` for whole-metagenome reads.
"""

from __future__ import annotations

from collections import Counter, defaultdict

from .occurrence_index import reverse_complement
from .reference_sphere import decode_kmer

_BASE = {"A": 0, "C": 1, "G": 2, "T": 3}


def _add_sequence(seq: str, k: int, succ: dict, weight: Counter) -> None:
    """Rolling 2-bit encode of ``seq`` into int-keyed ``succ``/``weight``."""
    mask = (1 << (2 * k)) - 1
    enc = 0
    valid = 0
    prev: int | None = None
    for b in seq:
        c = _BASE.get(b)
        if c is None:  # ambiguous base: reset the window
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


def dedup_unitigs(seqs: list[str]) -> list[str]:
    """Deduplicate forward / reverse-complement unitig pairs (keep canonical).

    ``int_unitigs`` emits each locus twice (a forward unitig and its reverse
    complement).  This keeps one representative per locus via
    ``min(seq, reverse_complement(seq))``, so downstream counts are unique loci.
    """
    seen: set[str] = set()
    out: list[str] = []
    for s in seqs:
        rc = reverse_complement(s)
        canon = s if s <= rc else rc
        if canon not in seen:
            seen.add(canon)
            out.append(canon)
    return out


def int_unitigs(
    reads: list[str], k: int = 20, min_support: int = 2, min_len: int = 0,
) -> list[str]:
    """Int-keyed unitigs (maximal non-branching paths), decoded to sequences.

    Strand-aware: each read is added forward and reverse-complemented (so each
    locus appears as a forward unitig and its reverse complement).  Reuses the
    exact unitig definition of ``WeightedSphere.unitigs`` but with 2-bit packed
    int keys.  Sequences shorter than ``min_len`` are dropped.
    """
    succ: dict[int, set[int]] = defaultdict(set)
    weight: Counter[int] = Counter()
    for read in reads:
        _add_sequence(read, k, succ, weight)
        _add_sequence(reverse_complement(read), k, succ, weight)

    nodes = {x for x, w in weight.items() if w >= min_support}

    # Single pass over the surviving edges: materialize the FILTERED successor
    # lists (for the traversal) and the in/out DEGREE COUNTS.  The predecessor
    # SETS are never used downstream (only their sizes are), so do not build
    # them — the old `pred` set-of-sets + `outdeg` list-comprehension allocated
    # ~18M sets and ~18M lists and scanned edges twice (F29 diagnostic: 76% of
    # wall time).  Counter increments are O(edges), no per-node set/list churn.
    succ_in: dict[int, list[int]] = {x: [] for x in nodes}
    indeg: Counter[int] = Counter()
    outdeg: Counter[int] = Counter()
    for x in nodes:
        sx = succ_in[x]
        for y in succ[x]:
            if y in nodes:
                sx.append(y)
                indeg[y] += 1
                outdeg[x] += 1

    def internal(x: int) -> bool:
        return indeg[x] == 1 and outdeg[x] == 1

    visited: set[tuple[int, int]] = set()
    seqs: list[str] = []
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
                nxt = succ_in[cur][0]  # outdeg == 1 => exactly one successor
                path.append(nxt)
                visited.add((cur, nxt))
                cur = nxt
            seq = decode_kmer(path[0], k) + "".join(decode_kmer(x, k)[-1] for x in path[1:])
            if len(seq) >= min_len:
                seqs.append(seq)
    return seqs
