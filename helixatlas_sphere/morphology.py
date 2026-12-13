"""E1 observed graph. Only synchronized anonymous PE150 enters this module."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import re
import resource
import signal
import time

import numpy as np
from numba import njit
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from .fastq import iter_pairs
from .flow import _oriented_codes

K = 31
WIDTH = 150 - K + 1
MAX_PAIRS = 110276
MASK = np.uint64((1 << (2 * K)) - 1)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def histogram(values):
    keys, counts = np.unique(values, return_counts=True)
    return dict(zip(keys.tolist(), counts.tolist()))


def unpack(code):
    return "".join("ACGT"[(int(code) >> shift) & 3] for shift in range(60, -1, -2))


def load_pairs(left, right, limit):
    if not 1 <= limit <= MAX_PAIRS:
        raise ValueError("invalid pair budget")
    names = {}
    walks = np.empty((limit, 2, WIDTH), dtype=np.uint64)
    for i, name, first, second in iter_pairs(left, right):
        if i >= limit:
            raise ValueError("pair budget exceeded")
        if name in names or not re.fullmatch(r"m[0-9a-f]{16}", name):
            raise ValueError("duplicate or non-anonymous identifier")
        names[name] = i
        for mate, record in enumerate((first, second)):
            if (record.header != f"@{name}/{mate+1}" or record.plus != "+"
                    or record.quality != "I" * 150 or set(record.sequence) - set("ACGT")):
                raise ValueError(f"invalid exact PE150 record at pair {i+1}")
            walks[i, mate] = _oriented_codes(np.frombuffer(record.sequence.encode(), np.uint8), K)
    if not names:
        raise ValueError("empty input")
    return np.array(list(names), dtype="S17"), walks[:len(names)]


def counts(walks):
    """One row per pair. Only repeated occurrences within that row lose a vote."""
    rows = np.sort(walks.reshape(len(walks), -1))
    repeats = rows[:, 1:][rows[:, 1:] == rows[:, :-1]]
    rows.ravel().sort()
    codes, frequency = np.unique(rows, return_counts=True)
    votes = frequency.copy()
    np.subtract.at(votes, np.searchsorted(codes, repeats), 1)
    return codes, frequency, votes


@njit
def chains(src, dst, incoming, outgoing):
    # Join u -> v iff u has one successor and v has one predecessor.
    n = len(incoming)
    successor = np.full(n, -1, np.int32)
    start = np.ones(n, np.bool_)
    for i in range(len(src)):
        u, v = src[i], dst[i]
        if outgoing[u] == incoming[v] == 1:
            successor[u] = v
            start[v] = False
    path = np.full(n, -1, np.int32)
    offset = np.empty(n, np.int32)
    order = np.empty(n, np.int32)
    p = pos = 0
    for phase in range(2):  # remaining pure cycles start at their smallest code
        for u in range(n):
            if path[u] >= 0 or (phase == 0 and not start[u]):
                continue
            v = u
            first = pos
            while v >= 0 and path[v] < 0:
                order[pos] = v
                path[v] = p
                offset[v] = pos - first
                pos += 1
                v = successor[v]
            p += 1
    return path, offset, order


def topology(nodes, edges, support, node_support, out):
    src = np.searchsorted(nodes, edges >> 2).astype(np.int32)
    dst = np.searchsorted(nodes, edges & MASK).astype(np.int32)
    n = len(nodes)
    incoming, outgoing = (np.bincount(x, minlength=n) for x in (dst, src))
    graph = csr_matrix((np.ones(len(src), np.int8), (src, dst)), shape=(n, n))
    components, weak = connected_components(graph, connection="weak")
    _, strong = connected_components(graph, connection="strong")
    cyclic = np.bincount(strong) > 1
    cyclic[strong[src[src == dst]]] = True
    path, offset, order = chains(src, dst, incoming, outgoing)
    lengths = np.bincount(path)
    with (out / "paths.tsv").open("w") as stream:
        stream.write("path\tsequence\n")
        first = 0
        for p, size in enumerate(lengths):
            ids = order[first:first+size]
            seq = unpack(nodes[ids[0]]) + bytes(b"ACGT"[x] for x in (nodes[ids[1:]] & 3)).decode()
            stream.write(f"{p}\t{seq}\n")
            first += size
    np.savez(out / "index.npz", path=path, offset=offset, weak=weak, strong=strong,
             cyclic=cyclic, src=src, dst=dst)
    fork = outgoing > 1
    unequal = np.zeros(n, bool)
    # A simple reconvergence has two disjoint nonbranching arms ending
    # at the same join. Stop at the first new branch, even in a cycle.
    reconverge = np.zeros(n, bool)
    ends = order[np.cumsum(lengths)-1]
    examples = {}
    # src is sorted because edge codes are sorted.
    starts = np.cumsum(outgoing) - outgoing
    for u in np.flatnonzero(fork):
        values = support[starts[u]:starts[u]+outgoing[u]]
        unequal[u] = values.min() < values.max()
        targets = {}
        for v in dst[starts[u]:starts[u]+outgoing[u]]:
            if incoming[v] > 1:
                join = v
            else:
                last = ends[path[v]]
                if outgoing[last] != 1:
                    continue
                join = dst[starts[last]]
            if join != u and incoming[join] > 1:
                targets.setdefault(join, []).append(int(path[v]))
        for join, arms in targets.items():
            if len(arms) >= 2:
                reconverge[u] = True
                if not examples:
                    examples = dict(join=unpack(nodes[join]), arm_paths=arms)
                break
    windows = {}
    for kind, matches in (("fork", fork), ("join", incoming > 1),
                          ("simple_rejoin", reconverge), ("cycle", cyclic[strong]), ("minor", unequal),
                          ("shared_fragment_support", node_support >= 2)):
        ids = np.flatnonzero(matches)
        window = {"matches": len(ids), "denominator": n, "center": None, "edges": []}
        if len(ids):
            u = ids[0]
            window["center"] = unpack(nodes[u])
            window["edges"] = [[unpack(nodes[src[i]]), unpack(nodes[dst[i]]), int(support[i])]
                               for i in np.flatnonzero((src == u) | (dst == u))]
        windows[kind] = window
    windows["simple_rejoin"].update(examples)
    return dict(components=int(components), cycle_scc=int(cyclic.sum()), windows=windows,
                paths=len(lengths), path_bp=histogram(lengths + K - 1))


def observe(left, right, out, limit=1000):
    start = time.monotonic()
    out.mkdir()
    hashes = [digest(left), digest(right)]
    names, walks = load_pairs(left, right, limit)
    report = dict(pairs=len(names), reads=2*len(names), k=K, inputs=hashes, excluded=0,
                  orientation="as sequenced, FR, unordered forward mate", span_bp=[500, 50])
    for label in ("nodes", "edges"):
        data = walks if label == "nodes" else (walks[:, :, :-1] << 2) | (walks[:, :, 1:] & 3)
        codes, frequency, support = counts(data)
        np.savez(out / f"{label}.npz", code=codes, occurrence=frequency, support=support)
        report[label] = dict(total=data.size, distinct=len(codes), occurrence=histogram(frequency),
                             support=histogram(support))
        if label == "nodes":
            nodes, node_support = codes, support
            # Axis order is molecule, mate, read offset. No inter-mate transition.
            np.savez(out / "reads.npz", molecule=names,
                     node=np.searchsorted(nodes, walks).astype(np.int32))
    del walks, data
    report.update(topology(nodes, codes, support, node_support, out))
    if hashes != [digest(left), digest(right)]:
        raise ValueError("input changed")
    report.update(seconds=time.monotonic()-start, peak_kib=resource.getrusage(0).ru_maxrss)
    report["sha256"] = {p.name: digest(p) for p in sorted(out.iterdir())}
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("left", "right", "out"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--limit", type=int, default=1000)
    args = parser.parse_args()
    # Local fixture ceiling. Scientific execution also needs an externally
    # verified aggregate cgroup, wall clock, bounded mount and authorization.
    if args.limit > 1000:
        parser.error("fixture CLI limited to 1000 pairs")
    signal.alarm(600)
    for kind, ceiling in ((resource.RLIMIT_AS, 4 << 30), (resource.RLIMIT_FSIZE, 5 << 30)):
        soft, hard = resource.getrlimit(kind)
        resource.setrlimit(kind, (min(x for x in (soft, hard, ceiling) if x >= 0), hard))
    observe(**vars(args))
