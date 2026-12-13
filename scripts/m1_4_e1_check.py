"""Independent E1 replay and count check, before any scoring-side join."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from helixatlas_sphere.fastq import iter_pairs
from helixatlas_sphere.morphology import digest


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def windows(sequences, width):
    # Direct base-four dot product, independent of the rolling sphere encoder.
    digits = np.frombuffer(b"".join(sequences).translate(bytes.maketrans(b"ACGT", bytes(range(4)))),
                           dtype=np.uint8).reshape(-1, 150)
    powers = np.array([4**i for i in reversed(range(width))], dtype=np.uint64)
    return np.lib.stride_tricks.sliding_window_view(digits, width, axis=1) @ powers


def check_paths(file, index, nodes, edges, report):
    """Replay every path offset, including singleton paths and pure cycles."""
    path, offset = index["path"], index["offset"]
    for column in (path, offset):
        require(column.shape == nodes.shape and column.dtype.kind == "i"
                and np.all((column >= 0) & (column < len(nodes))), "invalid path index")
    sizes = np.bincount(path)
    require(np.all(sizes > 0) and len(sizes) == report["paths"], "path count mismatch")
    starts = np.cumsum(sizes) - sizes
    require(np.all(offset < sizes[path]), "invalid offset")
    # Scatter node IDs into path order. A duplicate leaves an unfilled position.
    order = np.full(len(nodes), -1, np.int32)
    order[starts[path] + offset] = np.arange(len(nodes), dtype=np.int32)
    require(np.all(order >= 0), "duplicate path position")
    lengths = Counter()
    powers = np.array([4**i for i in reversed(range(31))], dtype=np.uint64)
    alphabet = bytes.maketrans(b"ACGT", bytes(range(4)))
    with file.open("rb") as stream:
        require(next(stream, None) == b"path\tsequence\n", "invalid path header")
        for p, line in zip(range(len(sizes)), stream, strict=True):
            key, seq = line.rstrip(b"\n").split(b"\t")
            require(key == str(p).encode() and len(seq) == sizes[p] + 30
                    and not seq.strip(b"ACGT"), "invalid path row")
            lengths[str(len(seq))] += 1
            digits = np.frombuffer(seq.translate(alphabet), np.uint8)
            replay = np.lib.stride_tricks.sliding_window_view(digits, 31) @ powers
            ids = order[starts[p]:starts[p]+sizes[p]]
            require(np.array_equal(replay, nodes[ids]), "path sequence mismatch")
            if len(ids) > 1:
                transitions = (replay[:-1] << 2) | digits[31:]
                positions = np.searchsorted(edges, transitions)
                require(np.all(positions < len(edges)) and
                        np.array_equal(edges[positions], transitions), "unobserved path edge")
    require(report["path_bp"] == dict(lengths), "path length histogram mismatch")


def distribution(values):
    counts = np.bincount(values)
    return {str(i): int(counts[i]) for i in np.flatnonzero(counts)}


def verify(left, right, out):
    seal = digest(out / "report.json")
    report = json.loads((out / "report.json").read_text())
    require(report["inputs"] == [digest(left), digest(right)], "FASTQ hash mismatch")
    for filename in ("reads.npz", "nodes.npz", "edges.npz", "index.npz", "paths.tsv"):
        require(digest(out / filename) == report["sha256"][filename], "artifact hash mismatch")
    names, replay = (np.load(out / "reads.npz")[key] for key in ("molecule", "node"))
    require(len(set(names)) == len(names) == report["pairs"] and
            replay.shape == (len(names), 2, 120), "invalid molecule index")
    require(len(names) > 0 and report["reads"] == 2*len(names) and report["excluded"] == 0
            and report["k"] == 31, "read denominator mismatch")
    for label, width in (("nodes", 31), ("edges", 32)):
        table = dict(np.load(out / f"{label}.npz"))
        codes = table["code"]
        require(np.all(codes[1:] > codes[:-1]), "unsorted or duplicate codes")
        frequency = np.zeros(len(codes), np.int64)
        support = frequency.copy()
        batch = []
        count = 0
        for i, name, first, second in iter_pairs(left, right):
            require(i < len(names) and name.encode() == names[i], "molecule mismatch")
            batch.extend((first.sequence.encode(), second.sequence.encode()))
            if len(batch) < 2048 and i+1 < len(names):
                continue
            expected = windows(batch, width).reshape(-1, 2*(151-width))
            ids = np.searchsorted(codes, expected)
            require(np.array_equal(codes[ids], expected), "missing observation")
            if width == 31:
                require(np.array_equal(replay[count:i+1].reshape(ids.shape), ids), "replay mismatch")
            np.add.at(frequency, ids, 1)
            ids.sort(axis=1)
            np.add.at(support, ids[:, 0], 1)
            np.add.at(support, ids[:, 1:][np.diff(ids, axis=1) != 0], 1)
            batch.clear()
            count = i+1
        require(count == len(names) and np.all(frequency > 0)
                and np.array_equal(frequency, table["occurrence"])
                and np.array_equal(support, table["support"]), f"{label} counts mismatch")
        require(report[label] == dict(total=count*2*(151-width), distinct=len(codes),
                                      occurrence=distribution(frequency), support=distribution(support)),
                f"{label} summary mismatch")
        if width == 31:
            nodes = codes
    index = dict(np.load(out / "index.npz"))
    require(np.array_equal(nodes[index["src"]], codes >> 2)
            and np.array_equal(nodes[index["dst"]], codes & ((1 << 62)-1)), "invalid links")
    check_paths(out / "paths.tsv", index, nodes, codes, report)
    for window in report["windows"].values():
        require(window["denominator"] == len(nodes), "window denominator mismatch")
    require(digest(out / "report.json") == seal, "report changed during verification")
    return {"pairs": count, "nodes": len(nodes), "edges": len(codes),
            "report_sha256": seal}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("left", "right", "out"):
        parser.add_argument(field, type=Path)
    print(json.dumps(verify(**vars(parser.parse_args()))))
