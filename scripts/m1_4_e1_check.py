"""Independent E1 replay and count check, before any scoring-side join."""
import argparse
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


def verify(left, right, out):
    report = json.loads((out / "report.json").read_text())
    require(report["inputs"] == [digest(left), digest(right)], "FASTQ hash mismatch")
    for filename in ("reads.npz", "nodes.npz", "edges.npz", "index.npz", "paths.tsv"):
        require(digest(out / filename) == report["sha256"][filename], "artifact hash mismatch")
    names, replay = (np.load(out / "reads.npz")[key] for key in ("molecule", "node"))
    require(len(set(names)) == len(names) == report["pairs"] and
            replay.shape == (len(names), 2, 120), "invalid molecule index")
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
        if width == 31:
            nodes = codes
    index = dict(np.load(out / "index.npz"))
    require(np.array_equal(nodes[index["src"]], codes >> 2)
            and np.array_equal(nodes[index["dst"]], codes & ((1 << 62)-1)), "invalid links")
    return {"pairs": count, "nodes": len(nodes), "edges": len(codes),
            "report_sha256": digest(out / "report.json")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("left", "right", "out"):
        parser.add_argument(field, type=Path)
    print(json.dumps(verify(**vars(parser.parse_args()))))
