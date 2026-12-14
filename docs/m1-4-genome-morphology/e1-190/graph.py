"""Lossless observation export and random access in path order (no truth inputs)."""
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def compact(values):
    return values.astype(np.min_scalar_type(int(values.max(initial=0))))


def export(graph, dest):
    """Store path-order counts and only the transitions not implicit in a path."""
    dest.mkdir(exist_ok=True)
    paths = (graph / "paths.tsv").read_bytes()
    (dest / "paths.tsv.gz").write_bytes(gzip.compress(paths, mtime=0))
    index = dict(np.load(graph / "index.npz"))
    path, offset = index["path"], index["offset"]
    ends = np.cumsum(np.bincount(path), dtype=np.int32)
    starts = ends - np.bincount(path).astype(np.int32)
    pos = starts[path] + offset
    src, dst = pos[index["src"]], pos[index["dst"]]
    inside = offset[index["dst"]] != 0
    if not (np.all(src[inside] + 1 == dst[inside])
            and np.array_equal(np.sort(dst[inside]), np.sort(pos[offset != 0]))):
        raise ValueError("nonlinear path interior")
    data = dict(ends=ends, link_from=src[~inside], link_to=dst[~inside])
    nodes = np.load(graph / "nodes.npz")
    edges = np.load(graph / "edges.npz")
    for key in ("occurrence", "support"):
        counts = np.empty_like(nodes[key])
        counts[pos] = nodes[key]
        data["node_" + key] = compact(counts)
        counts.fill(0)
        counts[dst[inside]] = edges[key][inside]
        data["incoming_" + key] = compact(counts)
        data["link_" + key] = compact(edges[key][~inside])
    reads = np.load(graph / "reads.npz")
    walks = pos[reads["node"]]
    # Delta +1 is implicit within each mate. Save every other step.
    delta = np.diff(walks, axis=2)
    jumps = np.flatnonzero(delta != 1)
    data.update(molecule=reads["molecule"], first=walks[:, :, 0], jump=jumps,
                step=delta.ravel()[jumps])
    np.savez_compressed(dest / "graph.npz", **data)
    restored = dict(np.load(dest / "graph.npz"))
    if not np.array_equal(replay(restored), walks):
        raise ValueError("mate round trip failed")
    for key in ("occurrence", "support"):
        values = np.empty(len(src), dtype=np.int64)
        values[inside] = restored["incoming_" + key][dst[inside]]
        values[~inside] = restored["link_" + key]
        if not (np.array_equal(values, edges[key])
                and np.array_equal(restored["node_" + key][pos], nodes[key])):
            raise ValueError("count round trip failed")


def replay(data):
    """Return zero-based flat positions indexed by molecule, mate, read offset."""
    first = data["first"]
    steps = np.ones((*first.shape, 120), dtype=np.int32)
    steps[:, :, 0] = first
    row, mate, offset = np.unravel_index(data["jump"], (*first.shape, 119))
    steps[row, mate, offset + 1] = data["step"]
    return np.cumsum(steps, axis=2, dtype=np.int32)


def check(folder):
    sealed = (folder / "report.json").read_bytes()
    seals = json.loads((folder.parent / "seals.json").read_text())
    assert sha256(sealed).hexdigest() == seals[folder.name]
    report = json.loads(sealed)
    paths = gzip.decompress((folder / "paths.tsv.gz").read_bytes())
    assert sha256(paths).hexdigest() == report["sha256"]["paths.tsv"]
    data = dict(np.load(folder / "graph.npz"))
    lengths = [len(line.split(b"\t")[1]) - 30 for line in paths.splitlines()[1:]]
    assert np.array_equal(np.cumsum(lengths), data["ends"])
    n = report["nodes"]["distinct"]
    assert data["ends"][-1] == n
    assert n - len(lengths) + len(data["link_to"]) == report["edges"]["distinct"]
    walks = replay(data)
    assert walks.shape == (report["pairs"], 2, 120)
    assert walks.min() >= 0 and walks.max() < n
    assert len(set(data["molecule"])) == report["pairs"]
    assert np.array_equal(np.bincount(walks.ravel(), minlength=n), data["node_occurrence"])
    # Interior steps must increment by one. Every other step must match
    # an explicit observed link, including a wrap or a path-end self-loop.
    head = np.zeros(n, dtype=bool)
    head[np.r_[0, data["ends"][:-1]]] = True
    assert np.all(head[data["link_to"]])
    assert np.all(np.isin(data["link_from"], data["ends"] - 1))
    links = data["link_from"].astype(np.int64) * n + data["link_to"]
    assert len(np.unique(links)) == len(links)
    order = np.argsort(links)
    totals = np.zeros(len(links), dtype=np.int64)
    for batch in np.array_split(walks, 32):
        a, b = batch[:, :, :-1], batch[:, :, 1:]
        boundary = head[b]
        assert np.all(b[~boundary] == a[~boundary] + 1)
        actual = a[boundary].astype(np.int64) * n + b[boundary]
        found = order[np.searchsorted(links[order], actual)]
        assert np.array_equal(links[found], actual)
        np.add.at(totals, found, 1)
    assert np.array_equal(totals, data["link_occurrence"])
    assert not np.any(data["incoming_occurrence"][head])
    assert not np.any(data["incoming_support"][head])
    for key in ("occurrence", "support"):
        for label, values in (
            ("nodes", data["node_" + key]),
            ("edges", np.concatenate((data["incoming_" + key], data["link_" + key]))),
        ):
            hist = {str(i): int(v) for i, v in enumerate(np.bincount(values)) if i and v}
            assert hist == report[label][key]
    print(folder.name, report["pairs"], "pairs OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("validation requires assertions")
    root = Path(__file__).parent
    counts = {"E1-S1": 110276, "E1-S2": 106592, "E1-M1": 108434, "E1-M2": 109907}
    seals = json.loads((root / "seals.json").read_text())
    assert set(seals) == {"E1-S1", "E1-S2", "E1-M1"}
    for slot, expected in counts.items():
        directory = root / slot
        library = json.loads((directory / "library.json").read_text())
        assert sum(library["span_bp"].values()) == expected == library["pairs"]
        assert sum(row["pairs"] for row in library["sources"]) == expected
        if slot in seals:
            assert json.loads((directory / "report.json").read_text())["pairs"] == expected
            check(directory)
        else:
            assert {f.name for f in directory.iterdir()} == {"library.json"}
            print(slot, expected, "prepared only, no sealed graph")
