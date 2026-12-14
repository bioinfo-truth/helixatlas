"""Packed target-path postings for invariant candidate selection across frontier rounds."""

import numpy as np

from scripts.fragment_pair_frontier import VIEWS, tokens


LOW_WORD = (1 << 32) - 1
INPUT_BLOCK = 4_096
BASE_CODES = np.zeros(256, dtype=np.uint8)
BASE_CODES[np.frombuffer(b"ACGT", dtype=np.uint8)] = np.arange(4, dtype=np.uint8)


def signature_word(signature):
    word = 0
    for base in signature:
        word = (word << 2) | int(BASE_CODES[ord(base)])
    return (word ^ (word >> 32)) & LOW_WORD


def blocks(pairs, length):
    for base in range(0, len(pairs), INPUT_BLOCK):
        batch = pairs[base:base + INPUT_BLOCK]
        raw = "".join(read for pair in batch for read in pair).encode("ascii")
        alphabet = BASE_CODES[np.frombuffer(raw, dtype=np.uint8)].reshape(-1, length)
        ordered = np.empty((4 * len(batch), length), dtype=np.uint8)
        ordered[0::4] = alphabet[0::2]
        ordered[1::4] = 3 - alphabet[1::2, ::-1]
        ordered[2::4] = alphabet[1::2]
        ordered[3::4] = 3 - alphabet[0::2, ::-1]
        yield 4 * base, ordered


def encode_block(oriented, view, ids, out):
    span, step = VIEWS[view]
    rolling = np.zeros(len(oriented), dtype=np.uint64)
    mask = (1 << (2 * span)) - 1
    for i, column in enumerate(oriented.T):
        rolling = ((rolling << 2) | column) & mask
        offset = i + 1 - span
        if offset >= 0 and offset % step == 0:
            signatures = rolling if view == "contiguous" else ((rolling >> 24) << 18) | (rolling & ((1 << 18) - 1))
            words = (signatures ^ (signatures >> 32)) & LOW_WORD
            out[:, offset // step] = (words << 32) | ids


class PackedTargetPostings:
    """Retrieve possible target mate walks, leaving literal placement checks to WalkIndex."""

    def __init__(self, graph, views):
        self.graph, self.views = graph, tuple(views)
        count = 4 * len(graph.pairs)
        if count > LOW_WORD:
            raise ValueError("target IDs exceed the packed posting width")
        slots = {view: 1 + (graph.length - VIEWS[view][0]) // VIEWS[view][1] for view in self.views}
        signatures = {view: np.empty((count, width), dtype=np.uint64) for view, width in slots.items()}
        for first, oriented in blocks(graph.pairs, graph.length):
            ids = np.arange(first, first + len(oriented), dtype=np.uint64)
            for view, array in signatures.items():
                encode_block(oriented, view, ids, array[first:first + len(ids)])
        self.tables = {view: array.ravel() for view, array in signatures.items()}
        for table in self.tables.values():
            table.sort()

    @property
    def nbytes(self):
        return sum(table.nbytes for table in self.tables.values())

    def targets(self, sources):
        targets = set()
        posting_hits = 0
        for view, table in self.tables.items():
            keys = {signature_word(key) for _, raw in sources for _, key in tokens(raw, view, 1)}
            ordered = np.array(sorted(keys), dtype=np.uint64) << 32
            lower = table.searchsorted(ordered)
            upper = table.searchsorted(ordered | LOW_WORD, side="right")
            for first, last in zip(lower, upper, strict=True):
                if first < last:
                    targets.update((table[first:last] & LOW_WORD).tolist())
                    posting_hits += int(last - first)
        return sorted(targets), posting_hits
