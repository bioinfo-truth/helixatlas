"""Compare candidate retrieval for short, directed read overlaps on synthetic data."""

from __future__ import annotations

from collections import Counter, defaultdict
import json

import numpy as np
from scipy import sparse
from sklearn.preprocessing import normalize

from pilot import ReadRecord, reverse_complement
from scripts.read_neighbor_stability import ALPHABET, interval, ranking
from vectorizers import build_specs, oriented_kmer_codes, vectorize_reads


SEEDS = tuple(range(6301, 6313))
QUERIES = 40
LENGTH = 150
BACKGROUND = 80
BUDGET = 5
KMER = 11
WINDOW = 40
STRIDE = 10
MIN_OVERLAP = 24
MIN_IDENTITY_PERCENT = 85
LENGTHS = (30, 55, 90)
METHODS = ("ordered_sketch", "whole_vector", "window_vector", "positioned_anchors")
BOOTSTRAP_SEED = 7321

# A positive offset places the oriented candidate to the right of the query.
OFFSETS = np.arange(MIN_OVERLAP - LENGTH, LENGTH - MIN_OVERLAP + 1)
TARGET_COORDS = np.arange(LENGTH) - OFFSETS[:, None]
VALID = (TARGET_COORDS >= 0) & (TARGET_COORDS < LENGTH)
TARGET_INDEX = np.clip(TARGET_COORDS, 0, LENGTH - 1)
OVERLAP_BASES = VALID.sum(axis=1)


def make_panel(seed):
    rng = np.random.default_rng(seed)
    parents = rng.integers(4, size=(QUERIES, 3 * LENGTH))
    queries = parents[:, LENGTH:2 * LENGTH]
    candidates = []
    truth = [{} for _ in queries]

    def add(owner, sequence, label, offset):
        strand = -1 if rng.integers(2) else 1
        truth[owner][len(candidates)] = (label, strand, offset)
        candidates.append(sequence if strand == 1 else 3 - sequence[::-1])

    for owner, (parent, query) in enumerate(zip(parents, queries, strict=True)):
        for length in LENGTHS:
            offset = (LENGTH - length) * (-1 if rng.integers(2) else 1)
            start = LENGTH + offset
            add(owner, parent[start:start + LENGTH], length, offset)
            copy = rng.integers(4, size=LENGTH)
            if offset > 0:
                copy[:length] = query[-length:]
            else:
                copy[-length:] = query[:length]
            add(owner, copy, -length, offset)
        interior = rng.integers(4, size=LENGTH)
        interior[60:90] = query[60:90]
        add(owner, interior, -1, 0)

    candidates.extend(rng.integers(4, size=(BACKGROUND, LENGTH)))
    order = rng.permutation(len(candidates))
    new_indices = np.argsort(order)
    truth = [{int(new_indices[i]): value for i, value in row.items()} for row in truth]
    clean = np.concatenate((queries, np.asarray(candidates)[order]))
    noise = (rng.random(clean.shape) < 0.01) * rng.integers(1, 4, size=clean.shape)

    def strings(data):
        return ["".join(ALPHABET[seq]) for seq in data]

    return {"clean": strings(clean), "substitution_1pct": strings((clean + noise) % 4)}, truth


def canonical_profile(sequences, vocabulary):
    indices = []
    counts = []
    starts = [0]
    for sequence in sequences:
        row = Counter(min(code) for code in oriented_kmer_codes(sequence, KMER))
        for code, count in sorted(row.items()):
            if code in vocabulary:
                indices.append(vocabulary[code])
                counts.append(count)
        starts.append(len(indices))
    return sparse.csr_matrix((np.asarray(counts, dtype=np.float32), indices, starts),
                             shape=(len(sequences), len(vocabulary)))


def vector_scores(sequences):
    vocabulary = {code: i for i, code in enumerate(sorted({
        min(pair) for sequence in sequences[QUERIES:] for pair in oriented_kmer_codes(sequence, KMER)
    }))}
    whole = canonical_profile(sequences, vocabulary)
    df = whole[QUERIES:].getnnz(axis=0)
    idf = np.log((1 + len(sequences) - QUERIES) / (1 + df)) + 1
    whole = normalize(whole.multiply(idf).tocsr())
    yield "whole_vector", (whole[:QUERIES] @ whole[QUERIES:].T).toarray()

    starts = range(0, LENGTH - WINDOW + 1, STRIDE)
    windows = [sequence[start:start + WINDOW] for sequence in sequences for start in starts]
    matrix = normalize(canonical_profile(windows, vocabulary).multiply(idf).tocsr())
    split = QUERIES * len(starts)
    similarities = (matrix[:split] @ matrix[split:].T).toarray()
    yield "window_vector", similarities.reshape(QUERIES, len(starts), -1, len(starts)).max(axis=(1, 3))


def anchor_index(candidates):
    index = defaultdict(list)
    for candidate, sequence in enumerate(candidates):
        for strand, oriented in ((1, sequence), (-1, reverse_complement(sequence))):
            for position, (code, _) in enumerate(oriented_kmer_codes(oriented, KMER)):
                index[code].append((candidate, strand, position))
    return index


def anchor_placements(query, index, limit):
    tracks = defaultdict(Counter)
    for qpos, (code, _) in enumerate(oriented_kmer_codes(query, KMER)):
        for candidate, strand, cpos in index.get(code, ()):
            offset = qpos - cpos
            if abs(offset) <= limit:
                tracks[candidate][strand, offset] += 1
    return tracks


def verifier(query, forward, reverse):
    """Keep every ungapped layout passing the independently declared identity rule."""
    placements = set()
    for strand, candidate in ((1, forward), (-1, reverse)):
        matches = ((query == candidate[TARGET_INDEX]) & VALID).sum(axis=1)
        accepted = OFFSETS[matches * 100 >= MIN_IDENTITY_PERCENT * OVERLAP_BASES]
        placements.update((strand, int(offset)) for offset in accepted)
    return placements


def retrieve(scores):
    return [[int(index) for index in row[:BUDGET] if scores[i, index] > 0]
            for i, row in enumerate(ranking(scores))]


def evaluate(sequences, truth):
    queries, candidates = sequences[:QUERIES], sequences[QUERIES:]
    index = anchor_index(candidates)
    tracks = [anchor_placements(query, index, LENGTH - MIN_OVERLAP) for query in queries]
    anchor_scores = np.zeros((QUERIES, len(candidates)))
    for i, row in enumerate(tracks):
        for candidate, layouts in row.items():
            anchor_scores[i, candidate] = max(
                count**2 / (LENGTH - abs(offset) - KMER + 1)
                for (_, offset), count in layouts.items()
            )

    old_spec = next(spec for spec in build_specs() if spec.name == "k15_plus_order16_lite")
    records = [ReadRecord(str(i), sequence, 0, 0, 0, 0, False) for i, sequence in enumerate(sequences)]
    old = vectorize_reads(records, old_spec)
    shortlists = {method: retrieve(scores) for method, scores in vector_scores(sequences)}
    shortlists["ordered_sketch"] = retrieve((old[:QUERIES] @ old[QUERIES:].T).toarray())
    shortlists["positioned_anchors"] = retrieve(anchor_scores)

    def as_bytes(sequence):
        return np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)

    q_bases = list(map(as_bytes, queries))
    c_bases = [(as_bytes(sequence), as_bytes(reverse_complement(sequence))) for sequence in candidates]
    output = {}
    verified = {}
    for method, rows in shortlists.items():
        counts = Counter()
        for i, candidate_ids in enumerate(rows):
            for candidate in candidate_ids:
                key = (i, candidate)
                if key not in verified:
                    verified[key] = verifier(q_bases[i], *c_bases[candidate])
                layouts = verified[key]
                tag, strand, offset = truth[i].get(candidate, (0, 0, 0))
                counts["returned"] += 1
                if tag > 0:
                    counts[f"recall_{tag}"] += 1
                    counts[f"verified_{tag}"] += (strand, offset) in layouts
                    counts[f"unique_{tag}"] += layouts == {(strand, offset)}
                    if method == "positioned_anchors":
                        counts[f"native_{tag}"] += (strand, offset) in tracks[i][candidate]
                elif tag == 0:
                    counts["unrelated"] += 1
                elif tag == -1:
                    counts["internal_copy"] += 1
                    counts["verified_internal_copy"] += bool(layouts)
                else:
                    counts[f"repeat_{-tag}"] += 1
                    counts[f"verified_repeat_{-tag}"] += (strand, offset) in layouts
        levels = {
            f"{metric}_{length}": counts[f"{metric}_{length}"] / QUERIES
            for length in LENGTHS for metric in ("recall", "verified", "unique", "repeat", "verified_repeat")
        }
        if method == "positioned_anchors":
            levels.update({f"native_{length}": counts[f"native_{length}"] / QUERIES for length in LENGTHS})
        output[method] = {
            **levels,
            "returned_per_query": counts["returned"] / QUERIES,
            "unrelated_fraction": counts["unrelated"] / max(1, counts["returned"]),
            "internal_copy_recall": counts["internal_copy"] / QUERIES,
            "verified_internal_copy": counts["verified_internal_copy"] / QUERIES,
        }
    return output


def two_placement_control():
    rng = np.random.default_rng(7301)
    motif = "".join(rng.choice(ALPHABET, 30))
    query, target = (motif + "".join(rng.choice(ALPHABET, 90)) + motif for _ in range(2))
    layouts = verifier(*(np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
                         for seq in (query, target, reverse_complement(target))))
    anchors = set(anchor_placements(query, anchor_index([target]), LENGTH - MIN_OVERLAP)[0])
    expected = {(1, -120), (1, 120)}
    assert layouts == expected and expected <= anchors
    return {"expected": sorted(expected), "verified": sorted(layouts),
            "expected_in_anchor_layouts": sorted(expected & anchors)}


def run():
    panels = {}
    for seed in SEEDS:
        sequences, truth = make_panel(seed)
        panels[str(seed)] = {noise: evaluate(data, truth) for noise, data in sequences.items()}

    sample = np.random.default_rng(BOOTSTRAP_SEED).integers(len(SEEDS), size=(4000, len(SEEDS)))
    summary = {}
    for noise in ("clean", "substitution_1pct"):
        blocks = [block[noise] for block in panels.values()]
        means = {method: {key: float(np.mean([block[method][key] for block in blocks]))
                          for key in blocks[0][method]} for method in METHODS}
        contrasts = {}
        for method in ("window_vector", "positioned_anchors"):
            difference = np.array([block[method]["recall_30"] - block["whole_vector"]["recall_30"]
                                   for block in blocks])
            contrasts[method] = {"estimate": float(difference.mean()),
                                 "interval_95": interval(difference[sample].mean(axis=1))}
        summary[noise] = {"metrics": means, "recall_30_minus_whole_vector": contrasts}
    return {"panel_seeds": SEEDS, "bootstrap_seed": BOOTSTRAP_SEED, "top_k": BUDGET,
            "two_placement_control": two_placement_control(), "summary": summary, "panels": panels}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
