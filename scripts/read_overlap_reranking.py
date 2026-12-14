"""Test a learned shortlist ranker on independent synthetic overlap panels."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import json

import numpy as np
from scipy.stats import rankdata
from sklearn.ensemble import HistGradientBoostingClassifier

from pilot import reverse_complement
from scripts.read_neighbor_stability import ALPHABET, interval, ranking
from scripts.read_overlap_comparison import (
    KMER, LENGTH, LENGTHS, MIN_OVERLAP, QUERIES, anchor_index, anchor_placements,
    make_panel, two_placement_control, vector_scores, verifier,
)


TRAIN = tuple(range(6401, 6425))
TEST = tuple(range(6501, 6513))
CONDITIONS = (1, 3)
BUDGET = 5
POOL_QUOTAS = (10, 5, 5)
FEATURES = ("anchor_score", "window_cosine", "whole_cosine", "anchor_count",
            "anchor_layout_span", "anchor_density", "layout_count")
METHODS = ("anchors", "rank_fusion", "learned")
BOOTSTRAP_SEED = 7421


@dataclass(frozen=True)
class QueryPool:
    ids: tuple[int, ...]
    features: np.ndarray
    layouts: tuple[set[tuple[int, int]], ...]
    truth: tuple[tuple[int, int, int], ...]


def data(seed):
    batches, truth = make_panel(seed)
    table = np.full(256, -1)
    table[np.frombuffer(b"ACGT", dtype=np.uint8)] = np.arange(4)
    bases = table[np.array([np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
                            for seq in batches["clean"]])]
    rng = np.random.default_rng(seed + 10000)
    thresholds = rng.random(bases.shape)
    changes = rng.integers(1, 4, size=bases.shape)
    for noise in CONDITIONS:
        noisy = (bases + (thresholds < noise / 100) * changes) % 4
        yield noise, ["".join(ALPHABET[row]) for row in noisy], truth


def anchor_features(layouts):
    if not layouts:
        return (0.0, 0, 0, 0.0, 0)
    evidence = []
    for (_, offset), count in layouts.items():
        span = LENGTH - abs(offset)
        density = count / (span - KMER + 1)
        evidence.append((count * density, count, span, density))
    score = max(row[0] for row in evidence)
    _, count, span, density = max(evidence, key=lambda row: (row[1], row[0], row[2]))
    return (score, count, span, density, len(layouts))


def make_pools(sequences, truth):
    queries, candidates = sequences[:QUERIES], sequences[QUERIES:]
    index = anchor_index(candidates)
    vectors = dict(vector_scores(sequences))

    def as_bytes(seq):
        return np.frombuffer(seq.encode("ascii"), dtype=np.uint8)

    candidate_bases = [(as_bytes(seq), as_bytes(reverse_complement(seq))) for seq in candidates]
    for i, query in enumerate(queries):
        tracks = anchor_placements(query, index, LENGTH - MIN_OVERLAP)
        features = np.array([
            (score, vectors["window_vector"][i, j], vectors["whole_vector"][i, j],
             count, span, density, layouts)
            for j in range(len(candidates))
            for score, count, span, density, layouts in (anchor_features(tracks.get(j)),)
        ])
        ids = set()
        for col, quota in enumerate(POOL_QUOTAS):
            order = ranking(features[None, :, col])[0, :quota]
            ids.update(int(j) for j in order if features[j, col] > 0)
        ids = tuple(sorted(ids))
        bases = as_bytes(query)
        yield QueryPool(ids, features[list(ids)], tuple(verifier(bases, *candidate_bases[j]) for j in ids),
                        tuple(truth[i].get(j, (0, 0, 0)) for j in ids))


def fit():
    features = []
    labels = []
    for seed in TRAIN:
        for _, sequences, truth in data(seed):
            for pool in make_pools(sequences, truth):
                features.append(pool.features)
                labels.extend(bool(layouts) for layouts in pool.layouts)
    model = HistGradientBoostingClassifier(max_iter=100, max_leaf_nodes=15, l2_regularization=1,
                                          early_stopping=False, random_state=231)
    model.fit(np.concatenate(features), labels)
    return model, {"pairs": len(labels), "compatible_pairs": sum(labels)}


def rank_pool(model, features):
    if not len(features):
        return {method: [] for method in METHODS}
    signal = features[:, :3]
    ranks = rankdata(-signal, method="average", axis=0)
    fusion = np.where(signal > 0, 1 / (10 + ranks), 0).sum(axis=1)
    learned = model.predict_proba(features)[:, 1]
    scores = (signal[:, 0], fusion, learned)
    return {method: np.argsort(-row, kind="stable").tolist()
            for method, row in zip(METHODS, scores, strict=True)}


def metrics(pools, model):
    totals = {method: Counter() for method in METHODS}
    pool_counts = Counter()
    gains = Counter()
    for pool in pools:
        ranked = rank_pool(model, pool.features)
        selected = {method: set(order[:BUDGET]) for method, order in ranked.items()}
        pool_counts["size"] += len(pool.ids)
        for idx, (layouts, (label, strand, offset)) in enumerate(zip(pool.layouts, pool.truth, strict=True)):
            correct_layout = (strand, offset) in layouts
            if label > 0 and correct_layout:
                pool_counts[f"correct_{label}"] += 1
                if idx in selected["learned"] - selected["anchors"]:
                    gains[f"learned_only_{label}"] += 1
                if idx in selected["anchors"] - selected["learned"]:
                    gains[f"anchors_only_{label}"] += 1
            for method, shortlist in selected.items():
                if idx not in shortlist:
                    continue
                totals[method]["selected"] += 1
                totals[method]["compatible"] += bool(layouts)
                if label > 0:
                    totals[method][f"correct_{label}"] += correct_layout
                elif label in (-30, -55, -90):
                    totals[method][f"repeat_{-label}"] += correct_layout

    output = {}
    for method, counts in totals.items():
        output[method] = {
            **{f"{metric}_{length}": counts[f"{metric}_{length}"] / QUERIES
               for metric in ("correct", "repeat") for length in LENGTHS},
            "correct_all": sum(counts[f"correct_{length}"] for length in LENGTHS) / (QUERIES * len(LENGTHS)),
            "compatible_fraction": counts["compatible"] / max(1, counts["selected"]),
            "verified_per_query": counts["selected"] / QUERIES,
        }
    return {"methods": output, "pool_size": pool_counts["size"] / QUERIES,
            "pool_correct": {str(length): pool_counts[f"correct_{length}"] / QUERIES for length in LENGTHS},
            "only": {f"{method}_only_{length}": gains[f"{method}_only_{length}"]
                     for method in ("learned", "anchors") for length in LENGTHS}}


def ambiguity_control(model):
    # Two candidate IDs for identical observable content must keep the same score.
    sequences, truth = make_panel(7303)
    strings = sequences["clean"]
    mate = next(j for j, (label, _, _) in truth[0].items() if label == 90)
    candidates = strings[:QUERIES] + [strings[QUERIES + mate]] * 2
    # vector_scores needs a gallery but accepts two entries; the two copies keep distinct IDs.
    pool = next(make_pools(candidates, [{} for _ in range(QUERIES)]))
    assert pool.ids == (0, 1) and pool.layouts[0] == pool.layouts[1] and pool.layouts[0]
    scores = model.predict_proba(pool.features)[:, 1]
    assert np.array_equal(pool.features[0], pool.features[1]) and scores[0] == scores[1]
    kept = rank_pool(model, pool.features)["learned"][:BUDGET]
    assert len(kept) == 2
    return {"identical_candidate_ids_kept": len(kept), "identical_candidate_scores": scores.tolist(),
            "two_position_probe": two_placement_control()}


def summarize(blocks, indices):
    metrics = {method: {key: float(np.mean([b["methods"][method][key] for b in blocks]))
                        for key in blocks[0]["methods"][method]} for method in METHODS}
    differences = {}
    for metric in ("correct_30", "correct_all", "compatible_fraction", "repeat_30"):
        delta = np.array([b["methods"]["learned"][metric] - b["methods"]["anchors"][metric] for b in blocks])
        differences[metric] = {"estimate": float(delta.mean()), "interval_95": interval(delta[indices].mean(axis=1))}
    return {"metrics": metrics, "learned_minus_anchors": differences,
            "pool_size": float(np.mean([b["pool_size"] for b in blocks])),
            "pool_correct": {str(length): float(np.mean([b["pool_correct"][str(length)] for b in blocks]))
                             for length in LENGTHS},
            "only": {key: sum(b["only"][key] for b in blocks) for key in blocks[0]["only"]}}


def run():
    model, training = fit()
    results = {str(seed): {str(noise): metrics(make_pools(seqs, truth), model)
                           for noise, seqs, truth in data(seed)} for seed in TEST}
    indices = np.random.default_rng(BOOTSTRAP_SEED).integers(len(TEST), size=(4000, len(TEST)))
    summary = {str(noise): summarize([r[str(noise)] for r in results.values()], indices) for noise in CONDITIONS}
    primary = summary["1"]["learned_minus_anchors"]
    return {"train_seeds": TRAIN, "test_seeds": TEST, "pool_quotas": POOL_QUOTAS, "features": FEATURES,
            "verification_budget": BUDGET, "training": training, "ambiguity": ambiguity_control(model),
            "summary": summary, "panels": results,
            "primary_criterion_met": (primary["correct_30"]["interval_95"][0] > 0
                                      and primary["correct_all"]["estimate"] >= -0.01)}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
