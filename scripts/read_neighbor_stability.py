"""Evaluate read-neighbor stability on reproducible synthetic panels."""

from __future__ import annotations

import json

import numpy as np

from pilot import ReadRecord, project_sketch
from vectorizers import build_specs, vectorize_reads


PANEL_SEEDS = tuple(range(6101, 6113))
PROJECTION_SEEDS = (41, 97)
DIMENSIONS = (64, 128, 256)
OVERLAPS = (30, 55, 90)
QUERIES = 40
BACKGROUND = 160
LENGTH = 150
BUDGET = 5
BOOTSTRAP_SEED = 7021
RESAMPLES = 4000
FEATURES = ("single_k15", "k15_plus_order16_lite")
PAIR_CLASSES = ("overlap", "repeat", "unrelated")
ALPHABET = np.array(list("ACGT"))


def panel(seed):
    rng = np.random.default_rng(seed)
    sources = rng.integers(4, size=(QUERIES, 2 * LENGTH))
    query = sources[:, :LENGTH]
    library = []
    labels = np.zeros((QUERIES, QUERIES * 5 + BACKGROUND), dtype=np.int16)
    for index, source in enumerate(sources):
        for overlap in OVERLAPS:
            labels[index, len(library)] = overlap
            start = LENGTH - overlap
            library.append(source[start:start + LENGTH])
        for overlap in OVERLAPS[1:]:
            labels[index, len(library)] = -overlap
            decoy = rng.integers(4, size=LENGTH)
            decoy[:overlap] = source[LENGTH - overlap:LENGTH]
            library.append(decoy)
    library.extend(rng.integers(4, size=(BACKGROUND, LENGTH)))
    order = rng.permutation(len(library))
    clean = np.concatenate((query, np.asarray(library)[order]))
    changed = rng.random(clean.shape) < 0.01
    alternatives = rng.integers(1, 4, size=clean.shape)
    noisy = (clean + changed * alternatives) % 4
    return {"clean": clean, "substitution_1pct": noisy}, labels[:, order]


def ranking(similarity):
    # Stable sorts use the pre-randomized library order to break ties.
    return np.argsort(-similarity, axis=1, kind="stable")


def fuse(rankings):
    score = np.zeros(rankings[0].shape)
    rows = np.arange(score.shape[0])[:, None]
    contribution = 1.0 / (11 + np.arange(score.shape[1]))
    for ordered in rankings:
        score[rows, ordered] += contribution
    return ranking(score)


def retrieval(ordered, labels):
    selected = np.take_along_axis(labels, ordered[:, :BUDGET], axis=1)
    return {
        **{f"recall_{length}": float(np.sum(selected == length) / len(labels))
           for length in OVERLAPS},
        "recall_all": float(np.sum(selected > 0) / (len(labels) * len(OVERLAPS))),
        "repeat_fraction": float(np.mean(selected < 0)),
        "unrelated_fraction": float(np.mean(selected == 0)),
    }


def recurrence(left, right, labels):
    picks = []
    for ranks in (left, right):
        picked = np.zeros(labels.shape, dtype=bool)
        np.put_along_axis(picked, ranks[:, :BUDGET], True, axis=1)
        picks.append(picked)
    both = picks[0] & picks[1]
    return {
        category: [int(2 * np.sum(both & mask)),
                   int(sum(np.sum(picked & mask) for picked in picks))]
        for category, mask in zip(PAIR_CLASSES, (labels > 0, labels < 0, labels == 0), strict=True)
    }


def evaluate(sequences, labels):
    records = [ReadRecord(str(i), "".join(ALPHABET[seq]), 0, 0, 0, 0, False)
               for i, seq in enumerate(sequences)]
    rankings = {}
    metrics = {}
    stability = {}
    for spec in build_specs():
        if spec.name not in FEATURES:
            continue
        sketch = vectorize_reads(records, spec)
        raw_similarity = (sketch[:QUERIES] @ sketch[QUERIES:].T).toarray()
        metrics[f"{spec.name}/unprojected"] = retrieval(ranking(raw_similarity), labels)
        maps = {}
        rankings[spec.name] = maps
        for dimension in DIMENSIONS:
            for seed in PROJECTION_SEEDS:
                projected = project_sketch(sketch, dimension, seed)
                maps[dimension, seed] = ranking(projected[:QUERIES] @ projected[QUERIES:].T)
            left, right = (maps[dimension, seed] for seed in PROJECTION_SEEDS)
            individual = [retrieval(item, labels) for item in (left, right)]
            metrics[f"{spec.name}/single_{dimension}"] = {
                key: (individual[0][key] + individual[1][key]) / 2 for key in individual[0]
            }
            stability[f"{spec.name}/same_{dimension}"] = recurrence(left, right, labels)
        metrics[f"{spec.name}/fused_six"] = retrieval(fuse(list(maps.values())), labels)
        stability[f"{spec.name}/cross_64_256"] = recurrence(maps[64, 41], maps[256, 97], labels)

    plain, ordered = (rankings[name] for name in FEATURES)
    mixed = [mapping for dim in DIMENSIONS for mapping in (ordered[dim, 41], plain[dim, 97])]
    metrics["mixed/fused_six"] = retrieval(fuse(mixed), labels)
    stability["mixed/cross_feature_128"] = recurrence(plain[128, 97], ordered[128, 41], labels)
    return {"retrieval": metrics, "recurrence_counts": stability}


def interval(samples):
    finite = samples[np.isfinite(samples)]
    return np.quantile(finite, (0.025, 0.975)).tolist() if finite.size else None


def ratio(counts):
    numerator, denominator = counts[..., 0], counts[..., 1]
    return np.divide(numerator, denominator, out=np.full(np.shape(numerator), np.nan),
                     where=denominator != 0)


def summarize(blocks, indices):
    retrieval_means = {}
    for method, row in blocks[0]["retrieval"].items():
        retrieval_means[method] = {
            key: float(np.mean([block["retrieval"][method][key] for block in blocks])) for key in row
        }

    recurring = {}
    draws = {}
    for method in blocks[0]["recurrence_counts"]:
        recurring[method] = {}
        for category in PAIR_CLASSES:
            counts = np.array([block["recurrence_counts"][method][category] for block in blocks])
            totals = counts.sum(axis=0)
            samples = ratio(counts[indices].sum(axis=1))
            draws[method, category] = samples
            recurring[method][category] = {
                "estimate": float(ratio(totals)) if totals[1] else None,
                "numerator": int(totals[0]),
                "denominator": int(totals[1]),
                "interval_95": interval(samples),
            }

    primary_stability = f"{FEATURES[1]}/same_128"
    group = recurring[primary_stability]
    overlap_unrelated = draws[primary_stability, "overlap"] - draws[primary_stability, "unrelated"]
    primary = {
        "recurrence_overlap_minus_unrelated": {
            "estimate": group["overlap"]["estimate"] - group["unrelated"]["estimate"],
            "interval_95": interval(overlap_unrelated),
        },
    }
    for metric in ("recall_30", "recall_all"):
        difference = np.array([block["retrieval"][f"{FEATURES[1]}/fused_six"][metric]
                              - block["retrieval"][f"{FEATURES[1]}/single_128"][metric]
                              for block in blocks])
        primary[f"fused_minus_single_{metric}"] = {
            "estimate": float(difference.mean()),
            "interval_95": interval(difference[indices].mean(axis=1)),
        }
    return {"retrieval_means": retrieval_means, "recurrence": recurring, "contrasts": primary}


def run():
    blocks = {}
    for seed in PANEL_SEEDS:
        inputs, labels = panel(seed)
        blocks[str(seed)] = {name: evaluate(sequences, labels) for name, sequences in inputs.items()}
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    indices = rng.integers(len(blocks), size=(RESAMPLES, len(blocks)))
    summary = {condition: summarize([block[condition] for block in blocks.values()], indices)
               for condition in next(iter(blocks.values()))}
    primary = summary["substitution_1pct"]["contrasts"]
    return {
        "design": {"panel_seeds": PANEL_SEEDS, "queries_per_panel": QUERIES,
                   "candidates_per_query": QUERIES * 5 + BACKGROUND, "top_k": BUDGET,
                   "projection_seeds": PROJECTION_SEEDS, "projection_dimensions": DIMENSIONS,
                   "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_replicates": RESAMPLES},
        "decision": {
            "stability_supported": primary["recurrence_overlap_minus_unrelated"]["interval_95"][0] > 0,
            "retrieval_gain_supported": (primary["fused_minus_single_recall_30"]["interval_95"][0] > 0
                                         and primary["fused_minus_single_recall_all"]["estimate"] >= -0.01),
        },
        "summary": summary,
        "panels": blocks,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
