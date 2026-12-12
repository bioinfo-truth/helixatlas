"""Compare projection count and embedding width on fresh synthetic panels.

Design set before running: panels 6201–6212 from the existing generator at 1%
substitutions. Keep the ordered sketch and top-five retrieval budget fixed.
Compare nested prefixes of 1, 2, 4, 8, 16 and 32 independent 128-D maps by
reciprocal-rank fusion and mean cosine. At each width compare the mean of
two single-map runs of that width. Use the unprojected sparse score as a
reference. Report absolute recall and paired panel intervals for weak overlap
on each doubling, method differences, and the remaining gap at 32 maps.
"""

from __future__ import annotations

import json
from collections import defaultdict

import numpy as np

from pilot import ReadRecord, project_sketch
from scripts.read_neighbor_stability import (
    ALPHABET, BUDGET, FEATURES, QUERIES, RESAMPLES, fuse, interval, panel, ranking, retrieval,
)
from vectorizers import build_specs, vectorize_reads


PANEL_SEEDS = tuple(range(6201, 6213))
COUNTS = (1, 2, 4, 8, 16, 32)
MAP_WIDTH = 128
VIEW_SEEDS = tuple(range(2101, 2101 + max(COUNTS)))
SINGLE_SEEDS = (VIEW_SEEDS[0], 3101)
BOOTSTRAP_SEED = 7221


def evaluate_panel(sequences, labels, spec):
    records = [ReadRecord(str(i), "".join(ALPHABET[seq]), 0, 0, 0, 0, False)
               for i, seq in enumerate(sequences)]
    sketch = vectorize_reads(records, spec)
    raw_scores = (sketch[:QUERIES] @ sketch[QUERIES:].T).toarray()
    results = {"sparse": retrieval(ranking(raw_scores), labels)}

    def scores(dimensions, seed):
        projected = project_sketch(sketch, dimensions, seed)
        return projected[:QUERIES] @ projected[QUERIES:].T

    view_scores = [scores(MAP_WIDTH, seed) for seed in VIEW_SEEDS]
    view_ranks = [ranking(view) for view in view_scores]
    for count in COUNTS:
        results[f"rank/{count}"] = retrieval(fuse(view_ranks[:count]), labels)
        results[f"cosine/{count}"] = retrieval(ranking(np.mean(view_scores[:count], axis=0)), labels)
        width = MAP_WIDTH * count
        single = [retrieval(ranking(scores(width, seed)), labels) for seed in SINGLE_SEEDS]
        results[f"wide/{count}"] = {key: (single[0][key] + single[1][key]) / 2 for key in single[0]}
    return results


def run():
    spec = next(spec for spec in build_specs() if spec.name == FEATURES[1])
    blocks = {}
    for seed in PANEL_SEEDS:
        batches, labels = panel(seed)
        blocks[str(seed)] = evaluate_panel(batches["substitution_1pct"], labels, spec)

    arrays = defaultdict(dict)
    for method, metrics in next(iter(blocks.values())).items():
        for metric in metrics:
            arrays[method][metric] = np.array([block[method][metric] for block in blocks.values()])
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    samples = rng.integers(len(blocks), size=(RESAMPLES, len(blocks)))

    def compare(left, right):
        differences = arrays[left]["recall_30"] - arrays[right]["recall_30"]
        return {"estimate": float(differences.mean()), "interval_95": interval(differences[samples].mean(axis=1))}

    return {
        "design": {"panel_seeds": PANEL_SEEDS, "projection_counts": COUNTS, "map_width": MAP_WIDTH,
                   "view_seeds": VIEW_SEEDS, "single_seeds": SINGLE_SEEDS, "top_k": BUDGET,
                   "bootstrap_seed": BOOTSTRAP_SEED, "bootstrap_replicates": RESAMPLES},
        "summary": {method: {key: float(value.mean()) for key, value in metrics.items()}
                    for method, metrics in arrays.items()},
        "recall_30_contrasts": {
            **{f"{method}/{hi}-{lo}": compare(f"{method}/{hi}", f"{method}/{lo}")
               for method in ("rank", "cosine", "wide") for lo, hi in zip(COUNTS[:-1], COUNTS[1:], strict=True)},
            **{f"cosine-wide/{count}": compare(f"cosine/{count}", f"wide/{count}") for count in COUNTS},
            **{f"cosine-rank/{count}": compare(f"cosine/{count}", f"rank/{count}") for count in COUNTS},
            **{f"sparse-{method}/32": compare("sparse", f"{method}/32") for method in ("rank", "cosine", "wide")},
        },
        "panels": blocks,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
