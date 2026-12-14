"""Probe local read attribution with independently controlled graph and mate evidence."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cache
import hashlib
import json

import numpy as np
from sklearn.preprocessing import normalize

from pilot import ReadRecord
from scripts.read_neighbor_stability import ALPHABET, interval, ranking
from scripts.read_overlap_comparison import (
    LENGTH, MIN_IDENTITY_PERCENT, MIN_OVERLAP, OFFSETS, OVERLAP_BASES, STRIDE,
    TARGET_INDEX, VALID, WINDOW, canonical_profile,
)
from vectorizers import build_specs, oriented_kmer_codes, vectorize_reads
from scripts.read_overlap_comparison import KMER


SEEDS = tuple(range(6601, 6625))
ANCHOR_START = 120
NEIGHBORS = 9
PERMUTATIONS = 499
SCORING = ("composition", "ordered", "window", "multiview", "ordered_one_hop")
BOOTSTRAP_SEED = 7521


@dataclass(frozen=True)
class LocalTruth:
    kind: str
    allele: int | None
    offset: int | None


@dataclass(frozen=True)
class Attribution:
    # Every sequence-compatible (anchor allele, start offset, overlap score).
    layouts: tuple[tuple[int, int, int], ...]

    @property
    def preferred(self):
        best = max((score for _, _, score in self.layouts), default=None)
        return frozenset((allele, offset) for allele, offset, score in self.layouts if score == best)

    @property
    def alleles(self):
        return frozenset(allele for allele, _ in self.preferred)


def make_panel(seed):
    rng = np.random.default_rng(seed)
    cross = bool(seed % 2)
    local = []
    phase = np.array([0] * 24 + [1] * 24)
    kinds = ("weak",) * 12 + ("strong",) * 12
    kinds = kinds * 2 + ("shared",) * 16 + ("unrelated",) * 16
    order = rng.permutation(len(kinds))
    for side in (0, 1):
        first = rng.integers(4, size=420)
        second = first.copy()
        sites = [132, 140] if side == 0 else [248, 256]
        second[sites] = (second[sites] + rng.integers(1, 4, size=2)) % 4
        templates = (first, second)
        anchors = [row[ANCHOR_START:ANCHOR_START + LENGTH] for row in templates]
        reads, truth = [], []
        for i, kind in enumerate(kinds):
            if kind == "unrelated":
                reads.append(rng.integers(4, size=LENGTH))
                truth.append(LocalTruth(kind, None, None))
                continue
            if kind == "shared":
                allele = None
                start = rng.integers(145, 211) if side == 0 else rng.integers(0, 91)
            else:
                allele = int(phase[i]) ^ (int(cross) if side == 1 else 0)
                if kind == "weak":
                    start = rng.integers(2, 21) if side == 0 else rng.integers(220, 246)
                else:
                    start = rng.integers(60, 101) if side == 0 else rng.integers(135, 171)
            source = templates[0 if allele is None else allele]
            read = source[start:start + LENGTH]
            observed = (read + (rng.random(LENGTH) < 0.01) * rng.integers(1, 4, size=LENGTH)) % 4
            reads.append(observed)
            truth.append(LocalTruth(kind, allele, int(start) - ANCHOR_START))
        strings = ["".join(ALPHABET[row]) for row in (*anchors, *np.asarray(reads)[order])]
        local.append((strings, tuple(truth[i] for i in order)))
    return local, (-1 if cross else 1)


def view_rankings(sequences):
    records = [ReadRecord(str(i), sequence, 0, 0, 0, 0, False) for i, sequence in enumerate(sequences)]
    specs = {spec.name: spec for spec in build_specs()}
    matrices = {}
    for view, key in (("composition", "single_k15"), ("ordered", "k15_plus_order16_lite")):
        sketch = vectorize_reads(records, specs[key])
        matrices[view] = (sketch @ sketch.T).toarray()

    vocabulary = {code: i for i, code in enumerate(sorted({
        min(pair) for sequence in sequences for pair in oriented_kmer_codes(sequence, KMER)
    }))}
    starts = range(0, LENGTH - WINDOW + 1, STRIDE)
    windows = [sequence[start:start + WINDOW] for sequence in sequences for start in starts]
    sketch = normalize(canonical_profile(windows, vocabulary))
    scores = (sketch @ sketch.T).toarray()
    n = len(sequences)
    matrices["window"] = scores.reshape(n, len(starts), n, len(starts)).max(axis=(1, 3))
    for matrix in matrices.values():
        np.fill_diagonal(matrix, -np.inf)
    ranks = {view: ranking(matrix) for view, matrix in matrices.items()}
    digest = hashlib.sha256()
    for matrix in matrices.values():
        digest.update(matrix.tobytes())
    return ranks, digest.hexdigest()


def neighbor_lists(ranks):
    n = len(ranks["ordered"])
    graphs = {view: rows[:, :NEIGHBORS].tolist() for view, rows in ranks.items()}
    combined = []
    for node in range(n):
        seen = set()
        choices = []
        for rank in range(NEIGHBORS):
            for view in ("ordered", "window", "composition"):
                target = int(ranks[view][node, rank])
                if target not in seen and len(choices) < NEIGHBORS:
                    choices.append(target)
                    seen.add(target)
        assert len(choices) == NEIGHBORS and node not in seen
        combined.append(choices)
    return {**graphs, "multiview": combined, "ordered_one_hop": graphs["ordered"]}


def sequence_verifiers(sequences):
    bases = [np.frombuffer(seq.encode("ascii"), dtype=np.uint8) for seq in sequences]

    @cache
    def check(i, j):
        matches = ((bases[i] == bases[j][TARGET_INDEX]) & VALID).sum(axis=1)
        accepted = matches * 100 >= MIN_IDENTITY_PERCENT * OVERLAP_BASES
        scores = 4 * matches - 3 * OVERLAP_BASES
        return {int(offset): int(score) for offset, score in zip(OFFSETS[accepted], scores[accepted], strict=True)}

    def shifts(i, j):
        return check(i, j) if i < j else {-d: score for d, score in check(j, i).items()}

    return shifts


def attribute(neighbors, verify, hops):
    edges = {tuple(sorted((i, j))) for i, row in enumerate(neighbors) for j in row}
    adjacency = [{} for _ in neighbors]
    for i, j in sorted(edges):
        layout = verify(i, j)
        if layout:
            adjacency[i][j] = tuple(layout)
            adjacency[j][i] = tuple(-d for d in layout)

    proposed = [set() for _ in neighbors]
    for root in (0, 1):
        for middle, first in adjacency[root].items():
            if middle < 2:
                continue
            proposed[middle].update(first)
            if hops == 2:
                for end, second in adjacency[middle].items():
                    if end >= 2 and end != middle:
                        proposed[end].update(a + b for a in first for b in second
                                             if abs(a + b) <= LENGTH - MIN_OVERLAP)

    attributed = []
    for node, offsets in enumerate(proposed[2:], start=2):
        attributed.append(Attribution(tuple(sorted(
            (root, offset, score) for root in (0, 1) for offset, score in verify(root, node).items()
            if offset in offsets
        )) if offsets else ()))
    proposed_reads = sum(bool(row) for row in proposed[2:])
    return attributed, {"nominated_edges": sum(map(len, neighbors)), "distinct_edges": len(edges),
                        "passing_edges": sum(map(len, adjacency)) // 2,
                        "additional_root_checks": 2 * proposed_reads - sum(i < 2 <= j for i, j in edges if proposed[j])}


def report_local(calls, truth):
    rates = {}
    for kind in ("weak", "strong", "shared", "unrelated"):
        group = [(call, label) for call, label in zip(calls, truth, strict=True) if label.kind == kind]
        rates[f"{kind}_any_placement"] = sum(bool(call.layouts) for call, _ in group) / len(group)
        rates[f"{kind}_single_branch"] = sum(len(call.alleles) == 1 for call, _ in group) / len(group)
        if kind in ("weak", "strong"):
            rates[f"{kind}_correct_unique"] = sum(call.preferred == {(label.allele, label.offset)}
                                                  for call, label in group) / len(group)
            rates[f"{kind}_correct_available"] = sum(
                any((branch, offset) == (label.allele, label.offset) for branch, offset, _ in call.layouts)
                for call, label in group) / len(group)
        elif kind == "shared":
            rates["shared_both_at_correct_offset"] = sum(
                {(0, label.offset), (1, label.offset)} <= call.preferred for call, label in group) / len(group)
    return rates


def phase_tests(left, right, actual, seed):
    def sign(call):
        return 1 if call.alleles == {0} else -1 if call.alleles == {1} else 0

    first, second = (np.array([sign(row) for row in calls]) for calls in (left, right))
    rng = np.random.default_rng(seed + 16000)
    shuffled = rng.permutation(second)
    null = np.array([first @ rng.permutation(second) for _ in range(PERMUTATIONS)])

    def compare(other):
        votes = first * other
        margin = int(votes.sum())
        p = float((1 + np.sum(np.abs(null) >= abs(margin))) / (1 + PERMUTATIONS))
        preference = int(np.sign(margin)) if p <= 0.05 else 0
        return {"margin": margin, "p": p, "preference": preference,
                "informative_fragments": int(np.count_nonzero(votes)),
                "correct": preference == actual, "unresolved": preference == 0}

    assert np.array_equal(np.sort(second), np.sort(shuffled))
    return {"real": compare(second), "shuffled": compare(shuffled), "absent": compare(np.zeros_like(second))}


def run_panel(seed):
    local, actual = make_panel(seed)
    sides, multi, fingerprints = [], [], []
    for sequences, truth in local:
        ranks, fingerprint = view_rankings(sequences)
        fingerprints.append(fingerprint)
        lookup = sequence_verifiers(sequences)
        results = {}
        for method, neighbors in neighbor_lists(ranks).items():
            calls, work = attribute(neighbors, lookup, 1 if method == "ordered_one_hop" else 2)
            results[method] = {**report_local(calls, truth), **work}
            if method == "multiview":
                multi.append(calls)
        sides.append(results)
    combined = {method: {key: (sides[0][method][key] + sides[1][method][key]) / 2
                         for key in sides[0][method]} for method in SCORING}
    return {"local": combined, "point_score_digests": fingerprints, "truth_phase": actual,
            "phase": phase_tests(*multi, actual, seed)}


def run():
    panels = {str(seed): run_panel(seed) for seed in SEEDS}
    rows = list(panels.values())
    scores = {method: {k: float(np.mean([row["local"][method][k] for row in rows]))
                       for k in rows[0]["local"][method]} for method in SCORING}
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    indices = rng.integers(len(rows), size=(4000, len(rows)))
    delta = np.array([r["local"]["multiview"]["weak_correct_unique"] - r["local"]["ordered"]["weak_correct_unique"] for r in rows])
    difference = {"estimate": float(delta.mean()), "interval_95": interval(delta[indices].mean(axis=1))}
    phase = {arm: {**{key: sum(row["phase"][arm][key] for row in rows) for key in ("correct", "unresolved")},
                   "mean_informative_fragments": float(np.mean([row["phase"][arm]["informative_fragments"] for row in rows]))}
             for arm in ("real", "shuffled", "absent")}
    return {"seeds": SEEDS, "neighbor_budget": NEIGHBORS, "permutations": PERMUTATIONS,
            "local_means": scores, "multiview_minus_ordered_weak_unique": difference,
            "phase_summary": phase, "panels": panels,
            "multiview_gain_supported": (difference["interval_95"][0] > 0 and
                                         scores["multiview"]["shared_single_branch"] - scores["ordered"]["shared_single_branch"] <= 0.01),
            "pair_context_supported": (phase["real"]["correct"] > phase["shuffled"]["correct"] and
                                       phase["absent"]["unresolved"] == len(rows))}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
