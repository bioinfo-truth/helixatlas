"""Threshold-free naming: support profiles + tier classification.

F26 (docs/production-f26-threshold-findings.md) showed that the naming support
threshold has two halves: a *lower bound* (the shared-k-mer noise floor, derivable
from the panel's own pairwise k-mer Jaccard) and an *upper bound* (how much
strain divergence to tolerate — a policy choice with no ground truth).  So the
naming layer should NOT bake in a single hard threshold; it should return the full
support profile and let the caller pick a tier cheaply (no recomputation).

- :func:`panel_noise_floor` — the observable lower bound (panel self-similarity).
- :func:`classify_tiers` — the pure decision rule over a support profile.
"""
from __future__ import annotations

EXACT = 0.95
NEAR = 0.50
MIN_MATCHED = 10
TOP_K = 5


def panel_noise_floor(sphere) -> float:
    """Max off-diagonal pairwise k-mer Jaccard = the shared-k-mer noise floor.

    A threshold set above this value cannot pin a contig to a *wrong* genome via
    shared k-mers alone.  O(N^2) — for large panels compute it once on a
    representative subsample (F26: the 300-species subsample of the 3331 gut panel
    gave 0.18).
    """
    mat = sphere.pairwise_jaccards()
    n = len(sphere.names)
    best = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            v = mat[i][j]
            if v > best:
                best = v
    return best


def classify_tiers(
    matched: int,
    profile: dict[str, float],
    min_matched: int = MIN_MATCHED,
    exact: float = EXACT,
    near: float = NEAR,
    top_k: int = TOP_K,
) -> tuple[str, list[str]]:
    """Classify one contig's support profile into a tier, without recomputing.

    Returns ``(tier, candidates)``:

    - ``("exact", [...])``   — top support >= ``exact`` (normally a single genome);
    - ``("near", [...])``    — top support in ``[near, exact)`` (closest relatives);
    - ``("unknown", [...])`` — top support < ``near``, or ``matched < min_matched``.

    ``candidates`` are the top-``top_k`` genomes by descending support, returned
    even for ``unknown`` so downstream sees the nearest matches.  Pick ``near``
    above :func:`panel_noise_floor` to avoid shared-k-mer noise.
    """
    if matched < min_matched or not profile:
        return "unknown", []
    top = sorted(profile, key=lambda g: -profile[g])
    if profile[top[0]] >= exact:
        cands = [g for g in top if profile[g] >= exact]
        return "exact", cands[:top_k]
    if profile[top[0]] >= near:
        cands = [g for g in top if profile[g] >= near]
        return "near", cands[:top_k]
    return "unknown", top[:top_k]
