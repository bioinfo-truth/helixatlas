"""Placement posterior and τ commit/abstain against a PathLanguage.

The placement confidence is the **posterior over candidate offsets** of a read
(or fragment) within the PathLanguage, computed from the likelihood's own
shape — no hand-crafted scoring function.  A k-mer with local multiplicity 1
is discriminative (it points to one occurrence); a k-mer with local μ≥2 is
non-discriminative (it is compatible with several occurrences).  The posterior
mass at an offset is therefore the count of the read's **locally-unique** k-mers
that match there.

Commit iff the posterior is dominated by a single mode: Bayes factor
``top mode / second mode >= tau`` (option 1) and, for comparison, top-mode mass
``>= p`` (option 2).  Otherwise abstain — this is the G5 unambiguous-rounding
guard generalized to placement.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass


def local_multiplicity(context: str, k: int = 20) -> Counter:
    """distinct k-mer -> number of occurrences within ``context``."""
    return Counter(context[i : i + k] for i in range(len(context) - k + 1))


def discriminative_anchor_score(
    read_literal: str, major: str, local_mu: Counter, offset: int, k: int = 20
) -> int:
    """Count of the read's locally-unique k-mers matching ``major`` at ``offset``."""
    n = len(read_literal) - k + 1
    score = 0
    for i in range(n):
        kmer = read_literal[i : i + k]
        if local_mu.get(kmer, 0) == 1 and major[offset + i : offset + i + k] == kmer:
            score += 1
    return score


def placement_posterior(
    read_literal: str, major: str, local_mu: Counter, k: int = 20
) -> tuple[list[int], list[float]]:
    """Posterior over candidate offsets of one read, sorted by descending mass."""
    scores: dict[int, int] = {}
    for o in range(len(major) - len(read_literal) + 1):
        s = discriminative_anchor_score(read_literal, major, local_mu, o, k)
        if s > 0:
            scores[o] = s
    if not scores:
        return [], []
    total = sum(scores.values())
    offsets = sorted(scores, key=scores.get, reverse=True)
    masses = [scores[o] / total for o in offsets]
    return offsets, masses


def fragment_placement_posterior(
    r1: str,
    r2: str,
    separation: int,
    major: str,
    local_mu: Counter,
    k: int = 20,
) -> tuple[list[int], list[float]]:
    """Posterior over R1 offsets, combining R1 (at o) and R2 (at o+separation)."""
    scores: dict[int, int] = {}
    max_offset = len(major) - (separation + len(r2))
    for o in range(max_offset + 1):
        s = discriminative_anchor_score(r1, major, local_mu, o, k) + discriminative_anchor_score(
            r2, major, local_mu, o + separation, k
        )
        if s > 0:
            scores[o] = s
    if not scores:
        return [], []
    total = sum(scores.values())
    offsets = sorted(scores, key=scores.get, reverse=True)
    masses = [scores[o] / total for o in offsets]
    return offsets, masses


def quality_log_likelihood(
    read_literal: str, major: str, offset: int, quality_phred: float
) -> float:
    """Per-base quality-weighted log-likelihood of a read matching major at offset.

    A matching base contributes log(1-p), a mismatching (or out-of-bounds) base
    contributes log(p), with p = 10^(-Q/10)."""
    p = 10.0 ** (-quality_phred / 10.0)
    log_match = math.log1p(-p)
    log_mismatch = math.log(p)
    ll = 0.0
    for i, base in enumerate(read_literal):
        j = offset + i
        if 0 <= j < len(major) and base == major[j]:
            ll += log_match
        else:
            ll += log_mismatch
    return ll


@dataclass(frozen=True)
class PlacementDecision:
    offsets: tuple[int, ...]
    masses: tuple[float, ...]
    bayes_factor: float
    top_mass: float
    committed_offset: int | None
    commit_bayes: bool
    commit_mass: bool


def decide_placement(
    offsets: list[int], masses: list[float], p: float = 0.95, tau: float = 20.0
) -> PlacementDecision:
    """Commit iff the top mode's posterior probability mass >= p (Plan A).

    ``tau`` is retained only to report the informational Bayes-factor threshold
    (``commit_bayes``); the actual commit decision uses ``top mass >= p`` only.
    """
    if not masses:
        return PlacementDecision((), (), 0.0, 0.0, None, False, False)
    top = masses[0]
    second = masses[1] if len(masses) > 1 else 0.0
    bf = (top / second) if second > 0 else float("inf")
    commit_bayes = bf >= tau  # informational only
    commit_mass = top >= p  # the commit rule (Plan A)
    committed = offsets[0] if commit_mass else None
    return PlacementDecision(
        tuple(offsets), tuple(round(m, 6) for m in masses), bf, round(top, 6),
        committed, commit_bayes, commit_mass,
    )


def soft_placement_posterior(
    read_literal: str, major: str, quality_phred: float, k: int = 20
) -> tuple[list[int], list[float]]:
    """Quality-weighted posterior over ALL offsets of one read (soft matching).

    Mass at offset ``o`` is proportional to ``exp(quality_log_likelihood(o))``.
    This is the posterior whose coordinate-level (1-base-shift) ambiguity is
    resolved by the Phred quality, not by copy multiplicity.
    """
    lls = {
        o: quality_log_likelihood(read_literal, major, o, quality_phred)
        for o in range(len(major) - len(read_literal) + 1)
    }
    if not lls:
        return [], []
    max_ll = max(lls.values())
    exps = {o: math.exp(ll - max_ll) for o, ll in lls.items()}
    total = sum(exps.values())
    offsets = sorted(exps, key=exps.get, reverse=True)
    masses = [exps[o] / total for o in offsets]
    return offsets, masses


def soft_fragment_placement_posterior(
    r1: str,
    r2: str,
    separation: int,
    major: str,
    quality_phred: float,
    k: int = 20,
) -> tuple[list[int], list[float]]:
    """Quality-weighted posterior over R1 offsets, combining R1 and R2."""
    max_offset = len(major) - (separation + len(r2))
    lls = {
        o: quality_log_likelihood(r1, major, o, quality_phred)
        + quality_log_likelihood(r2, major, o + separation, quality_phred)
        for o in range(max_offset + 1)
    }
    if not lls:
        return [], []
    max_ll = max(lls.values())
    exps = {o: math.exp(ll - max_ll) for o, ll in lls.items()}
    total = sum(exps.values())
    offsets = sorted(exps, key=exps.get, reverse=True)
    masses = [exps[o] / total for o in offsets]
    return offsets, masses
