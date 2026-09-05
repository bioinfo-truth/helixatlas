"""Abundance factor graph — soft posterior over {genome count K, abundance ratio r}.

The weighted sphere's crisp flow ratio is lifted into a ranked posterior.  Given
the A-unique and B-unique k-mer flow counts (the node weights of the weighted
sphere), the factor graph conditions on the total flow and models the A share as
a Binomial whose success probability is a function of the abundance ratio ``r``
and the k-mer counts:

    p(K=2, r) = r * n_A / (r * n_A + n_B)
    p(K=1)    =     n_A / (       n_A + n_B)      # null: 1:1, irreducible

The K=1 null and the K=2 @ r=1 hypothesis share the same likelihood (the frozen
1:1 ambiguity), so the hypothesis space is the discrete ``r`` grid; a commit at
r != 1 selects K=2 with that abundance, and r=1 abstains.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

DEFAULT_R_BINS = (1 / 3, 1 / 2, 1.0, 2.0, 3.0)


@dataclass(frozen=True)
class AbundanceHypothesis:
    K: int  # 1 for the null (r=1), 2 for a two-genome mix
    r: float
    mass: float


def _log_binomial(k: int, n: int, p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0 if k in (0, n) else -math.inf
    return (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
        + k * math.log(p)
        + (n - k) * math.log1p(-p)
    )


def abundance_factor_graph(
    c_A: int,
    c_B: int,
    n_A: int,
    n_B: int,
    r_bins: tuple[float, ...] = DEFAULT_R_BINS,
) -> list[AbundanceHypothesis]:
    """Ranked posterior over {K=1 null} ∪ {K=2 at each r bin}.

    ``c_A`` / ``c_B`` are the summed flow counts of the A-unique / B-unique
    k-mers; ``n_A`` / ``n_B`` are how many such k-mers contributed.  Returns the
    hypotheses sorted by posterior mass (descending); masses sum to 1.
    """
    total = c_A + c_B
    if total <= 0 or n_A <= 0 or n_B <= 0:
        return []
    # one hypothesis per r bin; r=1 is the K=1 null (identical likelihood to
    # K=2 @ 1:1, so the two are merged — the frozen 1:1 irreducible ambiguity).
    log_masses = []
    for r in r_bins:
        p = (r * n_A) / (r * n_A + n_B)
        log_masses.append(_log_binomial(c_A, total, p))
    mx = max(log_masses)
    masses = [math.exp(lm - mx) for lm in log_masses]
    norm = sum(masses)
    return sorted(
        (
            AbundanceHypothesis(K=1 if r == 1.0 else 2, r=r, mass=m / norm)
            for r, m in zip(r_bins, masses)
        ),
        key=lambda h: -h.mass,
    )


@dataclass(frozen=True)
class MultinomialHypothesis:
    fractions: tuple[float, ...]
    K: int
    mass: float


def simplex_grid(
    n_genomes: int,
    values: tuple[float, ...] = (0.0, 1 / 3, 1 / 2, 2 / 3, 1.0),
    tol: float = 1e-9,
) -> list[tuple[float, ...]]:
    """All length-``n_genomes`` vectors of ``values`` summing to 1."""
    out: list[tuple[float, ...]] = []

    def rec(prefix: list[float], remaining: float, depth: int) -> None:
        if depth == n_genomes - 1:
            if any(abs(remaining - v) < tol for v in values):
                out.append(tuple(prefix) + (round(remaining, 9),))
            return
        for v in values:
            if v <= remaining + tol:
                rec(prefix + [v], remaining - v, depth + 1)

    rec([], 1.0, 0)
    return out


def multinomial_factor_graph(
    counts: list[int],
    grid: list[tuple[float, ...]],
) -> list[MultinomialHypothesis]:
    """Ranked posterior over abundance vectors (Multinomial likelihood).

    ``counts`` is the per-genome read count of species-unique k-mers; ``grid`` is
    a list of abundance vectors (each summing to 1).  ``K`` of a hypothesis is the
    number of non-zero components (the minimum genome count it implies).
    """
    total = sum(counts)
    if total <= 0 or not grid:
        return []
    log_masses: list[float] = []
    for f in grid:
        if len(f) != len(counts):
            log_masses.append(-math.inf)
            continue
        ll = math.lgamma(total + 1) - sum(math.lgamma(n + 1) for n in counts)
        for n, f_i in zip(counts, f):
            if f_i > 0:
                ll += n * math.log(f_i)
            elif n > 0:
                ll = -math.inf
                break
        log_masses.append(ll)
    mx = max(log_masses)
    masses = [math.exp(lm - mx) if lm != -math.inf else 0.0 for lm in log_masses]
    norm = sum(masses) or 1.0
    return sorted(
        (
            MultinomialHypothesis(fractions=f, K=sum(1 for x in f if x > 0), mass=m / norm)
            for f, m in zip(grid, masses)
        ),
        key=lambda h: -h.mass,
    )


def decide_K(
    hypotheses: list[MultinomialHypothesis], threshold: float = 0.95
) -> tuple[int | None, float, bool]:
    """Minimum genome count from the top hypothesis + its mass."""
    if not hypotheses:
        return None, 0.0, False
    top = hypotheses[0]
    return top.K, top.mass, top.mass >= threshold


def decide(hypotheses: list[AbundanceHypothesis], threshold: float = 0.95) -> tuple[AbundanceHypothesis | None, bool]:
    """Top hypothesis and whether it commits at the given posterior mass."""
    if not hypotheses:
        return None, False
    top = hypotheses[0]
    return top, top.mass >= threshold


def k2_mass(hypotheses: list[AbundanceHypothesis]) -> float:
    """Posterior mass on a non-1:1 abundance (r != 1) = evidence for K=2."""
    return sum(h.mass for h in hypotheses if h.r != 1.0)


def decide_K2(hypotheses: list[AbundanceHypothesis], threshold: float = 0.95) -> tuple[float, bool]:
    """K=2 discriminator: commit iff the non-1:1 (r != 1) mass crosses ``threshold``.

    r=1 is the irreducible 1:1 ambiguity (K=1 vs K=2@1:1); a commit of K=2
    requires the mixture to be confidently non-1:1.
    """
    mass = k2_mass(hypotheses)
    return mass, mass >= threshold
