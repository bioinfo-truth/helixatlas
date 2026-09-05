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
