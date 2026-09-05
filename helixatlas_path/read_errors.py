"""Realistic read-error materialization (substitution + insertion + deletion).

Replaces the uniform Q40 substitution-only model with a position-dependent
Phred quality profile (Illumina-style tail) and indel errors.  Substitutions
shift a base; insertions and deletions shift the downstream k-mer frame, so
they are the more disruptive error class the factor graph must tolerate.
"""

from __future__ import annotations

import numpy as np

BASES = "ACGT"


def illumina_q_profile(
    read_length: int, tail_start: int = 80, head_q: int = 40, tail_q: int = 30
) -> list[int]:
    """Illumina-like per-position Phred profile: ``head_q`` then a ``tail_q`` tail."""
    return [head_q] * tail_start + [tail_q] * (read_length - tail_start)


def apply_read_errors(
    read: str,
    rng,
    q_profile: list[int] | None = None,
    eps_insert: float = 1e-5,
    eps_delete: float = 1e-5,
) -> str:
    """Apply substitution (position-dependent Q) + insertion + deletion errors.

    ``q_profile`` maps position -> Phred Q (substitution rate = 10^(-Q/10));
    defaults to the Illumina tail profile (Q40, last 20 bp Q30).  Indels are
    rare Poisson events at ``eps_insert`` / ``eps_delete`` per base.
    """
    if q_profile is None:
        q_profile = illumina_q_profile(len(read))
    length = len(read)
    rates = np.asarray([10.0 ** (-q / 10.0) for q in q_profile[:length]], dtype=float)
    sub_pos = np.nonzero(rng.random(length) < rates)[0]
    chars = list(read)
    for j in sub_pos:
        orig = chars[int(j)]
        chars[int(j)] = rng.choice([c for c in BASES if c != orig])
    for _ in range(int(rng.poisson(eps_delete * length))):
        chars.pop(int(rng.integers(0, len(chars))))
    for _ in range(int(rng.poisson(eps_insert * length))):
        chars.insert(int(rng.integers(0, len(chars) + 1)), rng.choice(list(BASES)))
    return "".join(chars)
