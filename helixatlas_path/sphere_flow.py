"""Sphere-flow copy-number rounding (owner-confirmed G5 tolerance).

The frozen G5 tolerance is the *unambiguous-rounding guard*: a continuous flow
ratio ``R`` is committed to the integer ``round(R)`` only when ``R`` is more
than ``multiplier * std(R)`` away from every *other* integer — i.e. exactly one
integer is within tolerance.  Otherwise the caller abstains and reports a
copy-number range instead of forcing a possibly-wrong integer.

This is the guard that both (a) recovers the copy number at high depth, where
``std(R)`` is small, and (b) abstains at low depth / short segment / close
repeats, where ``R`` is noisy or systematically biased and more than one
integer is within tolerance.
"""

from __future__ import annotations

import math


def round_unambiguous(
    value: float, std: float, multiplier: float = 2.0
) -> int | None:
    """Commit ``value`` to ``round(value)`` only if unambiguous, else abstain.

    Returns the committed integer, or ``None`` when ``value`` is within
    ``multiplier * std`` of a competing integer (ambiguous).  Non-finite
    ``value`` abstains; ``std`` must be non-negative.
    """
    if std < 0:
        raise ValueError("std must be non-negative")
    if not math.isfinite(value) or not math.isfinite(std):
        return None
    m_hat = round(value)
    competing = (m_hat - 1, m_hat + 1)
    if all(abs(value - other) > multiplier * std for other in competing):
        return m_hat
    return None
