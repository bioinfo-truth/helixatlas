"""Frozen V20R schema constants and coordinate rules."""

from __future__ import annotations

STORE_SCHEMA = "helixatlas.sphere-observations/1.0"
FLOW_SCHEMA = "helixatlas.sphere-flow/1.0"
IMPLEMENTATION_VERSION = "0.1.0"
MIN_K = 1
MAX_K = 31
LIBRARY_ORIENTATIONS = frozenset({"FR", "RF", "FF", "RR", "unknown"})
IUPAC = frozenset("ACGTRYSWKMBDHVNacgtryswkmbdhvn")
PAIR_SENTINEL = (1 << 64) - 1


def validate_k(k: int) -> None:
    if isinstance(k, bool) or not isinstance(k, int) or not MIN_K <= k <= MAX_K:
        raise ValueError(f"k must be an integer in [{MIN_K}, {MAX_K}]")
