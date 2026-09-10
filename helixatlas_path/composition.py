"""Reference-free composition signal — strand-symmetric tetranucleotide frequency.

Tetranucleotide frequency (4-mer frequency) is the classic *genomic signature*
(Karlin et al.): species differ systematically in their short-word composition
even at low sequencing depth.  It is therefore the composition half of
MetaBAT2/CONCOCT-style binning, and the natural next signal after F4 showed that
coverage-only binning fails on a shallow, diverse metagenome (64.5% of k-mers
are singletons, so coverage carries no structure).

Contigs and reads can be on either strand, so a 4-mer and its reverse complement
are collapsed into one orientation-invariant feature: ``min(word, RC(word))``.
This leaves 136 effective dimensions: 240 non-self-complementary words pair up
into 120 canonical classes plus 16 self-complementary words, i.e.
``(4**4 + 4**2) / 2``.  The canonicalization reuses
:func:`occurrence_index.reverse_complement`, the audited strand primitive.
"""

from __future__ import annotations

from itertools import product

import numpy as np

from .occurrence_index import reverse_complement

K = 4
BASES = "ACGT"

# 256 words -> canonical index (min(word, RC(word))), built once at import.
_WORD_TO_INDEX: dict[str, int] = {}
_N_DIM = 0
for _tup in product(BASES, repeat=K):
    _word = "".join(_tup)
    _rc = reverse_complement(_word)
    _canon = _word if _word <= _rc else _rc
    if _canon not in _WORD_TO_INDEX:
        _WORD_TO_INDEX[_canon] = _N_DIM
        _N_DIM += 1


def tetranucleotide_frequency(seq: str) -> np.ndarray:
    """Strand-symmetric 4-mer frequency vector (``_N_DIM`` dims), L1-normalized.

    Non-ACGT positions (e.g. 'N') are skipped, so a window spanning a gap
    contributes fewer words; the vector is normalized by the words actually
    counted.  Returns the zero vector for an empty/too-short sequence.
    """
    counts = np.zeros(_N_DIM, dtype=float)
    total = 0
    for i in range(len(seq) - K + 1):
        idx = _WORD_TO_INDEX.get(seq[i : i + K])
        if idx is not None:
            counts[idx] += 1
            total += 1
    if total:
        counts /= total
    return counts


def tnf_distance(a: np.ndarray, b: np.ndarray) -> float:
    """Euclidean distance between two L1-normalized TNF vectors."""
    return float(np.linalg.norm(a - b))


def tnf_matrix(vectors: list[np.ndarray]) -> np.ndarray:
    """Pairwise TNF distance matrix over ``vectors``."""
    x = np.asarray(vectors)
    return np.linalg.norm(x[:, None, :] - x[None, :, :], axis=-1)
