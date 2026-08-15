"""Decodable fragment-by-pathlet embeddings over observed sphere walks."""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from sklearn.decomposition import NMF
from sklearn.preprocessing import normalize

from pilot import reverse_complement

from .solver import PairObservation


@dataclass(frozen=True)
class FragmentPathletEmbedding:
    """A sparse, truth-blind embedding whose features decode to sphere walks."""

    fragment_ids: tuple[str, ...]
    vocabulary: tuple[str, ...]
    matrix: sparse.csr_matrix
    document_frequency: dict[str, int]
    inverse_document_frequency: np.ndarray
    pathlet_bases: int
    minimum_fragment_support: int
    maximum_fragment_fraction: float
    stride: int


@dataclass(frozen=True)
class PathletFactors:
    """Non-negative latent factors over decodable pathlet features."""

    fragment_membership: np.ndarray
    pathlet_weight: np.ndarray
    reconstruction_error: float
    iterations: int


def _sequence_pathlets(sequence: str, bases: int, stride: int) -> set[str]:
    if bases < 2:
        raise ValueError("pathlet_bases must be at least two")
    if stride < 1:
        raise ValueError("stride must be positive")
    return {
        sequence[start : start + bases]
        for start in range(0, len(sequence) - bases + 1, stride)
        if set(sequence[start : start + bases]) <= {"A", "C", "G", "T"}
    }


def build_fragment_pathlet_embedding(
    pairs: list[PairObservation],
    *,
    pathlet_bases: int = 41,
    minimum_fragment_support: int = 2,
    maximum_fragment_fraction: float = 1.0,
    stride: int = 1,
    deduplicate_observations: bool = True,
) -> FragmentPathletEmbedding:
    """Embed fragments as binary TF-IDF vectors of connected sphere pathlets.

    R1 and forward-oriented R2 pathlets occupy one row, so mate linkage is retained
    as feature co-occurrence.  Singleton features remain in document-frequency
    diagnostics but are excluded from the matrix by default; this prevents one base
    error, which creates many adjacent k-mers, from becoming many independent votes.
    Optionally excluding pathlets present in nearly every fragment produces a
    branch-focused residual space rather than allowing the shared backbone to
    dominate a low-rank factorization.
    """
    if minimum_fragment_support < 1:
        raise ValueError("minimum_fragment_support must be positive")
    if not 0.0 < maximum_fragment_fraction <= 1.0:
        raise ValueError("maximum_fragment_fraction must be in (0, 1]")
    rows: list[tuple[str, set[str]]] = []
    seen: set[tuple[str, str]] = set()
    for pair in pairs:
        observation = (pair.r1, pair.r2)
        if deduplicate_observations and observation in seen:
            continue
        seen.add(observation)
        tokens = _sequence_pathlets(pair.r1, pathlet_bases, stride)
        tokens |= _sequence_pathlets(reverse_complement(pair.r2), pathlet_bases, stride)
        rows.append((pair.pair_id, tokens))
    frequency: Counter[str] = Counter()
    for _, tokens in rows:
        frequency.update(tokens)
    vocabulary = tuple(
        sorted(
            token
            for token, count in frequency.items()
            if count >= minimum_fragment_support
            and count / max(1, len(rows)) <= maximum_fragment_fraction
        )
    )
    index = {token: column for column, token in enumerate(vocabulary)}
    row_indices: list[int] = []
    column_indices: list[int] = []
    values: list[float] = []
    fragment_count = len(rows)
    idf = np.asarray(
        [math.log((1 + fragment_count) / (1 + frequency[token])) + 1.0 for token in vocabulary],
        dtype=np.float64,
    )
    for row_index, (_, tokens) in enumerate(rows):
        for token in tokens:
            column = index.get(token)
            if column is not None:
                row_indices.append(row_index)
                column_indices.append(column)
                values.append(float(idf[column]))
    matrix = sparse.csr_matrix(
        (values, (row_indices, column_indices)),
        shape=(fragment_count, len(vocabulary)),
        dtype=np.float64,
    )
    if matrix.shape[1]:
        matrix = normalize(matrix, norm="l2", axis=1, copy=False).tocsr()
    return FragmentPathletEmbedding(
        fragment_ids=tuple(fragment_id for fragment_id, _ in rows),
        vocabulary=vocabulary,
        matrix=matrix,
        document_frequency=dict(frequency),
        inverse_document_frequency=idf,
        pathlet_bases=pathlet_bases,
        minimum_fragment_support=minimum_fragment_support,
        maximum_fragment_fraction=maximum_fragment_fraction,
        stride=stride,
    )


def candidate_pathlet_diagnostics(sequence: str, embedding: FragmentPathletEmbedding) -> dict[str, float | int]:
    """Measure ordered pathlet replication without using a truth or dominant path."""
    tokens = [
        sequence[start : start + embedding.pathlet_bases]
        for start in range(0, len(sequence) - embedding.pathlet_bases + 1, embedding.stride)
    ]
    supports = [embedding.document_frequency.get(token, 0) for token in tokens]
    replicated = [value >= embedding.minimum_fragment_support for value in supports]
    longest = current = 0
    for value in replicated:
        current = current + 1 if value else 0
        longest = max(longest, current)
    return {
        "pathlets": len(tokens),
        "observed_pathlet_fraction": sum(value >= 1 for value in supports) / max(1, len(supports)),
        "replicated_pathlet_fraction": sum(replicated) / max(1, len(replicated)),
        "singleton_pathlet_fraction": sum(value == 1 for value in supports) / max(1, len(supports)),
        "mean_log1p_fragment_support": sum(math.log1p(value) for value in supports) / max(1, len(supports)),
        "minimum_fragment_support": min(supports, default=0),
        "longest_replicated_run": longest,
    }


def candidate_fragment_similarity(sequence: str, embedding: FragmentPathletEmbedding) -> np.ndarray:
    """Return cosine-like fragment votes for a candidate's decodable pathlets."""
    if not embedding.vocabulary:
        return np.zeros(len(embedding.fragment_ids), dtype=np.float64)
    index = {token: column for column, token in enumerate(embedding.vocabulary)}
    columns = sorted(
        {
            index[token]
            for token in _sequence_pathlets(sequence, embedding.pathlet_bases, embedding.stride)
            if token in index
        }
    )
    if not columns:
        return np.zeros(len(embedding.fragment_ids), dtype=np.float64)
    vector = np.zeros(len(embedding.vocabulary), dtype=np.float64)
    vector[columns] = embedding.inverse_document_frequency[columns]
    norm = np.linalg.norm(vector)
    if norm:
        vector /= norm
    return np.asarray(embedding.matrix @ vector).reshape(-1)


def factorize_fragment_pathlets(
    embedding: FragmentPathletEmbedding,
    *,
    components: int = 2,
    seed: int = 2026081605,
    maximum_iterations: int = 500,
) -> PathletFactors:
    """Factor a sparse embedding without source labels or candidate sequences."""
    if components < 1:
        raise ValueError("components must be positive")
    if min(embedding.matrix.shape, default=0) < components:
        raise ValueError("embedding is too small for the requested components")
    model = NMF(
        n_components=components,
        init="nndsvda",
        solver="cd",
        beta_loss="frobenius",
        max_iter=maximum_iterations,
        random_state=seed,
    )
    membership = model.fit_transform(embedding.matrix)
    return PathletFactors(
        fragment_membership=membership,
        pathlet_weight=model.components_,
        reconstruction_error=float(model.reconstruction_err_),
        iterations=int(model.n_iter_),
    )


def factor_candidate_similarity(
    sequence: str,
    embedding: FragmentPathletEmbedding,
    factors: PathletFactors,
) -> np.ndarray:
    """Project a candidate walk onto each decodable pathlet factor."""
    if not embedding.vocabulary:
        return np.zeros(factors.pathlet_weight.shape[0], dtype=np.float64)
    index = {token: column for column, token in enumerate(embedding.vocabulary)}
    columns = {
        index[token]
        for token in _sequence_pathlets(sequence, embedding.pathlet_bases, embedding.stride)
        if token in index
    }
    vector = np.zeros(len(embedding.vocabulary), dtype=np.float64)
    if columns:
        selected = sorted(columns)
        vector[selected] = embedding.inverse_document_frequency[selected]
        vector /= max(np.linalg.norm(vector), 1e-12)
    weights = factors.pathlet_weight
    norms = np.linalg.norm(weights, axis=1)
    return (weights @ vector) / np.maximum(norms, 1e-12)
