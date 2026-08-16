"""Decodable fragment-by-pathlet embeddings over observed sphere walks."""

from __future__ import annotations

import math
import warnings
from collections import Counter
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse import csgraph
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning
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


@dataclass(frozen=True)
class SpherePathletGraph:
    """Observed oriented single-base shifts between decodable pathlets."""

    adjacency: sparse.csr_matrix
    edges: int
    weakly_connected_components: int


@dataclass(frozen=True)
class SpherePathFactors:
    """Pathlet factors regularized by observed sphere-path continuity."""

    fragment_membership: np.ndarray
    pathlet_weight: np.ndarray
    reconstruction_error: float
    graph_smoothness: float
    objective: float
    iterations: int
    converged: bool


@dataclass(frozen=True)
class SphereBranchProjection:
    """Candidate-free projection onto observed local sphere branch paths."""

    embedding: FragmentPathletEmbedding
    graph: SpherePathletGraph
    original_columns: tuple[int, ...]
    original_branch_columns: tuple[int, ...]
    radius: int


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


def build_sphere_pathlet_graph(embedding: FragmentPathletEmbedding) -> SpherePathletGraph:
    """Connect pathlets when one forward single-base sphere shift joins them.

    Construction is O(4V + E) rather than O(V^2): for each observed pathlet we
    generate its four possible successors and look them up in the vocabulary.
    Reverse-complement edges are not manufactured because the embedding already
    stores both mates in the same forward fragment orientation.
    """
    index = {token: column for column, token in enumerate(embedding.vocabulary)}
    rows: list[int] = []
    columns: list[int] = []
    for source, token in enumerate(embedding.vocabulary):
        suffix = token[1:]
        for base in "ACGT":
            target = index.get(suffix + base)
            if target is not None and target != source:
                rows.append(source)
                columns.append(target)
    adjacency = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.float64), (rows, columns)),
        shape=(len(index), len(index)),
    )
    adjacency.sum_duplicates()
    if adjacency.nnz:
        adjacency.data[:] = 1.0
    undirected = adjacency.maximum(adjacency.T).tocsr()
    components = (
        int(csgraph.connected_components(undirected, directed=False, return_labels=False))
        if undirected.shape[0]
        else 0
    )
    return SpherePathletGraph(
        adjacency=adjacency,
        edges=int(adjacency.nnz),
        weakly_connected_components=components,
    )


def project_sphere_branch_neighborhood(
    embedding: FragmentPathletEmbedding,
    graph: SpherePathletGraph | None = None,
    *,
    radius: int = 20,
) -> SphereBranchProjection:
    """Project fragments onto pathlets near observed sphere bifurcations.

    Seeds are pathlets with directed in-degree or out-degree greater than one.
    An undirected radius is used only to collect both sides of the local bubble;
    the returned graph preserves the original shift direction.  No candidate,
    coordinate, source label, or truth sequence participates in the projection.
    """
    if radius < 0:
        raise ValueError("radius must be non-negative")
    graph = graph or build_sphere_pathlet_graph(embedding)
    if graph.adjacency.shape != (embedding.matrix.shape[1], embedding.matrix.shape[1]):
        raise ValueError("pathlet graph does not match the embedding vocabulary")
    adjacency = graph.adjacency
    in_degree = np.asarray(adjacency.sum(axis=0)).reshape(-1)
    out_degree = np.asarray(adjacency.sum(axis=1)).reshape(-1)
    branches = np.flatnonzero((in_degree > 1) | (out_degree > 1))
    selected_mask = np.zeros(adjacency.shape[0], dtype=bool)
    selected_mask[branches] = True
    frontier = branches
    undirected = adjacency.maximum(adjacency.T).tocsr()
    for _ in range(radius):
        if not len(frontier):
            break
        neighbors = np.unique(undirected[frontier].indices)
        frontier = neighbors[~selected_mask[neighbors]]
        selected_mask[frontier] = True
    columns = np.flatnonzero(selected_mask)
    projected_embedding = FragmentPathletEmbedding(
        fragment_ids=embedding.fragment_ids,
        vocabulary=tuple(embedding.vocabulary[column] for column in columns),
        matrix=embedding.matrix[:, columns].tocsr(),
        document_frequency=embedding.document_frequency,
        inverse_document_frequency=embedding.inverse_document_frequency[columns],
        pathlet_bases=embedding.pathlet_bases,
        minimum_fragment_support=embedding.minimum_fragment_support,
        maximum_fragment_fraction=embedding.maximum_fragment_fraction,
        stride=embedding.stride,
    )
    projected_adjacency = adjacency[columns][:, columns].tocsr()
    projected_undirected = projected_adjacency.maximum(projected_adjacency.T).tocsr()
    components = (
        int(csgraph.connected_components(projected_undirected, directed=False, return_labels=False))
        if projected_undirected.shape[0]
        else 0
    )
    projected_graph = SpherePathletGraph(
        adjacency=projected_adjacency,
        edges=int(projected_adjacency.nnz),
        weakly_connected_components=components,
    )
    return SphereBranchProjection(
        embedding=projected_embedding,
        graph=projected_graph,
        original_columns=tuple(int(column) for column in columns),
        original_branch_columns=tuple(int(column) for column in branches),
        radius=radius,
    )


def _sparse_reconstruction_squared(
    matrix: sparse.csr_matrix,
    membership: np.ndarray,
    weights: np.ndarray,
) -> float:
    matrix_squared = float(matrix.multiply(matrix).sum())
    cross = float(np.sum(membership * np.asarray(matrix @ weights.T)))
    model_squared = float(np.sum((membership.T @ membership) * (weights @ weights.T)))
    return max(0.0, matrix_squared - 2.0 * cross + model_squared)


def _graph_smoothness(weights: np.ndarray, adjacency: sparse.csr_matrix) -> float:
    symmetric = adjacency.maximum(adjacency.T).tocsr()
    if not symmetric.nnz:
        return 0.0
    degree = np.asarray(symmetric.sum(axis=1)).reshape(-1)
    return max(
        0.0,
        float(np.sum((weights * weights) * degree[None, :]) - np.sum(weights * (weights @ symmetric))),
    )


def _fix_factor_scale(membership: np.ndarray, weights: np.ndarray) -> None:
    """Fix NMF scale ambiguity so the graph penalty cannot shrink trivially."""
    scales = np.maximum(np.linalg.norm(membership, axis=0), 1e-12)
    membership /= scales[None, :]
    weights *= scales[:, None]


def factorize_sphere_paths(
    embedding: FragmentPathletEmbedding,
    graph: SpherePathletGraph | None = None,
    *,
    components: int = 2,
    graph_weight: float = 0.1,
    seed: int = 2026081605,
    maximum_iterations: int = 500,
    tolerance: float = 1e-5,
) -> SpherePathFactors:
    """Graph-regularized NMF over explicit sphere-pathlet shifts.

    The objective is ``||X-WH||² + graph_weight * Tr(H L Hᵀ)``.  Its
    multiplicative update couples adjacent pathlets without using source labels,
    genome coordinates, candidate sequences, or truth paths.  ``W`` retains one
    row per paired fragment; each row therefore joins distant mate-local paths.
    """
    if components < 1:
        raise ValueError("components must be positive")
    if graph_weight < 0:
        raise ValueError("graph_weight must be non-negative")
    if maximum_iterations < 1:
        raise ValueError("maximum_iterations must be positive")
    if tolerance <= 0:
        raise ValueError("tolerance must be positive")
    if min(embedding.matrix.shape, default=0) < components:
        raise ValueError("embedding is too small for the requested components")
    graph = graph or build_sphere_pathlet_graph(embedding)
    if graph.adjacency.shape != (embedding.matrix.shape[1], embedding.matrix.shape[1]):
        raise ValueError("pathlet graph does not match the embedding vocabulary")

    initialization = NMF(
        n_components=components,
        init="nndsvda",
        solver="mu",
        beta_loss="frobenius",
        max_iter=min(100, maximum_iterations),
        random_state=seed,
        tol=max(tolerance, 1e-4),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        warnings.simplefilter("ignore", RuntimeWarning)
        membership = np.maximum(initialization.fit_transform(embedding.matrix), 1e-12)
    weights = np.maximum(initialization.components_.copy(), 1e-12)
    _fix_factor_scale(membership, weights)
    symmetric = graph.adjacency.maximum(graph.adjacency.T).tocsr()
    degree = np.asarray(symmetric.sum(axis=1)).reshape(-1)
    epsilon = 1e-12
    previous_objective: float | None = None
    converged = False
    completed = 0
    check_every = 10

    for iteration in range(1, maximum_iterations + 1):
        numerator_w = np.asarray(embedding.matrix @ weights.T)
        denominator_w = membership @ (weights @ weights.T)
        membership *= numerator_w / np.maximum(denominator_w, epsilon)
        membership = np.maximum(membership, epsilon)

        numerator_h = np.asarray(embedding.matrix.T @ membership).T
        if graph_weight and symmetric.nnz:
            numerator_h += graph_weight * np.asarray(weights @ symmetric)
        denominator_h = (membership.T @ membership) @ weights
        if graph_weight and symmetric.nnz:
            denominator_h += graph_weight * weights * degree[None, :]
        weights *= numerator_h / np.maximum(denominator_h, epsilon)
        weights = np.maximum(weights, epsilon)
        _fix_factor_scale(membership, weights)
        completed = iteration

        if iteration % check_every == 0 or iteration == maximum_iterations:
            reconstruction_squared = _sparse_reconstruction_squared(
                embedding.matrix, membership, weights
            )
            smoothness = _graph_smoothness(weights, graph.adjacency)
            objective = reconstruction_squared + graph_weight * smoothness
            if previous_objective is not None:
                relative_change = abs(previous_objective - objective) / max(previous_objective, epsilon)
                if relative_change < tolerance:
                    converged = True
                    break
            previous_objective = objective

    reconstruction_squared = _sparse_reconstruction_squared(embedding.matrix, membership, weights)
    smoothness = _graph_smoothness(weights, graph.adjacency)
    return SpherePathFactors(
        fragment_membership=membership,
        pathlet_weight=weights,
        reconstruction_error=math.sqrt(reconstruction_squared),
        graph_smoothness=smoothness,
        objective=reconstruction_squared + graph_weight * smoothness,
        iterations=completed,
        converged=converged,
    )


def factor_path_continuity(
    factors: PathletFactors | SpherePathFactors,
    graph: SpherePathletGraph,
    *,
    top_fraction: float = 0.10,
) -> list[dict[str, float | int]]:
    """Report how much of each factor's strongest mass lies on one sphere path."""
    if not 0.0 < top_fraction <= 1.0:
        raise ValueError("top_fraction must be in (0, 1]")
    if factors.pathlet_weight.shape[1] != graph.adjacency.shape[0]:
        raise ValueError("pathlet graph does not match factor weights")
    symmetric = graph.adjacency.maximum(graph.adjacency.T).tocsr()
    output = []
    for weights in factors.pathlet_weight:
        selected_count = max(1, int(math.ceil(len(weights) * top_fraction)))
        selected = np.argpartition(weights, -selected_count)[-selected_count:]
        subgraph = symmetric[selected][:, selected]
        component_count, labels = csgraph.connected_components(
            subgraph, directed=False, return_labels=True
        )
        sizes = np.bincount(labels, minlength=component_count)
        output.append(
            {
                "selected_pathlets": selected_count,
                "connected_components": int(component_count),
                "largest_component_fraction": float(np.max(sizes) / selected_count),
                "directed_shift_edges": int(graph.adjacency[selected][:, selected].nnz),
            }
        )
    return output


def factor_candidate_similarity(
    sequence: str,
    embedding: FragmentPathletEmbedding,
    factors: PathletFactors | SpherePathFactors,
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
