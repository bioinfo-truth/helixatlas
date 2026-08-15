"""V21 local entrance-to-exit reconstruction over V20R observations."""

from .solver import (
    CandidatePathSet,
    PairObservation,
    SolverConfig,
    generate_candidate_paths,
    observations_from_store,
    paired_path_constraints,
    reconstruct_secondary_path,
    score_secondary_candidates,
)
from .benchmark import SimulatedFragment, geometry_summary, observability, simulate_pairs
from .embedding import (
    FragmentPathletEmbedding,
    PathletFactors,
    build_fragment_pathlet_embedding,
    candidate_fragment_similarity,
    candidate_pathlet_diagnostics,
    factor_candidate_similarity,
    factorize_fragment_pathlets,
)

__all__ = [
    "PairObservation",
    "CandidatePathSet",
    "SimulatedFragment",
    "SolverConfig",
    "FragmentPathletEmbedding",
    "PathletFactors",
    "build_fragment_pathlet_embedding",
    "candidate_fragment_similarity",
    "candidate_pathlet_diagnostics",
    "factor_candidate_similarity",
    "factorize_fragment_pathlets",
    "geometry_summary",
    "generate_candidate_paths",
    "observability",
    "observations_from_store",
    "paired_path_constraints",
    "reconstruct_secondary_path",
    "score_secondary_candidates",
    "simulate_pairs",
]
__version__ = "0.1.0"
