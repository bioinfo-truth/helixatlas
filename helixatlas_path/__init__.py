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
    SpherePathFactors,
    SphereBranchProjection,
    SpherePathletGraph,
    build_fragment_pathlet_embedding,
    build_sphere_pathlet_graph,
    candidate_fragment_similarity,
    candidate_pathlet_diagnostics,
    factor_candidate_similarity,
    factor_path_continuity,
    factorize_fragment_pathlets,
    factorize_sphere_paths,
    project_sphere_branch_neighborhood,
)
from .likelihood import (
    FragmentLikelihoodConfig,
    score_candidate_fair_paths,
    score_candidate_fair_set,
)
from .shared_path import score_shared_path_chains
from .edge_audit import compare_candidate_edge_evidence
from .residual_path import ResidualPathConfig, pursue_residual_path
from .paired_residual import PairedResidualConfig, pair_condition_residual_path
from .corridor import SphereCorridorConfig, rank_sphere_path_frontier
from .repeat_state import (
    RepeatStateConfig,
    candidate_event_evidence,
    collapse_repeat_explanations,
    copy_number_posterior,
    denoise_sphere_frontier,
    find_tandem_repeat,
    repeat_flow_evidence,
)
from .repeat_generalization import (
    RepeatGeneralizationConfig,
    collapse_exact_duplicate_families,
    exact_duplicate_key,
    infer_layered_repeat_state,
)
from .residual_blocks import ResidualBlockConfig, score_residual_path_blocks
from .block_classes import rank_block_aware_classes
from .fragment_frontier import (
    FragmentFrontierConfig,
    propose_adaptive_fragment_frontier,
    propose_fragment_aware_frontier,
)
from .artifact_presence import (
    ArtifactPresenceConfig,
    assemble_component_path_set,
    score_artifact_aware_presence,
)
from .evidence_observability import score_truth_evidence_observability
from .search_certificate import SearchStabilityConfig, certify_component_search
from .reconvergence_geometry import (
    ReconvergenceGeometryConfig,
    score_reconvergence_geometry,
)
from .evidence_closure import (
    EvidenceClosureConfig,
    audit_completed_evidence_closure,
    build_observed_evidence_classes,
    certify_evidence_languages,
    certify_observed_evidence_closure,
    propose_evidence_closed_frontier,
)
from .joint_path_cover import JointPathCoverConfig, infer_minimum_joint_path_cover
from .repeat_equivalence import RepeatEquivalenceConfig, classify_repeat_equivalence
from .fragment_jackknife import (
    FragmentJackknifeConfig,
    build_fragment_error_hypothesis_class,
    resolve_fragment_error_hypothesis_class,
)
from .caller_integration import integrate_presence_and_identity
from .conditional_paths import (
    ConditionalPathConfig,
    infer_conditional_path_classes,
    sequence_is_compatible,
)
from .path_language import (
    BaseConstraintPlugin,
    BaseSetConstraint,
    ConstraintResult,
    FragmentGeometryPlugin,
    FragmentIntervalConstraint,
    LongReadConstraintPlugin,
    OrderedPathletConstraint,
    OrderedPathletPlugin,
    PairedPathletConstraintPlugin,
    PathletLikelihoodFactor,
    PathletLikelihoodPlugin,
    PathletPotential,
    PathLanguage,
    ReferencePathPlugin,
    SoftEvidencePlugin,
    apply_constraint_plugins,
    certify_plugin_order_invariance,
    plugins_from_conditional_class,
)
from .residual_pathlets import (
    ResidualPathletDiscovery,
    ResidualPathletDiscoveryConfig,
    discover_replicated_residual_pathlets,
)
from .pathlet_denoise import (
    PathletDenoiseConfig,
    PathletDenoiseDiscovery,
    discover_quality_aware_pathlet_factors,
)
from .joint_equivalence import (
    JointEquivalenceComponent,
    JointEquivalenceConfig,
    JointPathEquivalence,
    OffsetContractionDiagnostic,
    infer_joint_path_equivalence,
    measure_offset_contraction,
)
from .factor_sets import (
    FactorSetConfig,
    FactorSetDiscovery,
    IndependentOverlappingFactorSet,
    PairwisePathletFactorDiscovery,
    discover_independent_overlapping_factor_sets,
    discover_pairwise_quality_pathlet_factors,
)

__all__ = [
    "PairObservation",
    "PairedResidualConfig",
    "ResidualPathConfig",
    "RepeatStateConfig",
    "RepeatGeneralizationConfig",
    "ResidualBlockConfig",
    "CandidatePathSet",
    "SimulatedFragment",
    "SolverConfig",
    "SphereCorridorConfig",
    "FragmentPathletEmbedding",
    "FragmentLikelihoodConfig",
    "FragmentFrontierConfig",
    "ArtifactPresenceConfig",
    "SearchStabilityConfig",
    "ReconvergenceGeometryConfig",
    "EvidenceClosureConfig",
    "JointPathCoverConfig",
    "RepeatEquivalenceConfig",
    "FragmentJackknifeConfig",
    "ConditionalPathConfig",
    "PathLanguage",
    "BaseSetConstraint",
    "OrderedPathletConstraint",
    "FragmentIntervalConstraint",
    "ConstraintResult",
    "ResidualPathletDiscovery",
    "ResidualPathletDiscoveryConfig",
    "PathletDenoiseConfig",
    "PathletDenoiseDiscovery",
    "JointEquivalenceComponent",
    "JointEquivalenceConfig",
    "JointPathEquivalence",
    "OffsetContractionDiagnostic",
    "FactorSetConfig",
    "FactorSetDiscovery",
    "IndependentOverlappingFactorSet",
    "PairwisePathletFactorDiscovery",
    "BaseConstraintPlugin",
    "OrderedPathletPlugin",
    "FragmentGeometryPlugin",
    "PairedPathletConstraintPlugin",
    "PathletPotential",
    "PathletLikelihoodFactor",
    "PathletLikelihoodPlugin",
    "ReferencePathPlugin",
    "LongReadConstraintPlugin",
    "SoftEvidencePlugin",
    "PathletFactors",
    "SpherePathFactors",
    "SphereBranchProjection",
    "SpherePathletGraph",
    "build_fragment_pathlet_embedding",
    "build_sphere_pathlet_graph",
    "candidate_fragment_similarity",
    "candidate_event_evidence",
    "collapse_repeat_explanations",
    "collapse_exact_duplicate_families",
    "compare_candidate_edge_evidence",
    "copy_number_posterior",
    "candidate_pathlet_diagnostics",
    "factor_candidate_similarity",
    "factor_path_continuity",
    "factorize_fragment_pathlets",
    "factorize_sphere_paths",
    "exact_duplicate_key",
    "find_tandem_repeat",
    "infer_layered_repeat_state",
    "project_sphere_branch_neighborhood",
    "pursue_residual_path",
    "geometry_summary",
    "generate_candidate_paths",
    "observability",
    "observations_from_store",
    "paired_path_constraints",
    "pair_condition_residual_path",
    "reconstruct_secondary_path",
    "rank_sphere_path_frontier",
    "repeat_flow_evidence",
    "denoise_sphere_frontier",
    "score_secondary_candidates",
    "score_residual_path_blocks",
    "rank_block_aware_classes",
    "propose_fragment_aware_frontier",
    "propose_adaptive_fragment_frontier",
    "score_artifact_aware_presence",
    "assemble_component_path_set",
    "score_truth_evidence_observability",
    "certify_component_search",
    "score_reconvergence_geometry",
    "audit_completed_evidence_closure",
    "build_observed_evidence_classes",
    "certify_evidence_languages",
    "certify_observed_evidence_closure",
    "propose_evidence_closed_frontier",
    "infer_minimum_joint_path_cover",
    "classify_repeat_equivalence",
    "build_fragment_error_hypothesis_class",
    "resolve_fragment_error_hypothesis_class",
    "integrate_presence_and_identity",
    "infer_conditional_path_classes",
    "sequence_is_compatible",
    "apply_constraint_plugins",
    "certify_plugin_order_invariance",
    "plugins_from_conditional_class",
    "discover_replicated_residual_pathlets",
    "discover_quality_aware_pathlet_factors",
    "infer_joint_path_equivalence",
    "measure_offset_contraction",
    "discover_independent_overlapping_factor_sets",
    "discover_pairwise_quality_pathlet_factors",
    "score_candidate_fair_paths",
    "score_candidate_fair_set",
    "score_shared_path_chains",
    "simulate_pairs",
]
__version__ = "0.1.0"
