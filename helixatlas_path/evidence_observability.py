"""Truth-only evaluation labels for path and biological-presence observability."""

from __future__ import annotations

from .artifact_presence import ArtifactPresenceConfig, score_artifact_aware_presence
from .benchmark import observability
from .residual_blocks import ResidualBlockConfig, score_residual_path_blocks
from .solver import PairObservation


def score_truth_evidence_observability(
    pairs: list[PairObservation],
    major_sequence: str,
    truth_sequence: str,
    left_flank: str,
    right_flank: str,
    block_config: ResidualBlockConfig,
    artifact_config: ArtifactPresenceConfig | None = None,
    *,
    kmer: int = 21,
) -> dict:
    """Label proposal- and presence-observability without exposing truth to caller.

    This function is an evaluator: it deliberately injects the known truth path
    after caller execution.  ``path_observable`` asks whether every truth edge was
    observed.  ``presence_observable`` asks whether the exact truth path would pass
    the frozen cross-fragment coordinate/read-cycle evidence rule if it had been
    proposed.  The labels must never be caller inputs.
    """
    if len(major_sequence) != len(truth_sequence):
        raise ValueError("major and truth paths must have equal length")
    edge = observability(pairs, truth_sequence, kmer)
    block = score_residual_path_blocks(
        pairs,
        major_sequence,
        [{"sequence": truth_sequence}],
        left_flank,
        right_flank,
        block_config,
    )
    artifact = score_artifact_aware_presence(block, artifact_config)
    truth_row = next(
        (row for row in artifact["rows"] if row["sequence"] == truth_sequence),
        None,
    )
    presence_observable = bool(truth_row and truth_row["artifact_eligible"])
    return {
        "evaluation_only_truth_injected": True,
        "caller_input_allowed": False,
        "path_observable": edge["all_truth_edges_observed"],
        "truth_edge_observable_fraction": edge["truth_edge_observable_fraction"],
        "presence_observable": presence_observable,
        "presence_observability_status": artifact["status"],
        "presence_observability_reason": artifact["reason"],
        "truth_block_eligible": bool(truth_row and truth_row.get("eligible")),
        "truth_artifact_eligible": presence_observable,
        "truth_supporting_fragments": (
            truth_row.get("supporting_fragments", 0) if truth_row else 0
        ),
        "truth_maximum_coordinate_fragments": (
            truth_row.get("maximum_coordinate_fragments", 0) if truth_row else 0
        ),
        "truth_replicated_event_positions": (
            truth_row.get("replicated_event_positions", []) if truth_row else []
        ),
        "truth_cycle_diverse_event_positions": (
            truth_row.get("cycle_diverse_event_positions", []) if truth_row else []
        ),
        "reference_candidate_count": 0,
    }
