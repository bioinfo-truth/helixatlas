"""Joint error-versus-minor-path explanations for local sphere bubbles.

The module publishes likelihood opinions; it never edits reads, creates a path,
or removes an unresolved event.  Multiple bubble events can share one latent
minor abundance only when an upstream sphere/path relation explicitly links them.
"""

from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class JointBubbleDenoiseConfig:
    beta_minor_alpha: float = 1.0
    beta_minor_beta: float = 9.0
    log_minor_path_prior: float = -14.0
    decision_log_margin: float = 5.0
    minimum_linked_events: int = 2
    minimum_shared_molecules: int = 2
    minimum_paired_links: int = 2
    paired_link_log_bayes: float = 1.0

    def __post_init__(self) -> None:
        if min(self.beta_minor_alpha, self.beta_minor_beta) <= 0:
            raise ValueError("beta prior parameters must be positive")
        if self.decision_log_margin <= 0:
            raise ValueError("decision margin must be positive")
        if min(
            self.minimum_linked_events,
            self.minimum_shared_molecules,
            self.minimum_paired_links,
        ) < 1:
            raise ValueError("linkage thresholds must be positive")
        if self.paired_link_log_bayes < 0:
            raise ValueError("paired-link evidence cannot have negative weight")


@dataclass(frozen=True, order=True)
class SphereBubbleEvent:
    event_id: str
    major_support: int
    alternate_support: int
    alternate_phred: tuple[int, ...]
    source_molecule_ids: tuple[str, ...]

    def __post_init__(self) -> None:
        if self.major_support < 0 or self.alternate_support < 1:
            raise ValueError("bubble support counts are invalid")
        if len(self.alternate_phred) != self.alternate_support:
            raise ValueError("one alternate Phred value is required per observation")
        if len(set(self.source_molecule_ids)) != len(self.source_molecule_ids):
            raise ValueError("source molecule IDs must be unique")
        if len(self.source_molecule_ids) != self.alternate_support:
            raise ValueError("alternate support must count independent molecules")
        if any(not 0 <= value <= 93 for value in self.alternate_phred):
            raise ValueError("Phred values must lie in [0, 93]")


@dataclass(frozen=True, order=True)
class SphereBubblePathRelation:
    relation_id: str
    event_ids: tuple[str, ...]
    shared_molecule_ids: tuple[str, ...] = ()
    paired_link_count: int = 0

    def __post_init__(self) -> None:
        if len(set(self.event_ids)) != len(self.event_ids):
            raise ValueError("path-relation event IDs must be unique")
        if len(set(self.shared_molecule_ids)) != len(self.shared_molecule_ids):
            raise ValueError("shared molecule IDs must be unique")
        if self.paired_link_count < 0:
            raise ValueError("paired-link count cannot be negative")


@dataclass(frozen=True)
class BubbleDenoiseOpinion:
    event_id: str
    standalone_log_bayes_with_prior: float
    opinion: str
    supported_relation_ids: tuple[str, ...]


@dataclass(frozen=True)
class BubblePathExplanation:
    relation_id: str
    event_ids: tuple[str, ...]
    eligible_linkage: bool
    log_bayes_with_prior: float
    opinion: str
    shared_molecule_count: int
    paired_link_count: int


@dataclass(frozen=True)
class JointBubbleDenoiseResult:
    event_opinions: tuple[BubbleDenoiseOpinion, ...]
    path_explanations: tuple[BubblePathExplanation, ...]
    biological_event_ids: tuple[str, ...]
    unresolved_event_ids: tuple[str, ...]
    error_event_ids: tuple[str, ...]
    presence_supported_relation_ids: tuple[str, ...]
    output_is_input_subset: bool
    paths_created: bool
    audit: dict


def _log_choose(total: int, selected: int) -> float:
    return (
        math.lgamma(total + 1)
        - math.lgamma(selected + 1)
        - math.lgamma(total - selected + 1)
    )


def _error_log_likelihood(event: SphereBubbleEvent) -> float:
    total = event.major_support + event.alternate_support
    mean_wrong_base_probability = sum(
        10.0 ** (-quality / 10.0) / 3.0 for quality in event.alternate_phred
    ) / event.alternate_support
    probability = min(1 - 1e-12, max(1e-12, mean_wrong_base_probability))
    return (
        _log_choose(total, event.alternate_support)
        + event.alternate_support * math.log(probability)
        + event.major_support * math.log1p(-probability)
    )


def _variant_log_likelihood(
    events: tuple[SphereBubbleEvent, ...], config: JointBubbleDenoiseConfig
) -> float:
    alternate = sum(row.alternate_support for row in events)
    major = sum(row.major_support for row in events)
    combinatorial = sum(
        _log_choose(row.major_support + row.alternate_support, row.alternate_support)
        for row in events
    )
    alpha, beta = config.beta_minor_alpha, config.beta_minor_beta
    return combinatorial + (
        math.lgamma(alternate + alpha)
        + math.lgamma(major + beta)
        - math.lgamma(alternate + major + alpha + beta)
        - math.lgamma(alpha)
        - math.lgamma(beta)
        + math.lgamma(alpha + beta)
    )


def _standalone_score(
    event: SphereBubbleEvent, config: JointBubbleDenoiseConfig
) -> float:
    return (
        _variant_log_likelihood((event,), config)
        - _error_log_likelihood(event)
        + config.log_minor_path_prior
    )


def infer_joint_bubble_explanations(
    events: tuple[SphereBubbleEvent, ...],
    relations: tuple[SphereBubblePathRelation, ...],
    config: JointBubbleDenoiseConfig | None = None,
) -> JointBubbleDenoiseResult:
    """Compare error-only and linked minor-path explanations exactly."""
    config = config or JointBubbleDenoiseConfig()
    by_id = {row.event_id: row for row in events}
    if len(by_id) != len(events):
        raise ValueError("event IDs must be unique")

    explanations = []
    biological_relations = set()
    biological_events = set()
    for relation in sorted(relations):
        if not relation.event_ids or not set(relation.event_ids) <= set(by_id):
            raise ValueError("path relation references an unknown or empty event set")
        selected = tuple(by_id[event_id] for event_id in relation.event_ids)
        shared = set.intersection(
            *(set(row.source_molecule_ids) for row in selected)
        )
        declared_shared = set(relation.shared_molecule_ids)
        if not declared_shared <= shared:
            raise ValueError("declared shared molecules do not support every event")
        eligible = len(selected) >= config.minimum_linked_events and (
            len(declared_shared) >= config.minimum_shared_molecules
            or relation.paired_link_count >= config.minimum_paired_links
        )
        error_score = sum(_error_log_likelihood(row) for row in selected)
        score = (
            _variant_log_likelihood(selected, config)
            - error_score
            + config.log_minor_path_prior
            + relation.paired_link_count * config.paired_link_log_bayes
        )
        opinion = (
            "biological_path"
            if eligible and score >= config.decision_log_margin
            else "error"
            if score <= -config.decision_log_margin
            else "unresolved"
        )
        if opinion == "biological_path":
            biological_relations.add(relation.relation_id)
            biological_events.update(relation.event_ids)
        explanations.append(
            BubblePathExplanation(
                relation.relation_id,
                relation.event_ids,
                eligible,
                score,
                opinion,
                len(declared_shared),
                relation.paired_link_count,
            )
        )

    relation_ids_by_event = {
        event_id: tuple(
            sorted(
                row.relation_id
                for row in explanations
                if event_id in row.event_ids and row.opinion == "biological_path"
            )
        )
        for event_id in by_id
    }
    opinions = []
    unresolved = set()
    errors = set()
    for event in sorted(events):
        score = _standalone_score(event, config)
        if event.event_id in biological_events:
            opinion = "biological_path"
        elif score <= -config.decision_log_margin:
            opinion = "error"
            errors.add(event.event_id)
        else:
            opinion = "unresolved"
            unresolved.add(event.event_id)
        opinions.append(
            BubbleDenoiseOpinion(
                event.event_id,
                score,
                opinion,
                relation_ids_by_event[event.event_id],
            )
        )
    input_ids = set(by_id)
    classified = biological_events | unresolved | errors
    return JointBubbleDenoiseResult(
        tuple(opinions),
        tuple(explanations),
        tuple(sorted(biological_events)),
        tuple(sorted(unresolved)),
        tuple(sorted(errors)),
        tuple(sorted(biological_relations)),
        classified <= input_ids,
        False,
        {
            "status": "joint_error_path_opinions",
            "event_count": len(events),
            "relation_count": len(relations),
            "biological_relation_count": len(biological_relations),
            "error_model": "quality-calibrated same-substitution binomial",
            "minor_model": "shared-abundance beta-binomial per explicit path relation",
            "single_bubble_presence_allowed": False,
            "unresolved_events_preserved": True,
            "pair_links_create_events": False,
            "paths_created": False,
            "reference_candidate_count": 0,
            "rank_pruning_used": False,
        },
    )
