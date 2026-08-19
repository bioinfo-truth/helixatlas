"""Bounded construction of source-disjoint overlapping pathlet-factor sets.

Pairwise read-overlap proposals are edges on physical molecule IDs.  A valid
factor set is a matching on that molecule graph and a connected component on
the possible path-interval graph.  Every maximal valid set is retained; scores
are not used to select or rank one matching over another.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass

from .path_language import (
    DNA as PATH_DNA,
    PathLanguage,
    PathletLikelihoodFactor,
    PathletLikelihoodPlugin,
    merge_constraint_opinions,
    publish_constraint_opinions,
)
from .joint_equivalence import (
    JointEquivalenceConfig,
    JointPathEquivalence,
    infer_joint_path_equivalence,
)
from .pathlet_denoise import (
    DNA,
    PathletDenoiseConfig,
    _candidate,
    _read_evidence,
    _seed_offsets,
)
from .residual_blocks import ResidualBlockConfig, _pair_model
from .repeat_generalization import collapse_exact_duplicate_families
from .solver import PairObservation


@dataclass(frozen=True)
class FactorSetConfig:
    minimum_factors_per_set: int = 2
    maximum_input_factors: int = 20
    maximum_candidate_subsets: int = 100_000
    maximum_factor_sets: int = 512
    maximum_pair_comparisons: int = 2_000
    maximum_pairwise_candidate_states: int = 100_000


@dataclass(frozen=True)
class PairwisePathletFactorDiscovery:
    factors: tuple[PathletLikelihoodFactor, ...]
    audit: dict


@dataclass(frozen=True)
class IndependentOverlappingFactorSet:
    factor_set_id: str
    factors: tuple[PathletLikelihoodFactor, ...]
    source_ids: tuple[str, ...]
    span_start: int
    span_end: int

    @property
    def factor_ids(self) -> tuple[str, ...]:
        return tuple(factor.constraint_id for factor in self.factors)

    def plugin(self) -> PathletLikelihoodPlugin:
        return PathletLikelihoodPlugin(
            plugin_id=f"{self.factor_set_id}:plugin",
            factors=self.factors,
        )

    def to_dict(self) -> dict:
        return {
            "factor_set_id": self.factor_set_id,
            "factor_ids": list(self.factor_ids),
            "source_ids": list(self.source_ids),
            "span": [self.span_start, self.span_end],
        }


@dataclass(frozen=True)
class FactorSetDiscovery:
    factor_sets: tuple[IndependentOverlappingFactorSet, ...]
    audit: dict


@dataclass(frozen=True)
class FactorSetUnionEquivalence:
    status: str
    reason: str
    alternatives: tuple[JointPathEquivalence, ...]
    factor_set_ids: tuple[str, ...]
    marginal_allowed_bases: tuple[str, ...]
    exact_sequence: str | None
    audit: dict

    def accepts(self, sequence: str) -> bool:
        return any(row.accepts(sequence) for row in self.alternatives)

    def supporting_alternative_count(self, sequence: str) -> int:
        return sum(row.accepts(sequence) for row in self.alternatives)


def _factor_span(factor: PathletLikelihoodFactor) -> tuple[int, int]:
    return (
        min(row.start_min for row in factor.alternatives),
        max(
            row.start_max + len(row.base_log_potentials)
            for row in factor.alternatives
        ),
    )


def _overlaps(first: tuple[int, int], second: tuple[int, int]) -> bool:
    return first[0] < second[1] and second[0] < first[1]


def _is_source_disjoint(
    factors: tuple[PathletLikelihoodFactor, ...],
) -> bool:
    observed = set()
    for factor in factors:
        selected = set(factor.source_ids)
        if len(selected) != len(factor.source_ids) or observed & selected:
            return False
        observed.update(selected)
    return True


def _is_interval_connected(
    factors: tuple[PathletLikelihoodFactor, ...],
) -> bool:
    spans = [_factor_span(factor) for factor in factors]
    reached = {0}
    stack = [0]
    while stack:
        selected = stack.pop()
        for index, span in enumerate(spans):
            if index not in reached and _overlaps(spans[selected], span):
                reached.add(index)
                stack.append(index)
    return len(reached) == len(factors)


def discover_pairwise_quality_pathlet_factors(
    pairs: list[PairObservation],
    major_context: str,
    path_start: int,
    path_end: int,
    denoise_config: PathletDenoiseConfig,
    set_config: FactorSetConfig | None = None,
    scope: str = "pairwise-pathlet",
) -> PairwisePathletFactorDiscovery:
    """Expose one denoise factor per molecule-pair proposal component.

    The returned factors may share source IDs and therefore are alternatives,
    not a plugin that can be applied all at once.  Exact duplicate observations
    are collapsed globally before molecule pairs are considered.
    """
    set_config = set_config or FactorSetConfig()
    if min(
        set_config.maximum_pair_comparisons,
        set_config.maximum_pairwise_candidate_states,
    ) < 1:
        raise ValueError("pairwise search bounds must be positive")
    if set(major_context) - set(DNA):
        raise ValueError("major context must contain only A/C/G/T")
    if not 0 <= path_start < path_end <= len(major_context):
        raise ValueError("path interval lies outside the major context")
    if not 0 < denoise_config.seed_kmer <= denoise_config.minimum_overlap_bases:
        raise ValueError("seed k-mer must not exceed the minimum overlap")
    molecules, duplicate_audit = collapse_exact_duplicate_families(pairs)
    pair_comparisons = math.comb(len(molecules), 2)
    if pair_comparisons > set_config.maximum_pair_comparisons:
        return PairwisePathletFactorDiscovery((), {
            "status": "resource_bound_exceeded",
            "reason": "pair_comparison_bound_exceeded",
            "pair_comparisons": pair_comparisons,
            "maximum_pair_comparisons": (
                set_config.maximum_pair_comparisons
            ),
            "factor_count": 0,
            "rank_pruning_used": False,
            "reference_candidate_count": 0,
            "duplicates": duplicate_audit,
        })

    placement_config = ResidualBlockConfig(
        expected_insert_mean=denoise_config.expected_insert_mean,
        insert_sd=denoise_config.insert_sd,
        path_edges=path_end - path_start - 20,
        maximum_alignments_per_mate=(
            denoise_config.maximum_alignments_per_mate
        ),
        maximum_insert_z=denoise_config.maximum_insert_z,
        fallback_phred=denoise_config.fallback_phred,
    )
    models = {
        pair.pair_id: _pair_model(pair, major_context, placement_config)
        for pair in molecules
    }
    geometry_counts = Counter(model["geometry"] for model in models.values())
    fragments = []
    for fragment_id, model in sorted(models.items()):
        if model["geometry"] == "non_mapping":
            continue
        reads = tuple(
            row for side in ("left", "right")
            if (
                row := _read_evidence(
                    fragment_id, model, side, denoise_config
                )
            ) is not None
        )
        if reads:
            fragments.append((fragment_id, reads))

    grouped = defaultdict(list)
    candidate_states = 0
    raw_offset_states = 0
    collapsed_offset_states = 0
    for (first_id, first_reads), (second_id, second_reads) in itertools.combinations(
        fragments, 2
    ):
        key = first_id, second_id
        seen = set()
        for first in first_reads:
            for second in second_reads:
                offsets = _seed_offsets(
                    first.sequence, second.sequence, denoise_config
                )
                raw_offset_states += len(offsets)
                equivalent = {}
                for delta, seed_votes in offsets:
                    signature = first.side, second.side, delta
                    if signature in seen:
                        continue
                    seen.add(signature)
                    selected = _candidate(
                        first,
                        second,
                        delta,
                        seed_votes,
                        major_context,
                        path_start,
                        path_end,
                        denoise_config,
                    )
                    if selected is not None:
                        potential, row = selected
                        equivalent.setdefault(potential, {
                            **row,
                            "source_ids": list(key),
                        })
                if (
                    len(equivalent)
                    > denoise_config.maximum_offsets_per_read_pair
                ):
                    return PairwisePathletFactorDiscovery((), {
                        "status": "resource_bound_exceeded",
                        "reason": "read_pair_offset_bound_exceeded",
                        "pair_comparisons": pair_comparisons,
                        "candidate_states": candidate_states,
                        "raw_offsets": len(offsets),
                        "observed_offsets": len(equivalent),
                        "maximum_offsets_per_read_pair": (
                            denoise_config.maximum_offsets_per_read_pair
                        ),
                        "factor_count": 0,
                        "rank_pruning_used": False,
                        "reference_candidate_count": 0,
                        "duplicates": duplicate_audit,
                    })
                collapsed_offset_states += len(equivalent)
                candidate_states += len(equivalent)
                if (
                    candidate_states
                    > set_config.maximum_pairwise_candidate_states
                ):
                    return PairwisePathletFactorDiscovery((), {
                        "status": "resource_bound_exceeded",
                        "reason": "pairwise_candidate_state_bound_exceeded",
                        "pair_comparisons": pair_comparisons,
                        "candidate_states": candidate_states,
                        "maximum_pairwise_candidate_states": (
                            set_config.maximum_pairwise_candidate_states
                        ),
                        "factor_count": 0,
                        "rank_pruning_used": False,
                        "reference_candidate_count": 0,
                        "duplicates": duplicate_audit,
                    })
                if equivalent:
                    grouped[key].extend(
                        (potential, equivalent[potential])
                        for potential in sorted(equivalent)
                    )

    factors = []
    for source_ids, candidates in sorted(grouped.items()):
        by_semantics = {}
        for potential, row in candidates:
            semantic = (
                potential.start_min,
                potential.start_max,
                potential.consensus_sha256,
                potential.base_event_count,
            )
            previous = by_semantics.get(semantic)
            if (
                previous is None
                or potential.log_bayes_vs_major
                > previous[0].log_bayes_vs_major
            ):
                by_semantics[semantic] = potential, row
        selected = sorted(
            by_semantics.values(),
            key=lambda item: (
                item[0].start_min,
                item[0].start_max,
                item[0].consensus_sha256,
            ),
        )
        if len(selected) > denoise_config.maximum_alternatives_per_factor:
            return PairwisePathletFactorDiscovery((), {
                "status": "resource_bound_exceeded",
                "reason": "pairwise_factor_alternative_bound_exceeded",
                "pair_comparisons": pair_comparisons,
                "candidate_states": candidate_states,
                "observed_alternatives": len(selected),
                "factor_count": 0,
                "rank_pruning_used": False,
                "reference_candidate_count": 0,
                "duplicates": duplicate_audit,
            })
        alternatives = tuple(item[0] for item in selected)
        payload = {
            "source_ids": source_ids,
            "alternatives": [item[1] for item in selected],
        }
        encoded = json.dumps(
            payload, sort_keys=True, separators=(",", ":")
        ).encode("utf-8")
        digest = hashlib.sha256(encoded).hexdigest()
        pair_payload = json.dumps(
            list(source_ids), separators=(",", ":")
        ).encode("ascii")
        pair_digest = hashlib.sha256(pair_payload).hexdigest()[:16]
        factors.append(PathletLikelihoodFactor(
            constraint_id=(
                f"{scope}:{pair_digest}:factor:{digest[:16]}"
            ),
            source_ids=source_ids,
            alternatives=alternatives,
            null_log_weight=-max(
                row.log_bayes_vs_major for row in alternatives
            ),
            payload_sha256=digest,
        ))
        if len(factors) > set_config.maximum_input_factors:
            return PairwisePathletFactorDiscovery((), {
                "status": "resource_bound_exceeded",
                "reason": "pairwise_factor_bound_exceeded",
                "pair_comparisons": pair_comparisons,
                "candidate_states": candidate_states,
                "observed_factors": len(factors),
                "maximum_input_factors": set_config.maximum_input_factors,
                "factor_count": 0,
                "rank_pruning_used": False,
                "reference_candidate_count": 0,
                "duplicates": duplicate_audit,
            })

    ordered = tuple(sorted(factors))
    return PairwisePathletFactorDiscovery(ordered, {
        "status": (
            "pairwise_factors_emitted"
            if ordered else "no_pairwise_pathlet_factor"
        ),
        "reason": None if ordered else "no_molecule_pair_passed_denoise_gates",
        "pair_comparisons": pair_comparisons,
        "positive_molecule_pairs": len(ordered),
        "candidate_states": candidate_states,
        "raw_offset_states": raw_offset_states,
        "collapsed_offset_states": collapsed_offset_states,
        "offset_equivalence_collapsed": (
            raw_offset_states - collapsed_offset_states
        ),
        "factor_count": len(ordered),
        "source_molecule_count": len(molecules),
        "rank_pruning_used": False,
        "reference_candidate_count": 0,
        "duplicates": duplicate_audit,
        "geometry_counts": dict(sorted(geometry_counts.items())),
        "placement_models_reused": True,
    })


def discover_independent_overlapping_factor_sets(
    factors: tuple[PathletLikelihoodFactor, ...],
    config: FactorSetConfig | None = None,
    scope: str = "independent-overlap",
) -> FactorSetDiscovery:
    """Enumerate every maximal source-disjoint interval-connected factor set."""
    config = config or FactorSetConfig()
    if min(
        config.minimum_factors_per_set,
        config.maximum_input_factors,
        config.maximum_candidate_subsets,
        config.maximum_factor_sets,
    ) < 1:
        raise ValueError("all factor-set bounds must be positive")
    ordered = tuple(sorted(factors))
    identifiers = [factor.constraint_id for factor in ordered]
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("factor constraint IDs must be unique")
    if len(ordered) > config.maximum_input_factors:
        return FactorSetDiscovery((), {
            "status": "resource_bound_exceeded",
            "reason": "input_factor_bound_exceeded",
            "input_factor_count": len(ordered),
            "maximum_input_factors": config.maximum_input_factors,
            "rank_pruning_used": False,
        })

    minimum = config.minimum_factors_per_set
    subset_count = sum(
        math.comb(len(ordered), size)
        for size in range(minimum, len(ordered) + 1)
    )
    if subset_count > config.maximum_candidate_subsets:
        return FactorSetDiscovery((), {
            "status": "resource_bound_exceeded",
            "reason": "candidate_subset_bound_exceeded",
            "input_factor_count": len(ordered),
            "candidate_subsets": subset_count,
            "maximum_candidate_subsets": config.maximum_candidate_subsets,
            "rank_pruning_used": False,
        })

    valid = []
    for size in range(minimum, len(ordered) + 1):
        for selected in itertools.combinations(ordered, size):
            if _is_source_disjoint(selected) and _is_interval_connected(selected):
                valid.append(selected)
    valid_ids = [frozenset(row.constraint_id for row in selected) for selected in valid]
    maximal = [
        selected
        for selected, selected_ids in zip(valid, valid_ids, strict=True)
        if not any(selected_ids < other_ids for other_ids in valid_ids)
    ]
    if len(maximal) > config.maximum_factor_sets:
        return FactorSetDiscovery((), {
            "status": "resource_bound_exceeded",
            "reason": "factor_set_bound_exceeded",
            "input_factor_count": len(ordered),
            "candidate_subsets": subset_count,
            "valid_factor_sets": len(valid),
            "maximal_factor_sets": len(maximal),
            "maximum_factor_sets": config.maximum_factor_sets,
            "rank_pruning_used": False,
        })

    output = []
    for selected in maximal:
        payload = json.dumps(
            [row.constraint_id for row in selected],
            separators=(",", ":"),
        ).encode("ascii")
        digest = hashlib.sha256(payload).hexdigest()[:16]
        spans = [_factor_span(factor) for factor in selected]
        output.append(IndependentOverlappingFactorSet(
            factor_set_id=f"{scope}:set:{digest}",
            factors=selected,
            source_ids=tuple(sorted(
                source_id
                for factor in selected
                for source_id in factor.source_ids
            )),
            span_start=min(row[0] for row in spans),
            span_end=max(row[1] for row in spans),
        ))
    output.sort(key=lambda row: row.factor_set_id)
    covered = {
        factor.constraint_id for row in output for factor in row.factors
    }
    return FactorSetDiscovery(tuple(output), {
        "status": (
            "factor_sets_emitted" if output else "no_independent_overlap_set"
        ),
        "reason": (
            None if output
            else "no_source_disjoint_interval_connected_subset_met_minimum"
        ),
        "input_factor_count": len(ordered),
        "candidate_subsets": subset_count,
        "valid_factor_sets": len(valid),
        "maximal_factor_sets": len(output),
        "covered_factor_count": len(covered),
        "uncovered_factor_ids": sorted(set(identifiers) - covered),
        "minimum_factors_per_set": minimum,
        "rank_pruning_used": False,
        "reference_candidate_count": 0,
    })


def infer_factor_set_union_equivalence(
    language: PathLanguage,
    discovery: FactorSetDiscovery,
    config: JointEquivalenceConfig | None = None,
) -> FactorSetUnionEquivalence:
    """Return the union language across alternative molecule matchings.

    Matching-specific log weights are never added: alternatives reuse the same
    observation pool and are competing explanations rather than replication.
    """
    config = config or JointEquivalenceConfig()
    if discovery.audit["status"] == "resource_bound_exceeded":
        return FactorSetUnionEquivalence(
            "resource_bound_exceeded",
            discovery.audit["reason"],
            (),
            (),
            language.allowed_bases,
            None,
            {
                "alternative_count": 0,
                "rank_pruning_used": False,
                "evidence_weights_combined_across_alternatives": False,
            },
        )
    if not discovery.factor_sets:
        return FactorSetUnionEquivalence(
            "no_independent_overlap_set",
            discovery.audit["reason"],
            (),
            (),
            language.allowed_bases,
            None,
            {
                "alternative_count": 0,
                "rank_pruning_used": False,
                "evidence_weights_combined_across_alternatives": False,
            },
        )

    alternatives = []
    state_hashes = []
    merge_audits = []
    for factor_set in discovery.factor_sets:
        opinions = publish_constraint_opinions(
            language, (factor_set.plugin(),)
        )
        selected, merge_audit = merge_constraint_opinions(language, opinions)
        plugin_audit = opinions[0].result
        if plugin_audit is None:
            raise RuntimeError("factor-set plugin did not publish an audit")
        if plugin_audit.membership_changed:
            raise RuntimeError("soft factor set changed hard language membership")
        equivalence = infer_joint_path_equivalence(selected, config)
        if equivalence.status == "resource_bound_exceeded":
            return FactorSetUnionEquivalence(
                "resource_bound_exceeded",
                equivalence.reason,
                (),
                (),
                language.allowed_bases,
                None,
                {
                    "failed_factor_set_id": factor_set.factor_set_id,
                    "alternative_count": 0,
                    "rank_pruning_used": False,
                    "evidence_weights_combined_across_alternatives": False,
                },
            )
        alternatives.append(equivalence)
        state_hashes.append(selected.state_sha256)
        merge_audits.append(merge_audit.to_dict())

    marginal = tuple(
        "".join(
            base for base in PATH_DNA
            if any(base in row.marginal_allowed_bases[position]
                   for row in alternatives)
        )
        for position in range(language.path_length)
    )
    exact_values = {row.exact_sequence for row in alternatives}
    exact = (
        next(iter(exact_values))
        if len(exact_values) == 1 and None not in exact_values
        else None
    )
    return FactorSetUnionEquivalence(
        "factor_set_union_equivalence",
        "union_of_all_maximal_source_disjoint_matching_equivalences",
        tuple(alternatives),
        tuple(row.factor_set_id for row in discovery.factor_sets),
        marginal,
        exact,
        {
            "alternative_count": len(alternatives),
            "matching_state_sha256": state_hashes,
            "plugin_merge_audits": merge_audits,
            "rank_pruning_used": False,
            "evidence_weights_combined_across_alternatives": False,
            "language_membership_unchanged": all(
                row.language_membership_sha256 == language.membership_sha256
                for row in alternatives
            ),
            "reference_candidate_count": sum(
                row.reference_candidate_count for row in alternatives
            ),
        },
    )


def infer_minimum_pair_witness_union(
    language: PathLanguage,
    factors: tuple[PathletLikelihoodFactor, ...],
    config: JointEquivalenceConfig | None = None,
    maximum_pair_witnesses: int = 2_000,
) -> FactorSetUnionEquivalence:
    """Implicit outer union over minimum two-factor independent witnesses.

    This is the non-enumerative presence boundary for a factor-set family.  It
    materializes only compatible pairs, not every maximal extension of each
    pair.  Unselected pairwise proposals are alternative comparisons over the
    same molecule pool and contribute neither extra support nor a penalty.
    """
    if maximum_pair_witnesses < 1:
        raise ValueError("maximum pair witnesses must be positive")
    config = config or JointEquivalenceConfig()
    selected = []
    for first, second in itertools.combinations(tuple(sorted(factors)), 2):
        if set(first.source_ids) & set(second.source_ids):
            continue
        if not _overlaps(_factor_span(first), _factor_span(second)):
            continue
        selected.append((first, second))
        if len(selected) > maximum_pair_witnesses:
            return FactorSetUnionEquivalence(
                "resource_bound_exceeded",
                "pair_witness_bound_exceeded",
                (),
                (),
                language.allowed_bases,
                None,
                {
                    "observed_pair_witnesses": len(selected),
                    "maximum_pair_witnesses": maximum_pair_witnesses,
                    "rank_pruning_used": False,
                    "evidence_weights_combined_across_alternatives": False,
                },
            )
    if not selected:
        return FactorSetUnionEquivalence(
            "no_independent_overlap_set",
            "no_source_disjoint_overlapping_factor_pair",
            (),
            (),
            language.allowed_bases,
            None,
            {
                "alternative_count": 0,
                "rank_pruning_used": False,
                "evidence_weights_combined_across_alternatives": False,
            },
        )

    alternatives = []
    identifiers = []
    merge_audits = []
    for first, second in selected:
        factor_ids = (first.constraint_id, second.constraint_id)
        digest = hashlib.sha256(json.dumps(
            factor_ids, separators=(",", ":")
        ).encode()).hexdigest()[:16]
        plugin = PathletLikelihoodPlugin(
            plugin_id=f"minimum-pair-witness:{digest}",
            factors=(first, second),
        )
        opinions = publish_constraint_opinions(language, (plugin,))
        selected_language, merge_audit = merge_constraint_opinions(
            language, opinions
        )
        audit = opinions[0].result
        if audit is None:
            raise RuntimeError("pair-witness plugin did not publish an audit")
        if audit.membership_changed:
            raise RuntimeError("soft pair witness changed language membership")
        equivalence = infer_joint_path_equivalence(selected_language, config)
        if equivalence.status == "resource_bound_exceeded":
            return FactorSetUnionEquivalence(
                "resource_bound_exceeded",
                equivalence.reason,
                (),
                (),
                language.allowed_bases,
                None,
                {
                    "failed_factor_ids": list(factor_ids),
                    "rank_pruning_used": False,
                    "evidence_weights_combined_across_alternatives": False,
                },
            )
        alternatives.append(equivalence)
        identifiers.append(f"minimum-pair-witness:{digest}")
        merge_audits.append(merge_audit.to_dict())

    marginal = tuple(
        "".join(
            base for base in PATH_DNA
            if any(base in row.marginal_allowed_bases[position]
                   for row in alternatives)
        )
        for position in range(language.path_length)
    )
    exact_values = {row.exact_sequence for row in alternatives}
    exact = (
        next(iter(exact_values))
        if len(exact_values) == 1 and None not in exact_values
        else None
    )
    return FactorSetUnionEquivalence(
        "minimum_pair_witness_union",
        "union_of_source_disjoint_overlapping_two_factor_witnesses",
        tuple(alternatives),
        tuple(identifiers),
        marginal,
        exact,
        {
            "alternative_count": len(alternatives),
            "minimum_factors_per_witness": 2,
            "plugin_merge_audits": merge_audits,
            "all_plugin_inputs_match": all(
                row["input_state_sha256"] == language.state_sha256
                for row in merge_audits
            ),
            "all_outputs_are_input_subsets": all(
                row["output_is_input_subset"] for row in merge_audits
            ),
            "maximal_matching_extensions_materialized": False,
            "rank_pruning_used": False,
            "evidence_weights_combined_across_alternatives": False,
            "reference_candidate_count": sum(
                row.reference_candidate_count for row in alternatives
            ),
        },
    )
