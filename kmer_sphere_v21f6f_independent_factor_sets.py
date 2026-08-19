"""Small V21f6f paired-read factor-set mechanism experiment."""

from __future__ import annotations

import hashlib
import json
import random
import resource
from pathlib import Path

from helixatlas_path import (
    FactorSetConfig,
    JointEquivalenceConfig,
    PairObservation,
    PathLanguage,
    PathletDenoiseConfig,
    PathletLikelihoodFactor,
    PathletPotential,
    discover_independent_overlapping_factor_sets,
    discover_pairwise_quality_pathlet_factors,
    measure_offset_contraction,
)
from kmer_sphere_v21b_observable_benchmark import sha256
from pilot import reverse_complement


DNA = "ACGT"
ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/102"
RESULT = Path("results/kmer_sphere_v21f6f_independent_factor_sets.json")
FROZEN_ARTIFACTS = (
    Path("results/kmer_sphere_v21f6c_quality_pathlet_denoise.json"),
    Path("docs/kmer-sphere-v21f6c-quality-pathlet-denoise-findings.md"),
    Path("results/kmer_sphere_v21f6d_joint_path_equivalence.json"),
    Path("docs/kmer-sphere-v21f6d-joint-path-equivalence-findings.md"),
    Path("results/kmer_sphere_v21f6e_offset_contraction.json"),
    Path("docs/kmer-sphere-v21f6e-offset-contraction-findings.md"),
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _materialized_panel() -> tuple[str, str, list[PairObservation]]:
    rng = random.Random(17)
    major = "".join(rng.choice(DNA) for _ in range(400))
    alternate = list(major)
    for position in (120, 122, 124, 126, 128, 130, 132, 134):
        alternate[position] = next(
            base for base in DNA if base != alternate[position]
        )
    alternate = "".join(alternate)
    pairs = []
    for index, start in enumerate((30, 40, 50, 60), 1):
        fragment = alternate[start : start + 180]
        pairs.append(PairObservation(
            f"fragment:{index}",
            fragment[:100],
            reverse_complement(fragment[-100:]),
            "I" * 100,
            "I" * 100,
        ))
    return major, alternate, pairs


def _fixed_factor(
    factor_id: str,
    source_ids: tuple[str, ...],
    start: int,
    sequence: str,
) -> PathletLikelihoodFactor:
    potential = PathletPotential(
        start_min=start,
        start_max=start,
        base_log_potentials=tuple(
            tuple(0.0 if base == selected else -8.0 for base in DNA)
            for selected in sequence
        ),
        log_bayes_vs_major=8.0 * len(sequence),
        base_event_count=len(sequence),
        maximum_cycle_window_fraction=0.25,
        consensus_sha256=hashlib.sha256(sequence.encode("ascii")).hexdigest(),
    )
    return PathletLikelihoodFactor(
        constraint_id=factor_id,
        source_ids=source_ids,
        alternatives=(potential,),
        null_log_weight=-20.0,
        payload_sha256=hashlib.sha256(
            f"{factor_id}:{source_ids}:{start}:{sequence}".encode("ascii")
        ).hexdigest(),
    )


def run() -> dict:
    frozen_before = {str(path): sha256(path) for path in FROZEN_ARTIFACTS}
    major, alternate, pairs = _materialized_panel()
    denoise_config = PathletDenoiseConfig(expected_insert_mean=180)
    set_config = FactorSetConfig()
    proposals = discover_pairwise_quality_pathlet_factors(
        pairs,
        major,
        60,
        220,
        denoise_config,
        set_config,
        "v21f6f:positive",
    )
    discovery = discover_independent_overlapping_factor_sets(
        proposals.factors, set_config, "v21f6f:positive"
    )
    reverse_proposals = discover_pairwise_quality_pathlet_factors(
        list(reversed(pairs)),
        major,
        60,
        220,
        denoise_config,
        set_config,
        "v21f6f:positive",
    )
    reverse_discovery = discover_independent_overlapping_factor_sets(
        reverse_proposals.factors, set_config, "v21f6f:positive"
    )

    truth = alternate[60:220]
    major_path = major[60:220]
    alternative_rows = []
    for selected in discovery.factor_sets:
        language, plugin_audit = selected.plugin().apply(
            PathLanguage.unconstrained(160)
        )
        diagnostic = measure_offset_contraction(
            language,
            JointEquivalenceConfig(maximum_component_log_weight_drop=2.0),
        )
        alternative_rows.append({
            **selected.to_dict(),
            "factor_count": len(selected.factors),
            "unique_source_count": len(set(selected.source_ids)),
            "truth_accepted": diagnostic.equivalence.accepts(truth),
            "major_accepted": diagnostic.equivalence.accepts(major_path),
            "standalone_state_product": diagnostic.audit[
                "standalone_state_product"
            ],
            "joint_factorized_states": diagnostic.audit[
                "joint_factorized_states"
            ],
            "contraction_ratio": diagnostic.audit[
                "joint_to_standalone_ratio"
            ],
            "contracted": diagnostic.audit["contracted"],
            "exact_sequence_emitted": (
                diagnostic.equivalence.exact_sequence is not None
            ),
            "membership_changed": plugin_audit.membership_changed,
            "rank_pruning_used": diagnostic.audit["rank_pruning_used"],
            "reference_candidate_count": (
                diagnostic.equivalence.reference_candidate_count
            ),
        })

    triangle_proposals = discover_pairwise_quality_pathlet_factors(
        pairs[:3], major, 60, 220, denoise_config, set_config,
        "v21f6f:triangle",
    )
    triangle = discover_independent_overlapping_factor_sets(
        triangle_proposals.factors, set_config, "v21f6f:triangle"
    )
    duplicate = PairObservation(
        "duplicate",
        pairs[0].r1,
        pairs[0].r2,
        pairs[0].q1,
        pairs[0].q2,
    )
    duplicate_proposals = discover_pairwise_quality_pathlet_factors(
        pairs + [duplicate], major, 60, 220, denoise_config, set_config,
        "v21f6f:duplicate",
    )
    duplicate_sets = discover_independent_overlapping_factor_sets(
        duplicate_proposals.factors, set_config, "v21f6f:duplicate"
    )

    disjoint_factors = (
        _fixed_factor("left", ("left:1", "left:2"), 0, truth[:20]),
        _fixed_factor("right", ("right:1", "right:2"), 30, truth[30:50]),
    )
    disjoint = discover_independent_overlapping_factor_sets(
        disjoint_factors, set_config, "v21f6f:disjoint"
    )
    overflow_factors = tuple(
        _fixed_factor(
            f"overflow:{index}",
            (f"o{index}:1", f"o{index}:2"),
            0,
            truth[:20],
        )
        for index in range(5)
    )
    overflow = discover_independent_overlapping_factor_sets(
        overflow_factors,
        FactorSetConfig(maximum_candidate_subsets=5),
        "v21f6f:overflow",
    )
    frozen_after = {str(path): sha256(path) for path in FROZEN_ARTIFACTS}

    checks = {
        "four_molecules_emit_six_pairwise_proposals": (
            proposals.audit["source_molecule_count"] == 4
            and proposals.audit["factor_count"] == 6
        ),
        "three_maximal_matchings_retained": len(discovery.factor_sets) == 3,
        "all_sets_two_factor_four_source": all(
            len(row["factor_ids"]) == 2
            and len(row["source_ids"]) == 4
            and row["unique_source_count"] == 4
            for row in alternative_rows
        ),
        "all_materialized_sets_retain_truth": all(
            row["truth_accepted"] for row in alternative_rows
        ),
        "factor_and_input_order_invariant": (
            proposals == reverse_proposals
            and discovery == reverse_discovery
        ),
        "three_molecule_triangle_cannot_pseudoreplicate": (
            triangle_proposals.audit["factor_count"] == 3
            and len(triangle.factor_sets) == 0
        ),
        "disjoint_intervals_emit_no_set": len(disjoint.factor_sets) == 0,
        "duplicates_collapsed_before_matching": (
            duplicate_proposals.audit["source_molecule_count"] == 4
            and duplicate_proposals.audit["duplicates"][
                "duplicate_observations_removed"
            ] == 1
            and len(duplicate_sets.factor_sets) == 3
        ),
        "resource_overflow_abstains": (
            overflow.audit["status"] == "resource_bound_exceeded"
            and overflow.audit["reason"] == "candidate_subset_bound_exceeded"
            and len(overflow.factor_sets) == 0
        ),
        "no_hard_unique_rank_or_reference_output": all(
            not row["membership_changed"]
            and not row["exact_sequence_emitted"]
            and not row["rank_pruning_used"]
            and row["reference_candidate_count"] == 0
            for row in alternative_rows
        ),
        "frozen_v21f6c_to_e_unchanged": frozen_before == frozen_after,
    }
    return {
        "schema_version": 1,
        "experiment": "v21f6f_source_disjoint_overlapping_factor_sets",
        "status": "revealed_small_mechanism_test_not_performance_estimate",
        "issue": ISSUE,
        "passed": all(checks.values()),
        "estimand": (
            "whether pairwise quality-aware read-overlap proposals can be "
            "organized into every maximal source-disjoint interval-connected "
            "factor set without molecule reuse or ranked matching selection"
        ),
        "fixed_design": {
            "physical_molecules": 4,
            "fragment_starts": [30, 40, 50, 60],
            "fragment_length": 180,
            "read_length": 100,
            "alternate_event_positions": [
                120, 122, 124, 126, 128, 130, 132, 134
            ],
            "minimum_factors_per_set": 2,
            "matching_rule": "globally unique physical molecule IDs",
            "path_rule": "connected possible sphere-path intervals",
            "selection_rule": "retain every maximal valid set; no rank",
        },
        "checks": checks,
        "positive": {
            "proposal_audit": proposals.audit,
            "factor_set_audit": discovery.audit,
            "alternatives": alternative_rows,
            "truth_sha256": hashlib.sha256(truth.encode("ascii")).hexdigest(),
            "major_sha256": hashlib.sha256(
                major_path.encode("ascii")
            ).hexdigest(),
        },
        "controls": {
            "molecule_reuse_triangle": {
                "proposal_count": triangle_proposals.audit["factor_count"],
                "factor_set_count": len(triangle.factor_sets),
                "audit": triangle.audit,
            },
            "disjoint_intervals": disjoint.audit,
            "exact_duplicate": {
                "proposal_audit": duplicate_proposals.audit,
                "factor_set_count": len(duplicate_sets.factor_sets),
            },
            "resource_overflow": overflow.audit,
        },
        "summary": {
            "pairwise_proposals": len(proposals.factors),
            "maximal_factor_sets": len(discovery.factor_sets),
            "truth_retained_sets": sum(
                row["truth_accepted"] for row in alternative_rows
            ),
            "major_retained_sets": sum(
                row["major_accepted"] for row in alternative_rows
            ),
            "contracted_sets": sum(
                row["contracted"] for row in alternative_rows
            ),
            "contraction_ratios": [
                row["contraction_ratio"] for row in alternative_rows
            ],
            "peak_rss_gib": _peak_rss_gib(),
        },
        "frozen_artifact_sha256": frozen_after,
        "boundaries": {
            "hardening": "none",
            "presence_call": "none",
            "biological_performance_claim": "none",
            "abundance": "not modeled",
            "rank_pruning": "none",
            "V21g": "sealed",
        },
        "limitations": [
            "The positive is one synthetic equal-length substitution locus.",
            (
                "Pairwise denoise is rerun for every molecule pair and the "
                "exact subset enumerator is intentionally bounded."
            ),
            (
                "Alternative matchings are preserved as separate factor-set "
                "equivalences; they are not yet unified into one outer language."
            ),
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
