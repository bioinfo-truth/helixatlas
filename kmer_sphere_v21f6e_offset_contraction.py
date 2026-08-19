"""Small fully enumerable V21f6e offset-contraction mechanism study."""

from __future__ import annotations

import hashlib
import itertools
import json
import random
import resource
from pathlib import Path

from helixatlas_path import (
    JointEquivalenceConfig,
    PathLanguage,
    PathletLikelihoodFactor,
    PathletLikelihoodPlugin,
    PathletPotential,
    measure_offset_contraction,
)
from kmer_sphere_v21b_observable_benchmark import sha256


DNA = "ACGT"
ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/100"
RESULT = Path("results/kmer_sphere_v21f6e_offset_contraction.json")
FROZEN_ARTIFACTS = (
    Path("results/kmer_sphere_v21f6d_joint_path_equivalence.json"),
    Path("docs/kmer-sphere-v21f6d-joint-path-equivalence-findings.md"),
)


def _peak_rss_gib() -> float:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / 1024**3 if value > 10_000_000 else value / 1024**2


def _sequence(seed: int, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice(DNA) for _ in range(length))


def _potential(start_min: int, start_max: int, sequence: str) -> PathletPotential:
    return PathletPotential(
        start_min=start_min,
        start_max=start_max,
        base_log_potentials=tuple(
            tuple(0.0 if base == selected else -8.0 for base in DNA)
            for selected in sequence
        ),
        log_bayes_vs_major=8.0 * len(sequence),
        base_event_count=len(sequence),
        maximum_cycle_window_fraction=0.25,
        consensus_sha256=hashlib.sha256(sequence.encode("ascii")).hexdigest(),
    )


def _factor(
    factor_id: str,
    source_id: str,
    start_min: int,
    start_max: int,
    sequence: str,
) -> PathletLikelihoodFactor:
    return PathletLikelihoodFactor(
        constraint_id=factor_id,
        source_ids=(source_id,),
        alternatives=(_potential(start_min, start_max, sequence),),
        null_log_weight=-20.0,
        payload_sha256=hashlib.sha256(
            f"{factor_id}:{source_id}:{start_min}:{start_max}:{sequence}".encode()
        ).hexdigest(),
    )


def _language(
    path_length: int,
    factors: tuple[PathletLikelihoodFactor, ...],
) -> PathLanguage:
    language, _ = PathletLikelihoodPlugin(
        "v21f6e:controlled-factors", factors
    ).apply(PathLanguage.unconstrained(path_length))
    return language


def _overlapping_factors(truth: str) -> tuple[PathletLikelihoodFactor, ...]:
    return (
        _factor("left", "molecule:left", 4, 8, truth[4:22]),
        _factor("right", "molecule:right", 12, 16, truth[16:34]),
    )


def _case(
    case_id: str,
    sequence_type: str,
    truth: str,
    factors: tuple[PathletLikelihoodFactor, ...],
    donor: str | None = None,
) -> dict:
    config = JointEquivalenceConfig(maximum_component_log_weight_drop=2.0)
    language = _language(len(truth), factors)
    forward = measure_offset_contraction(language, config)
    reversed_language = _language(len(truth), tuple(reversed(factors)))
    reverse = measure_offset_contraction(reversed_language, config)
    equivalence = forward.equivalence
    return {
        "case_id": case_id,
        "sequence_type": sequence_type,
        "path_length": len(truth),
        "truth_sha256": hashlib.sha256(truth.encode("ascii")).hexdigest(),
        "donor_sha256": (
            hashlib.sha256(donor.encode("ascii")).hexdigest()
            if donor is not None else None
        ),
        "factor_count": len(factors),
        "source_molecule_count": len({
            source_id for factor in factors for source_id in factor.source_ids
        }),
        "component_count": forward.audit["component_count"],
        "standalone_state_product": forward.audit[
            "standalone_state_product"
        ],
        "joint_factorized_states": forward.audit[
            "joint_factorized_states"
        ],
        "joint_to_standalone_ratio": forward.audit[
            "joint_to_standalone_ratio"
        ],
        "states_removed_by_joint_compatibility": forward.audit[
            "states_removed_by_joint_compatibility"
        ],
        "contracted": forward.audit["contracted"],
        "expanded_by_conflict": forward.audit["expanded_by_conflict"],
        "retained_null_factor_ids": sorted({
            factor_id
            for component in equivalence.components
            for factor_id in component.retained_null_factor_ids
        }),
        "truth_accepted": equivalence.accepts(truth),
        "donor_accepted": (
            equivalence.accepts(donor) if donor is not None else None
        ),
        "marginal_fixed_positions": sum(
            len(values) == 1 for values in equivalence.marginal_allowed_bases
        ),
        "exact_sequence_emitted": equivalence.exact_sequence is not None,
        "factor_order_invariant": (
            forward.audit == reverse.audit
            and equivalence.to_dict() == reverse.equivalence.to_dict()
        ),
        "rank_pruning_used": forward.audit["rank_pruning_used"],
        "reference_candidate_count": equivalence.reference_candidate_count,
        "membership_unchanged": forward.audit[
            "language_membership_unchanged"
        ],
        "state_unchanged": forward.audit["language_state_unchanged"],
    }


def _exhaustive_small_contract() -> dict:
    truth = _sequence(47, 8)
    factors = (
        _factor("small:left", "small:m1", 0, 2, truth[0:4]),
        _factor("small:right", "small:m2", 2, 4, truth[4:8]),
    )
    config = JointEquivalenceConfig(maximum_component_log_weight_drop=2.0)
    language = _language(8, factors)
    diagnostic = measure_offset_contraction(language, config)
    equivalence = diagnostic.equivalence
    optimum = equivalence.components[0].optimal_log_weight
    compared = 0
    disagreements = 0
    accepted = 0
    for values in itertools.product(DNA, repeat=8):
        sequence = "".join(values)
        expected = language.sequence_log_weight(sequence) >= (
            optimum - config.maximum_component_log_weight_drop
            - config.numerical_tolerance
        )
        observed = equivalence.accepts(sequence)
        compared += 1
        accepted += observed
        disagreements += expected != observed
    return {
        "path_length": 8,
        "sequences_compared": compared,
        "accepted_sequences": accepted,
        "membership_disagreements": disagreements,
        "passed": disagreements == 0,
    }


def run() -> dict:
    frozen_before = {str(path): sha256(path) for path in FROZEN_ARTIFACTS}
    aperiodic = _sequence(17, 40)
    period_four = "ACGT" * 10
    period_one = "A" * 40
    disjoint_truth = _sequence(23, 50)
    conflict_truth = _sequence(31, 40)
    conflict_donor = _sequence(32, 40)
    rows = [
        _case(
            "aperiodic_overlap",
            "seeded_aperiodic",
            aperiodic,
            _overlapping_factors(aperiodic),
        ),
        _case(
            "period4_overlap",
            "tandem_period_4",
            period_four,
            _overlapping_factors(period_four),
        ),
        _case(
            "period1_overlap",
            "tandem_period_1",
            period_one,
            _overlapping_factors(period_one),
        ),
        _case(
            "aperiodic_disjoint",
            "seeded_aperiodic",
            disjoint_truth,
            (
                _factor(
                    "left", "molecule:left", 4, 8,
                    disjoint_truth[4:22],
                ),
                _factor(
                    "right", "molecule:right", 26, 30,
                    disjoint_truth[26:44],
                ),
            ),
        ),
        _case(
            "incompatible_donor",
            "seeded_aperiodic_conflict",
            conflict_truth,
            (
                _factor(
                    "truth", "molecule:truth", 4, 4,
                    conflict_truth[4:22],
                ),
                _factor(
                    "donor", "molecule:donor", 12, 12,
                    conflict_donor[12:30],
                ),
            ),
            donor=conflict_donor,
        ),
    ]
    by_id = {row["case_id"]: row for row in rows}
    exhaustive = _exhaustive_small_contract()
    frozen_after = {str(path): sha256(path) for path in FROZEN_ARTIFACTS}
    checks = {
        "aperiodic_overlap_contracts_25_to_1": (
            by_id["aperiodic_overlap"]["standalone_state_product"] == 25
            and by_id["aperiodic_overlap"]["joint_factorized_states"] == 1
        ),
        "aperiodic_truth_retained": by_id["aperiodic_overlap"][
            "truth_accepted"
        ],
        "period4_retains_multiple_offsets": (
            1 < by_id["period4_overlap"]["joint_factorized_states"] < 25
        ),
        "period1_retains_all_offsets": (
            by_id["period1_overlap"]["joint_factorized_states"] == 25
            and not by_id["period1_overlap"]["contracted"]
        ),
        "disjoint_keeps_cartesian_product": (
            by_id["aperiodic_disjoint"]["component_count"] == 2
            and by_id["aperiodic_disjoint"]["joint_factorized_states"] == 25
        ),
        "conflict_retains_two_null_explanations": (
            by_id["incompatible_donor"]["expanded_by_conflict"]
            and by_id["incompatible_donor"]["joint_factorized_states"] == 2
            and set(by_id["incompatible_donor"]["retained_null_factor_ids"])
            == {"truth", "donor"}
        ),
        "no_false_unique": not any(
            row["exact_sequence_emitted"] for row in rows
        ),
        "factor_order_invariant": all(
            row["factor_order_invariant"] for row in rows
        ),
        "source_language_unchanged": all(
            row["membership_unchanged"] and row["state_unchanged"]
            for row in rows
        ),
        "no_rank_pruning": not any(row["rank_pruning_used"] for row in rows),
        "zero_reference_candidates": not any(
            row["reference_candidate_count"] for row in rows
        ),
        "exhaustive_membership_agrees": exhaustive["passed"],
        "frozen_v21f6d_unchanged": frozen_before == frozen_after,
    }
    return {
        "schema_version": 1,
        "experiment": "v21f6e_independent_overlap_offset_contraction",
        "status": "revealed_synthetic_mechanism_test_not_biological_estimate",
        "issue": ISSUE,
        "passed": all(checks.values()),
        "estimand": (
            "how much source-independent overlapping pathlet factors contract "
            "the Cartesian product of their standalone offset equivalence sets"
        ),
        "fixed_design": {
            "pathlet_bases": 18,
            "aperiodic_and_repeat_start_counts_per_factor": 5,
            "standalone_start_product": 25,
            "mismatch_log_weight": -8.0,
            "null_log_weight": -20.0,
            "maximum_component_log_weight_drop": 2.0,
            "sequence_seeds": [17, 23, 31, 32, 47],
        },
        "checks": checks,
        "cases": rows,
        "exhaustive_small_contract": exhaustive,
        "summary": {
            "cases": len(rows),
            "aperiodic_overlap_contraction_ratio": by_id[
                "aperiodic_overlap"
            ]["joint_to_standalone_ratio"],
            "period4_overlap_contraction_ratio": by_id[
                "period4_overlap"
            ]["joint_to_standalone_ratio"],
            "period1_overlap_contraction_ratio": by_id[
                "period1_overlap"
            ]["joint_to_standalone_ratio"],
            "disjoint_contraction_ratio": by_id[
                "aperiodic_disjoint"
            ]["joint_to_standalone_ratio"],
            "conflict_expansion_ratio": by_id[
                "incompatible_donor"
            ]["joint_to_standalone_ratio"],
            "false_unique": sum(
                row["exact_sequence_emitted"] for row in rows
            ),
            "peak_rss_gib": _peak_rss_gib(),
        },
        "frozen_artifact_sha256": frozen_after,
        "boundaries": {
            "hardening": "none",
            "presence_call": "none",
            "biological_performance_claim": "none",
            "rank_pruning": "none",
            "V21g": "sealed",
        },
        "limitations": [
            "All cases are synthetic equal-length path-factor contracts.",
            (
                "Factors are supplied from source-disjoint molecule groups "
                "rather than discovered as a source partition from one sample."
            ),
            (
                "Contraction depends on overlap complexity; worst-case tandem "
                "repeats remain non-identifiable by design."
            ),
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
