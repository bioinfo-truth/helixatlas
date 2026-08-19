from __future__ import annotations

import random
import unittest

from helixatlas_path import (
    FactorSetConfig,
    PairObservation,
    PathletDenoiseConfig,
    PathLanguage,
    PathletLikelihoodFactor,
    PathletPotential,
    discover_independent_overlapping_factor_sets,
    discover_pairwise_quality_pathlet_factors,
    infer_factor_set_union_equivalence,
    infer_minimum_pair_witness_union,
)
from pilot import reverse_complement


DNA = "ACGT"


def _factor(
    factor_id: str,
    source_ids: tuple[str, ...],
    start: int,
    end: int,
) -> PathletLikelihoodFactor:
    sequence = "ACGT" * ((end - start + 3) // 4)
    sequence = sequence[: end - start]
    potential = PathletPotential(
        start_min=start,
        start_max=start,
        base_log_potentials=tuple(
            tuple(0.0 if base == selected else -8.0 for base in DNA)
            for selected in sequence
        ),
        log_bayes_vs_major=20.0,
        base_event_count=4,
        maximum_cycle_window_fraction=0.25,
        consensus_sha256=f"consensus:{factor_id}",
    )
    return PathletLikelihoodFactor(
        constraint_id=factor_id,
        source_ids=source_ids,
        alternatives=(potential,),
        null_log_weight=-20.0,
        payload_sha256=f"payload:{factor_id}",
    )


class IndependentOverlappingFactorSetTests(unittest.TestCase):
    def test_source_disjoint_connected_chain_forms_one_maximal_set(self) -> None:
        factors = (
            _factor("a", ("m1", "m2"), 0, 20),
            _factor("b", ("m3", "m4"), 15, 35),
            _factor("c", ("m5", "m6"), 30, 50),
        )

        result = discover_independent_overlapping_factor_sets(factors)

        self.assertEqual(result.audit["status"], "factor_sets_emitted")
        self.assertEqual(len(result.factor_sets), 1)
        self.assertEqual(result.factor_sets[0].factor_ids, ("a", "b", "c"))
        self.assertEqual(len(set(result.factor_sets[0].source_ids)), 6)

    def test_all_maximal_matching_alternatives_are_retained(self) -> None:
        factors = tuple(
            _factor(f"{left}{right}", (left, right), 0, 20)
            for left, right in (
                ("a", "b"), ("a", "c"), ("a", "d"),
                ("b", "c"), ("b", "d"), ("c", "d"),
            )
        )

        forward = discover_independent_overlapping_factor_sets(factors)
        reverse = discover_independent_overlapping_factor_sets(
            tuple(reversed(factors))
        )

        observed = {row.factor_ids for row in forward.factor_sets}
        self.assertEqual(observed, {
            ("ab", "cd"), ("ac", "bd"), ("ad", "bc")
        })
        self.assertEqual(forward, reverse)
        self.assertFalse(forward.audit["rank_pruning_used"])

        union = infer_factor_set_union_equivalence(
            PathLanguage.unconstrained(20), forward
        )
        self.assertEqual(union.status, "factor_set_union_equivalence")
        self.assertEqual(len(union.alternatives), 3)
        self.assertFalse(
            union.audit["evidence_weights_combined_across_alternatives"]
        )
        self.assertEqual(union.exact_sequence, "ACGT" * 5)

        implicit = infer_minimum_pair_witness_union(
            PathLanguage.unconstrained(20), factors
        )
        self.assertEqual(implicit.status, "minimum_pair_witness_union")
        self.assertEqual(len(implicit.alternatives), 3)
        self.assertFalse(
            implicit.audit["maximal_matching_extensions_materialized"]
        )

    def test_three_molecule_triangle_and_disjoint_intervals_emit_none(self) -> None:
        triangle = tuple(
            _factor(f"{left}{right}", (left, right), 0, 20)
            for left, right in (("a", "b"), ("a", "c"), ("b", "c"))
        )
        disjoint = (
            _factor("left", ("a", "b"), 0, 20),
            _factor("right", ("c", "d"), 25, 45),
        )

        self.assertFalse(
            discover_independent_overlapping_factor_sets(triangle).factor_sets
        )
        self.assertFalse(
            discover_independent_overlapping_factor_sets(disjoint).factor_sets
        )

    def test_subset_overflow_abstains_without_rank_truncation(self) -> None:
        factors = tuple(
            _factor(str(index), (f"a{index}", f"b{index}"), 0, 20)
            for index in range(5)
        )
        result = discover_independent_overlapping_factor_sets(
            factors, FactorSetConfig(maximum_candidate_subsets=5)
        )

        self.assertEqual(result.audit["status"], "resource_bound_exceeded")
        self.assertEqual(result.audit["reason"], "candidate_subset_bound_exceeded")
        self.assertFalse(result.audit["rank_pruning_used"])
        self.assertFalse(result.factor_sets)


class PairwiseReadProposalTests(unittest.TestCase):
    def setUp(self) -> None:
        rng = random.Random(17)
        self.major = "".join(rng.choice(DNA) for _ in range(400))
        alternate = list(self.major)
        for position in (120, 122, 124, 126, 128, 130, 132, 134):
            alternate[position] = next(
                base for base in DNA if base != alternate[position]
            )
        self.alternate = "".join(alternate)

    @staticmethod
    def _pair(pair_id: str, sequence: str, start: int) -> PairObservation:
        fragment = sequence[start : start + 180]
        return PairObservation(
            pair_id,
            fragment[:100],
            reverse_complement(fragment[-100:]),
            "I" * 100,
            "I" * 100,
        )

    def test_four_materialized_molecules_produce_independent_sets(self) -> None:
        pairs = [
            self._pair(f"fragment:{index}", self.alternate, start)
            for index, start in enumerate((30, 40, 50, 60), 1)
        ]
        config = PathletDenoiseConfig(expected_insert_mean=180)

        proposals = discover_pairwise_quality_pathlet_factors(
            pairs, self.major, 60, 220, config, scope="test"
        )
        sets = discover_independent_overlapping_factor_sets(proposals.factors)

        self.assertEqual(proposals.audit["factor_count"], 6)
        self.assertEqual(len(sets.factor_sets), 3)
        for selected in sets.factor_sets:
            self.assertEqual(len(selected.factors), 2)
            self.assertEqual(len(selected.source_ids), 4)
            self.assertEqual(len(set(selected.source_ids)), 4)

    def test_exact_duplicate_is_collapsed_before_pairwise_generation(self) -> None:
        first = self._pair("first", self.alternate, 30)
        duplicate = PairObservation(
            "duplicate", first.r1, first.r2, first.q1, first.q2
        )
        second = self._pair("second", self.alternate, 40)

        proposals = discover_pairwise_quality_pathlet_factors(
            [first, duplicate, second],
            self.major,
            60,
            220,
            PathletDenoiseConfig(expected_insert_mean=180),
        )

        self.assertEqual(proposals.audit["source_molecule_count"], 2)
        self.assertEqual(
            proposals.audit["duplicates"]["duplicate_observations_removed"], 1
        )
        self.assertEqual(proposals.audit["factor_count"], 1)

    def test_global_pairwise_state_overflow_abstains(self) -> None:
        pairs = [
            self._pair(f"fragment:{index}", self.alternate, start)
            for index, start in enumerate((30, 40, 50), 1)
        ]

        proposals = discover_pairwise_quality_pathlet_factors(
            pairs,
            self.major,
            60,
            220,
            PathletDenoiseConfig(expected_insert_mean=180),
            FactorSetConfig(maximum_pairwise_candidate_states=1),
        )

        self.assertEqual(proposals.audit["status"], "resource_bound_exceeded")
        self.assertEqual(
            proposals.audit["reason"],
            "pairwise_candidate_state_bound_exceeded",
        )
        self.assertFalse(proposals.factors)


if __name__ == "__main__":
    unittest.main()
