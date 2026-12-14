from dataclasses import replace
from random import Random
import unittest

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_multi_seed import _swap
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_placed_quality import audit_placed_quality
from scripts.fragment_real_fastq import direct_seed_starts, make_index


class PlacedQualityTests(unittest.TestCase):
    def setUp(self):
        rng = Random(180001)
        genome = "".join(rng.choices("ACGT", k=600))
        self.reference = genome[180]
        self.alternate = next(base for base in "ACGT" if base != self.reference)

        def pair(name, left, right, *, alternate=False, phred=35):
            r1 = genome[left:left + 150]
            q1 = "D" * 150
            if alternate:
                site = 180 - left
                r1 = r1[:site] + self.alternate + r1[site + 1:]
                q1 = q1[:site] + chr(33 + phred) + q1[site + 1:]
            return PairObservation(name, r1, reverse_complement(genome[right:right + 150]), q1, "D" * 150)

        self.pair = pair
        self.seed = pair("seed", 210, 270)
        self.good = (pair("good1", 110, 235), pair("good2", 125, 240))
        self.config = GrowthConfig(overlap=38, minimum_insert=150, maximum_insert=300,
                                   minimum_start=-150, maximum_start=200)

    def fit(self, rows):
        return infer_occurrences(self.seed, rows, self.config, compress_allocations=True, seed_mate_offset=60)

    def test_low_quality_conflict_masks_only_emission(self):
        fit = self.fit((*self.good, self.pair("low", 100, 225, alternate=True, phred=12)))
        self.assertEqual(fit.inference.minimum_paths, 2)
        self.assertEqual(fit.inference.growth.molecules["low"].local[0].starts, (-110, 15))
        audit = audit_placed_quality(fit)
        self.assertEqual(audit["minimum_local_paths"], 1)
        self.assertEqual(audit["masked_calls"][0]["physical_ids"], ("low",))
        self.assertEqual(audit["allele_support"][0]["confirmed"], [self.reference])
        self.assertIn((-30, self.alternate), fit.inference.growth.molecules["low"].local[0].observations)

    def test_repeat_start_keeps_conflict_unresolved(self):
        first = self.good[0]
        fit = self.fit((first, replace(first, pair_id="duplicate_start"),
                        self.pair("low", 100, 225, alternate=True, phred=12)))
        audit = audit_placed_quality(fit)
        self.assertEqual(audit["allele_support"][0]["confirmed"], [])
        self.assertEqual(audit["masked_calls"], [])
        self.assertEqual(audit["minimum_local_paths"], 2)

    def test_high_quality_rare_branch_is_retained_and_confirmed_by_second_start(self):
        high = self.pair("high", 100, 225, alternate=True)
        single = audit_placed_quality(self.fit((*self.good, high)))
        independent = self.pair("independent", 105, 228, alternate=True)
        corroborated = audit_placed_quality(self.fit((*self.good, high, independent)))
        self.assertEqual(single["minimum_local_paths"], 2)
        self.assertEqual(single["allele_support"][0]["confirmed"], [self.reference])
        self.assertEqual(corroborated["minimum_local_paths"], 2)
        self.assertCountEqual(corroborated["allele_support"][0]["confirmed"], [self.reference, self.alternate])

    def test_low_quality_repeated_conflict_retains_provisional_branch(self):
        first = self.pair("low1", 100, 225, alternate=True, phred=12)
        second = self.pair("low2", 105, 228, alternate=True, phred=12)
        audit = audit_placed_quality(self.fit((*self.good, first, second)))
        self.assertEqual(audit["minimum_local_paths"], 2)
        self.assertEqual(audit["allele_support"][0]["provisional"], [self.alternate])
        self.assertEqual(audit["masked_calls"], [])

    def test_seed_screen_merges_duplicate_starts_and_orients_mates(self):
        first, second = self.good
        pool = (self.seed, first, replace(first, pair_id="duplicate"), _swap(second))
        index = make_index(pool, 25, 10)
        observed = direct_seed_starts(self.seed, 60, pool, index, 25, self.config)
        self.assertEqual(observed, {(-100, 25), (-85, 30)})
