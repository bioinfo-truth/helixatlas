from dataclasses import replace
from random import Random
import unittest

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_placed_quality import audit_placed_quality
from scripts.fragment_real_fastq import admissible_seed_quality, make_index, recruit


class SeedObservationTests(unittest.TestCase):
    def setUp(self):
        rng = Random(183008)
        reference = "".join(rng.choices("ACGT", k=650))
        self.reference_base = reference[250]
        self.alternate_base = next(base for base in "ACGT" if base != self.reference_base)
        alternate = reference[:250] + self.alternate_base + reference[251:]

        def pair(source, name, left, right):
            return PairObservation(name, source[left:left + 150], reverse_complement(source[right:right + 150]),
                                   "D" * 150, "D" * 150)

        self.seed = pair(reference, "seed", 200, 280)
        self.neighbors = (pair(alternate, "first", 215, 285), pair(alternate, "second", 240, 310))
        self.transitive = (pair(alternate, "anchor_pair", 245, 340),
                           pair(alternate, "outer_pair", 385, 445))
        self.config = GrowthConfig(overlap=38, minimum_insert=150, maximum_insert=300,
                                   minimum_start=-150, maximum_start=200)

    def test_seed_allele_is_observed_once_without_forcing_neighbor_alleles(self):
        baseline = infer_occurrences(self.seed, self.neighbors, self.config, seed_mate_offset=80)
        self.assertEqual(baseline.inference.status, "no_local_evidence")
        for compressed in (False, True):
            fit = infer_occurrences(self.seed, (*self.neighbors, self.seed), self.config, seed_mate_offset=80,
                                    compress_allocations=compressed, seed_is_observation=True)
            self.assertEqual(fit.inference.minimum_paths, 2)
            profiles = {profile for explanation in fit.inference.explanations
                        for profile in explanation.fit.allele_profiles(50)}
            self.assertEqual(profiles, {tuple(sorted(((self.reference_base, 1), (self.alternate_base, 1))))})
            self.assertEqual(fit.owners["seed"], ("seed",))
            self.assertEqual(sum(item.pair_id == "seed" for item in fit.inference.growth.observations), 1)
            support = audit_placed_quality(fit)["allele_support"][0]
            self.assertEqual(support["fixed_physical_molecules"], {self.reference_base: 1, self.alternate_base: 2})
            self.assertEqual(support["confirmed"], [self.alternate_base])
            self.assertEqual(support["provisional"], [self.reference_base])
            first = next(options for layout, options in fit.inference.growth.proofs.items()
                         if layout.molecule == "first")
            self.assertTrue(all(not (proof.anchors[0].overlap[0] <= 50 < proof.anchors[0].overlap[1])
                                for proof in first))

    def test_seed_recruitment_uses_literal_span_before_requiring_paired_layout(self):
        pool = (self.seed, *self.neighbors)
        postings = make_index(pool, 25, 10)
        context, _, _, status = recruit(self.seed, pool, postings, 25, 38, 1000, seed_is_observation=True)
        self.assertEqual(status, "bounded")
        self.assertCountEqual(context, self.neighbors)

    def test_seed_alone_does_not_create_a_neighbor_result(self):
        fit = infer_occurrences(self.seed, (self.seed,), self.config, seed_mate_offset=80, seed_is_observation=True)
        self.assertEqual(fit.inference.status, "no_local_evidence")
        with self.assertRaisesRegex(ValueError, "certified paired coordinates"):
            infer_occurrences(self.seed, self.neighbors, self.config, seed_is_observation=True)

    def test_geometry_uses_high_quality_anchors_and_keeps_full_seed_observation(self):
        seed = replace(self.seed, q1="-" + self.seed.q1[1:], q2=self.seed.q2[:-1] + "-")
        self.assertFalse(admissible_seed_quality(seed, 38, False))
        self.assertTrue(admissible_seed_quality(seed, 38, True))
        fit = infer_occurrences(seed, self.neighbors, self.config, seed_mate_offset=80, seed_is_observation=True)
        self.assertEqual(fit.inference.minimum_paths, 2)
        self.assertEqual(fit.inference.growth.observations[0], seed)
        self.assertIn((0, seed.r1[0]), fit.inference.growth.molecules[seed.pair_id].local[0].observations)

    def test_a_paired_witness_reaches_a_neighbor_with_a_mate_outside_the_seed(self):
        config = replace(self.config, maximum_start=400)
        fit = infer_occurrences(self.seed, self.transitive, config, seed_mate_offset=80,
                                compress_allocations=True, seed_is_observation=True)
        self.assertEqual(fit.inference.minimum_paths, 2)
        outer = fit.inference.growth.molecules["outer_pair"]
        self.assertEqual([layout.starts for layout in outer.local], [(185, 245)])
        witnesses = [proof for layout, proofs in fit.inference.growth.proofs.items()
                     if layout.molecule == "outer_pair" for proof in proofs]
        self.assertTrue(any(any(parent.molecule == "anchor_pair" for parent in proof.layout_choices)
                            for proof in witnesses))
