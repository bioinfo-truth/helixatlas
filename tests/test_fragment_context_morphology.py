from dataclasses import replace
import unittest

from scripts.fragment_context_early import _MaskedPostings
from scripts.fragment_context_morphology import compare_context_frames, find_context_contacts
from scripts.fragment_context_morphology_synthetic import FIXTURES, bridge_fixture, paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_real_fastq import make_index, recruit


def fits(seed, neighbors):
    fit = infer_occurrences(seed, neighbors, CONFIG, compress_allocations=True, recognition_only=True,
                            seed_mate_offset=80, seed_is_observation=True)
    shape = find_context_contacts(fit, seed.pair_id, overlap=CONFIG.overlap, maximum_hops=CONFIG.maximum_hops)
    return fit, shape


class FragmentContextMorphologyTests(unittest.TestCase):
    def test_auxiliary_index_mask_matches_rebuilding_even_at_dense_postings(self):
        seed, observations = bridge_fixture(FIXTURES[0])
        base, *others = observations
        pool = tuple(replace(base, pair_id=f"replay_{i:02d}") for i in range(90)) + tuple(others)
        excluded = set(range(84))
        filtered = tuple(pair for i, pair in enumerate(pool) if i not in excluded)
        rebuilt = recruit(seed, filtered, make_index(filtered, 25, 10), 25, 38, 1000, seed_is_observation=True)
        index = _MaskedPostings(make_index(pool, 25, 10), excluded)
        masked = recruit(seed, pool, index, 25, 38, 1000, seed_is_observation=True)
        self.assertTrue(rebuilt[0])
        self.assertEqual(masked, rebuilt)

    def test_cross_context_frames_require_distinct_starts_and_keep_conflicting_frames(self):
        def context(*groups):
            return {"placement_groups": [{"physical_ids": ids, "starts": starts,
                                          "mate_order_swapped_ids": ids if swapped else ()}
                                         for ids, starts, swapped in groups]}

        near = context((("first", "same_start"), (10, 25), False), (("second",), (30, 50), False))
        alternate = context((("first", "same_start"), (76, 91), True))
        state, frames = compare_context_frames(near, alternate, length=150)
        self.assertEqual(state, "unresolved")
        self.assertEqual(len(frames[0].paired_starts), 1)
        alternate["placement_groups"].extend(context((("second",), (51, 71), True))["placement_groups"])
        state, frames = compare_context_frames(near, alternate, length=150)
        self.assertEqual(state, "paired_frame_witnessed")
        self.assertEqual([(f.direction, f.offset, len(f.paired_starts)) for f in frames], [(-1, 250, 2)])
        alternate["placement_groups"][1]["starts"] = (52, 72)
        state, frames = compare_context_frames(near, alternate, length=150)
        self.assertEqual(state, "unresolved")
        self.assertEqual({f.offset for f in frames}, {250, 251})

    def test_contact_proposals_are_invariant_to_identical_physical_coverage(self):
        for number in FIXTURES:
            with self.subTest(number=number):
                seed, neighbors = bridge_fixture(number)
                profiles = []
                for copies in (1, 4, 16):
                    pool = tuple(replace(row, pair_id=f"{row.pair_id}_{i:02d}")
                                 for row in neighbors for i in range(copies))
                    fit, shape = fits(seed, pool)
                    self.assertEqual(shape.status, "bounded_proposals")
                    self.assertEqual({name for ids in fit.owners.values() for name in ids},
                                     {"seed", *(row.pair_id for row in pool)})
                    contact, = [c for c in shape.contacts if c.paired_starts == (170, 270)]
                    self.assertCountEqual((layout.starts for layout in contact.continuation), [(325, 355), (365, 395)])
                    profiles.append(shape)
                self.assertTrue(all(profile == profiles[0] for profile in profiles))

    def test_continuous_paths_and_sparse_real_forks_retain_their_placements(self):
        for number in FIXTURES:
            with self.subTest(number=number):
                sequence, _ = sequence_fixture(number)
                seed = paired(sequence, "seed", (0, 80))
                regular = tuple(paired(sequence, f"regular_{i}", starts) for i, starts in enumerate(
                    ((15, 85), (40, 100), (65, 135), (80, 155))))
                _, same = fits(seed, regular)
                self.assertFalse(same.contacts)
                new_base = next(base for base in "ACGT" if base != sequence[50])
                alternate = sequence[:50] + new_base + sequence[51:]
                support = (paired(alternate, "sparse_1", (12, 82)), paired(alternate, "sparse_2", (20, 90)))
                original, branch = fits(seed, (*regular, *support))
                self.assertEqual(branch.status, "bounded_proposals")
                self.assertEqual({layout.starts for layout in original.inference.growth.proofs
                                  if layout.molecule.startswith("sparse_")}, {(12, 82), (20, 90)})
                solved = infer_occurrences(seed, (*regular, *support), CONFIG, compress_allocations=True,
                                           seed_mate_offset=80, seed_is_observation=True)
                self.assertEqual(solved.inference.minimum_paths, 2)
                self.assertTrue(any({sequence[50]: 1, new_base: 1} == dict(profile)
                                    for explanation in solved.inference.explanations
                                    for profile in explanation.fit.allele_profiles(50)))

    def test_ambiguous_phase_contracts_only_after_distinct_linking_starts(self):
        for number in FIXTURES:
            with self.subTest(number=number):
                source, _ = sequence_fixture(number)
                original = source[:150] + "A" + source[151:450] + "A" + source[451:]
                alternate = original[:150] + "G" + original[151:450] + "G" + original[451:]
                seed = paired(original, "seed", (200, 280))
                observations = tuple(paired(raw, f"{name}_{i}", starts)
                                     for name, raw in (("a", original), ("g", alternate))
                                     for i, starts in enumerate(((140, 210), (145, 225), (270, 360), (295, 380))))
                links = (paired(alternate, "link_1", (139, 377)), paired(alternate, "link_2", (145, 383)))
                possible = (("AA", "GG"), ("AG", "GA"))
                for present, expected in ((observations, set(possible)), ((*observations, *links), {possible[0]})):
                    result = infer_occurrences(seed, present, CONFIG, compress_allocations=True,
                                               seed_mate_offset=80, seed_is_observation=True)
                    self.assertEqual(result.inference.minimum_paths, 2)
                    self.assertEqual({phase for phase in possible for explanation in result.inference.explanations
                                      if explanation.fit.sites == (-50, 250) and explanation.fit.accepts_minimum(phase)},
                                     expected)
