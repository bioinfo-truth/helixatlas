from dataclasses import replace
import unittest

from scripts.fragment_context_morphology_synthetic import bridge_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_multi_seed import _swap
from scripts.fragment_real_fastq import GroupedRecruitment, make_index, recruit


class GroupedRecruitmentTests(unittest.TestCase):
    def test_high_depth_replays_same_structure_and_retains_every_physical_id(self):
        seed, fragments = bridge_fixture(58711)
        pool = tuple(replace(row, pair_id=f"{row.pair_id}_{i}") for row in fragments for i in range(100))
        grouped = GroupedRecruitment((*pool, pool[0]), 25, 10)
        sparse = GroupedRecruitment(fragments, 25, 10)
        self.assertEqual(len(grouped.rows), len(pool))
        self.assertEqual(len(grouped.representatives), 4)
        self.assertEqual(sum(map(len, grouped.postings.values())), sum(map(len, sparse.postings.values())))
        result, swapped, ambiguous, status = grouped.recruit(seed, 38, 4, seed_is_observation=True)
        self.assertEqual((result, swapped, ambiguous, status), (pool, frozenset(), 0, "bounded"))
        self.assertEqual(grouped.direct_starts(seed, 80, CONFIG), sparse.direct_starts(seed, 80, CONFIG))

    def test_seed_excludes_its_own_id_and_preserves_other_group_members(self):
        seed, fragments = bridge_fixture(58711)
        twin = replace(seed, pair_id="seed_peer")
        reversed_read = _swap(replace(fragments[0], pair_id="opposite_mate_order"))
        quality_variant = replace(fragments[0], pair_id="different_quality", q1="!" + fragments[0].q1[1:])
        pool = (seed, twin, fragments[0], reversed_read, quality_variant)
        grouped = GroupedRecruitment(pool, 25, 10)
        self.assertEqual(len(grouped.representatives), 4)
        self.assertEqual(grouped.recruit(seed, 38, 10, seed_is_observation=True),
                         recruit(seed, pool, make_index(pool, 25, 10), 25, 38, 10, seed_is_observation=True))

    def test_excluding_a_representative_only_masks_its_own_physical_id(self):
        seed, fragments = bridge_fixture(58711)
        copy = replace(fragments[0], pair_id="another_local")
        grouped = GroupedRecruitment((fragments[0], copy, *fragments[1:]), 25, 10)
        excluded = {fragments[0].pair_id}
        rebuilt = GroupedRecruitment((copy, *fragments[1:]), 25, 10)
        masked = grouped.recruit(seed, 38, 10, seed_is_observation=True, excluded_ids=excluded)
        self.assertEqual(masked, rebuilt.recruit(seed, 38, 10, seed_is_observation=True))
        self.assertIn(copy, masked[0])
        self.assertNotIn(fragments[0], masked[0])

    def test_conflicting_physical_id_raises(self):
        _, fragments = bridge_fixture(58711)
        row = fragments[0]
        with self.assertRaisesRegex(ValueError, "conflicting observations"):
            GroupedRecruitment((row, replace(row, q1="!" + row.q1[1:])), 25, 10)

    def test_dual_orientation_keeps_every_unresolved_physical_id(self):
        seed, fragments = bridge_fixture(58711)
        both = replace(fragments[0], r2=fragments[0].r1)
        peer = replace(both, pair_id="both_peer")
        grouped = GroupedRecruitment((both, peer), 25, 10)
        unresolved = []
        result = grouped.recruit(seed, 38, 10, seed_is_observation=True, unresolved_ids=unresolved)
        self.assertEqual(result, ((), frozenset(), 2, "bounded"))
        self.assertCountEqual(unresolved, (both.pair_id, peer.pair_id))
