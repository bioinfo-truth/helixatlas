import unittest
from random import Random

from scripts.fragment_proof_family import PlacementFamily, bounded_family


class PlacementFamilyTests(unittest.TestCase):
    def test_row_masks_agree_with_explicit_subset_queries(self):
        rng = Random(240913)
        labels = tuple(range(12))
        for i in range(100):
            prior = {frozenset(rng.sample(labels, rng.randint(1, 5))) for _ in range(i % 20)}
            if i % 10 == 1:
                prior.add(frozenset())
            rights = [set(rng.sample(labels, rng.randrange(7))) for _ in range(i % 24)]
            by_label = {x: sum(1 << j for j, r in enumerate(rights) if x in r) for x in labels}
            mask = PlacementFamily(prior, lambda: None).matching_rows(by_label, (1 << len(rights))-1, lambda: None)
            for _ in range(8):
                left = set(rng.sample(labels, rng.randrange(7)))
                expected = sum(1 << j for j, r in enumerate(rights) if any(p <= left | r for p in prior))
                self.assertEqual(mask(left), expected)

    def test_only_observed_substitutions_pass(self):
        keys = [frozenset(('common', a, b)) for a, b in [('A','C'),('A','D'),('B','D')]]
        family = PlacementFamily(keys, lambda: None)
        mask = family.matching_rows({'C':1, 'D':2}, 3, lambda: None)
        self.assertEqual(mask({'common','A'}), 3)
        self.assertEqual(mask({'common','B'}), 2)
        self.assertEqual(mask({'A','B'}), 0)
        self.assertFalse(bounded_family([frozenset(range(129))], 1))
