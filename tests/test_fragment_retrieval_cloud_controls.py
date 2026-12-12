import unittest
from collections import Counter
from itertools import product

from scripts import fragment_retrieval_cloud_controls as c


class SyntheticRetrievalTruth(unittest.TestCase):
    def test_small_and_deep_preserve_both_raw_sparse_starts(self):
        for case, total, distinct in (
            ("small_16", 19, 19),
            ("rich_1089", 1092, 1092),
            ("deep_200000", 200000, 1092),
            ("foreign_1089", 1107, 1107),
        ):
            with self.subTest(case=case):
                refs, seed, groups = c.panel(case)
                self.assertEqual(sum(g.copies for g in groups), total)
                self.assertEqual(len(groups), distinct)
                sparse = [g for g in groups if g.origin == "G"]
                self.assertEqual(
                    {(g.starts, g.copies) for g in sparse}, {((49, 134), 1), ((61, 148), 1)}
                )
                for g in sparse:
                    self.assertEqual(
                        c.placed(refs, g, 56), [(g.starts[0] - 56, g.starts[1] - 56, False)]
                    )
                remote = next(g for g in groups if g.origin == "foreign")
                words = c.canonical_words(seed.r1, 38) | c.canonical_words(seed.r2, 38)
                self.assertTrue(c.canonical_words(remote.r1, 38) & words)
                self.assertFalse(c.canonical_words(remote.r2, 38) & words)
                self.assertFalse(c.placed(refs, remote, 56))

    def test_visible_repeat_individual_alternatives_and_owners(self):
        template, cfg, groups = c.visible_repeat_panel()
        repeat = groups[-1]
        poses = c.placed((template,), repeat, 0, cfg)
        self.assertEqual(poses, [(25, 40, False), (55, 70, False)])
        self.assertEqual(len(list(product(poses, repeat=repeat.copies))), 16)
        self.assertEqual(len({repeat.name(n) for n in range(repeat.copies)}), 4)

    def test_missing_right_witness_does_not_become_bilateral_proof(self):
        class RawGroups:
            def __init__(self, families):
                self.families = families

            def group_sequences(self, n):
                return self.families[n].r1, self.families[n].r2

        for case, strong, contrasts in (("no_right_38", False, 0), ("measured_two_flanks", True, 2)):
            references, _, families = c.flank_panel(case)
            truth = [
                {
                    "starts": f.starts,
                    "group": n,
                    "reference_layouts": c.placed(references, f, 56),
                    "origin": f.origin,
                }
                for n, f in enumerate(families)
            ]
            result = c.bilateral_truth(RawGroups(families), truth, 286)
            self.assertEqual(result["qualifies"], strong)
            self.assertEqual(result["n_bilateral_group_pairs"], contrasts)
            self.assertGreaterEqual(len(result["eligible_allele_groups"]["G"]), 2)

    def test_depth_adds_only_existing_trunk_multiplicity(self):
        _, _, rich = c.panel("rich_1089")
        _, _, deep = c.panel("deep_200000")
        self.assertEqual(
            [(g.key, g.origin, g.starts) for g in rich], [(g.key, g.origin, g.starts) for g in deep]
        )
        self.assertEqual(Counter(g.origin for g in deep if g.copies > 1), {"A": 1089})


if __name__ == "__main__":
    unittest.main()
