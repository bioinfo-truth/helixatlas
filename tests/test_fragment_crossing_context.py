from dataclasses import replace
import unittest

from scripts.fragment_context_end_to_end_synthetic import cases, SEEDS
from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_crossing_context import open_crossing, verify_crossing_context
from scripts.fragment_occurrence import infer_occurrences


class CrossingContextTests(unittest.TestCase):
    def test_open_route_and_closed_local_bubble(self):
        root = {site: ("A", 37) for site in range(200)}
        child = root | {1: ("C", 37), 53: ("G", 37)}
        self.assertIsNotNone(open_crossing(root, child, 38, [(2, 53)], None))
        self.assertIsNone(open_crossing(root, child | {1: ("C", 11)}, 38, [(2, 53)], None))
        closed = root | {45: ("C", 37), 97: ("G", 37)}
        self.assertIsNone(open_crossing(root, closed, 38, [(46, 97)], None))
        self.assertIsNotNone(open_crossing(root, child, 38, [], (0, 150)))
        self.assertIsNone(open_crossing(root, child, 38, [], None))

    def test_linked_mate_cannot_close_an_open_arm_and_two_separate_snps_remain(self):
        source, _ = sequence_fixture(SEEDS[0])
        starts = (0, 80)
        seed = paired(source, "root", starts)
        def changed(sites, name):
            sequence = list(source)
            for site in sites:
                sequence[site] = next(b for b in "ACGT" if b != sequence[site])
            return paired("".join(sequence), name, starts)
        fork = changed([5, 64], "open")
        split = changed([5, 215], "split")
        rows = {r.pair_id: r for r in (seed, fork, split)}
        poses = {r.pair_id: [(starts, False)] for r in (fork, split)}
        verified = dict(seed_insert=230, placements=poses, contacts=[{"core": source[160:201]}],
                        evidence=[{"ids": [n], "open_ends": [
                            dict(reversed=False, mate=m, start=start) for m, start in enumerate(starts)]}
                                  for n in poses],
                        paired_proofs=[dict(ids=[n], starts=starts, reversed=False,
                                            proofs=[dict(depth=1, required=[])]) for n in poses])
        verify_crossing_context(seed, verified, rows, 38)
        self.assertEqual(verified["placements"], {"split": [(starts, False)]})
        self.assertEqual(verified["open_crossings"][0]["id"], "open")
        self.assertEqual(verified["open_crossings"][0]["options"], [(starts, False)])
        self.assertEqual(len(verified["pre_context_proofs"]), 2)

    def test_whole_arm_index_matches_literal_placements_and_proofs(self):
        for number in SEEDS:
            for name, seed, pool, _, _ in cases(number):
                if name not in ("sparse", "witnessed_phase"):
                    continue
                # An interrupted first seed quality run must not suppress the
                # first matching word after the break, on either orientation.
                for root in (seed, replace(seed, q1="D"*30+"!"*25+"D"*95)):
                    with self.subTest(number=number, case=name):
                        self.compare_index(root, pool, CONFIG)
        template, _ = sequence_fixture(SEEDS[0])
        repeat = template[:40]*12
        seed = paired(repeat, "seed", (0, 80))
        reads = [paired(repeat, "multi", (40, 120))]
        self.compare_index(seed, reads, replace(CONFIG, minimum_start=0, maximum_start=120,
                                                allowed_inserts=(230,)))

    def compare_index(self, seed, pool, config):
        args = dict(seed_mate_offset=80, seed_is_observation=True, recognition_only=True,
                    compress_allocations=True)
        old, new = (infer_occurrences(seed, pool, config, **args, collapse_exact_runs=flag)
                    for flag in (False, True))
        a, b = old.inference.growth, new.inference.growth
        self.assertEqual(a.status, "bounded_complete")
        self.assertEqual(b.status, a.status)
        self.assertEqual(b.molecules, a.molecules)
        self.assertEqual(b.proofs, a.proofs)
        for name, hits in a.partial.items():
            self.assertLessEqual(set(hits), set(b.partial[name]))
        if "multi" in b.partial:
            # An arm can match any exposed repeat. Only geometrically matched
            # arm pairs appear in molecules/proofs, checked separately above.
            self.assertEqual(set(b.partial["multi"]), {(m, start) for m in (0, 1) for start in (0, 40, 80, 120)})
        self.assertEqual(new.owners, old.owners)
