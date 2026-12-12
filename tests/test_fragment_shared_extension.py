import unittest
from collections import defaultdict
from itertools import product
from random import Random

from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_seed_geometry import admissible_insert
from scripts.fragment_shared_extension import shared_offsets


def oracle(initial, pairs, cfg):
    """Enumerate all paired starts and all possible target starts until stable."""
    positions = {raw:set(initial.get(raw, ())) for pair in pairs for raw in pair}
    while True:
        active = set()
        for first, second in pairs:
            for left, right in product(positions[first],positions[second]):
                if (left <= right and admissible_insert(cfg, right-left+len(second))
                        and agrees(first, second, right-left, 0)):
                    active.update(((first,left),(second,right)))
        count = sum(map(len,positions.values()))
        for source, start in active:
            for raw, allowed in positions.items():
                for pos in range(cfg.minimum_start,cfg.maximum_start+1):
                    if agrees(source,raw,pos-start,cfg.overlap):
                        allowed.add(pos)
        if sum(map(len,positions.values())) == count:
            return positions


class SharedExtensionTests(unittest.TestCase):
    def check(self, starts, pairs, cfg):
        types = defaultdict(set)
        for pair in pairs:
            for raw in pair:
                types[raw].add(pair)
        def neighbors(source):
            return [(target, d) for target in types for d in range(1-len(target),len(source))
                    if agrees(source,target,d,cfg.overlap)]
        found = defaultdict(set, {raw:set(v) for raw,v in starts.items()})
        domains = shared_offsets(found,types,neighbors,cfg,agrees,lambda:None,lambda raw:0)
        self.assertEqual({raw:found[raw] for raw in types},oracle(starts,pairs,cfg))

        for (first, second), domain in domains.items():
            expected = sorted((a, b) for a in found[first] for b in found[second]
                              if b >= a and admissible_insert(cfg, b-a+len(second))
                              and agrees(first, second, b-a, 0))
            actual = list(domain.starts(domain.left, domain.right, lambda: None))
            self.assertEqual(actual, expected)
            for n in (0, 1, len(expected)):
                self.assertEqual(domain.exceeds(n, lambda: None), len(expected) > n)

    def test_certificates_single_ended_support_and_quality_breaks(self):
        from dataclasses import replace
        from scripts.fragment_context_morphology_synthetic import bridge_fixture, paired, sequence_fixture
        from scripts.fragment_context_morphology_validation import CONFIG
        from scripts.fragment_occurrence import infer_occurrences

        seed, tracks = bridge_fixture(48131)
        near, remote = sequence_fixture(48131)
        partial = replace(paired(near, "partial", (22, 80)), r2=remote[:150])
        seed = replace(seed, q1="!" * 42 + "D" * 108)
        observations = (*tracks, replace(tracks[1], pair_id="second_owner"), partial)
        for compact in (False, True):
            def fit(shared):
                return infer_occurrences(seed, observations, replace(CONFIG, share_positioned_starts=shared),
                                         seed_mate_offset=80, seed_is_observation=True, collapse_exact_runs=True,
                                         compress_allocations=compact, recognition_only=True)
            expected, actual = fit(False), fit(True)
            a, b = actual.inference.growth, expected.inference.growth
            self.assertEqual(b.status, "bounded_complete")
            self.assertTrue(b.partial["partial"])
            self.assertTrue(any(p.depth > 1 for opts in b.proofs.values() for p in opts))
            self.assertEqual(replace(a, operations=b.operations), b)
            self.assertEqual((actual.owners, actual.ambiguous), (expected.owners, expected.ambiguous))

    def test_seeded_random_domains(self):
        rng = Random(301)
        for i in range(60):
            arms = ['AAAA','AACA','CAAA','ACAA','ACACA','CACAC']
            pairs = [tuple(rng.choices(arms,k=2)) for _ in range(4)]
            starts = {r:rng.sample(range(-4,6),rng.randrange(1,4)) for r in sorted({s for pair in pairs for s in pair})}
            cfg = GrowthConfig(overlap=2,minimum_start=-4,maximum_start=5,minimum_insert=4,
                               maximum_insert=10,allowed_inserts=(4,7,9) if i%2 else ())
            with self.subTest(case=i):
                self.check(starts,pairs,cfg)

    def test_unreached_mates_and_empty_geometry(self):
        cfg = GrowthConfig(overlap=3, minimum_start=-2, maximum_start=3, minimum_insert=4, maximum_insert=8)
        pairs = [('AAAA', 'CCCC'), ('CCCC', 'CCCC')]
        self.check({'AAAA': {0}}, pairs, cfg)
        self.check({}, pairs, cfg)
        from dataclasses import replace
        self.check({'AAAA': {0}, 'CCCC': {2}}, pairs, replace(cfg, allowed_inserts=(15,)))

    def test_pe150_repeat_single_arm_on_both_ends(self):
        a = 'AC'*75
        b = 'CA'*75
        cfg = GrowthConfig(overlap=38,minimum_insert=150,maximum_insert=158,minimum_start=-6,maximum_start=7)
        self.check({a:{0},b:{1}},[(a,a),(a,b),(b,b)],cfg)

    def test_opt_in_preserves_repeat_owner_and_both_positions(self):
        from dataclasses import replace
        from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
        from scripts.fragment_context_morphology_validation import CONFIG
        from scripts.fragment_integrated_local import integrated_window
        from scripts.fragment_trunk_links import trunk_patches
        from scripts.fragment_shared_extension_validation import evidence

        template, _ = sequence_fixture(58727)
        repeat = template[:40] * 12
        seed = paired(repeat, "seed", (0, 80))
        read = paired(repeat, "neighbor", (40, 120))
        config = replace(CONFIG,minimum_start=0,maximum_start=120,allowed_inserts=(230,))
        rows = {row.pair_id:row for row in (seed,read)}
        first, patch_rows, _ = trunk_patches({"seed":(seed.r1,seed.r2)}, rows.values())
        def run(cfg):
            return integrated_window(seed,first["seed"],patch_rows["seed"],rows,cfg)
        expected = run(config)
        actual = run(replace(config, share_positioned_starts=True))
        self.assertEqual(actual["fragment_evidence"]["placements"],
                         {"neighbor":[((0,80),False),((40,120),False)]})
        self.assertEqual(evidence(expected),evidence(actual))
