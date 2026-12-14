"""The geometric prefilter must preserve the full raw crossing predicate."""
from itertools import product
from random import Random
from unittest import TestCase

from scripts.fragment_shared_atlas import SharedAtlas
from scripts.fragment_trunk_links import Junction, route_status


class RouteShapeTests(TestCase):
    def test_matches_exhaustive_flank_predicate(self):
        rng = Random(406)
        reference = ''.join(rng.choices('ACGT', k=260))
        junctions = [Junction(i, reference[i:i+size], reference[i-1], reference[i+size])
                     for i, size in ((9, 38), (12, 62), (63, 88), (101, 110), (168, 60))]
        changed = list(reference)
        for pos in (8, 47, 74, 150, 211):
            changed[pos] = next(base for base in 'ACGT' if base != changed[pos])
        arms = [(pos, seq[pos:pos+width])
                for seq in (reference, ''.join(changed))
                for pos in (0, 8, 9, 11, 47, 63, 100, 149, 151, 212, 227)
                for width in (38, 150)]
        layouts = list(product(arms, repeat=2))
        exposed = [bool(i%2) for i in range(len(layouts))]
        expected = [route_status(p, junctions, e) for p,e in zip(layouts, exposed)]
        atlas = SharedAtlas(None,shape_pruning=True)
        with atlas.activate():
            observed = [route_status(p, junctions, e) for p,e in zip(layouts, exposed)]
        assert observed == expected
        assert set(observed) == {'different_route', 'trunk', 'shared_only'}
        assert atlas.snapshot()['counters']['shape.route_junctions_excluded_by_flanks'] > 0

    def test_two_registered_witnesses_keep_only_observable_routes(self):
        from types import SimpleNamespace
        from pilot import reverse_complement
        from scripts.fragment_growth_engine import Layout
        from scripts.fragment_registered_family import RegisteredFamily
        from scripts.fragment_route_shape import crossing_shape

        rng = Random(541)
        ref = ''.join(rng.choices('ACGT', k=350))
        row = SimpleNamespace(r1=ref[:149] + 'A', r2=reverse_complement(ref[160:310]))
        junctions = [Junction(33, ref[33:175], ref[32], ref[175]),
                     Junction(100, ref[100:210], ref[99], ref[210])]
        sites = [(0, 38), (68, 106), (95, 175), (125, 170), (140, 210), (200, 300)]
        spans = [SimpleNamespace(overlap=s) for s in sites]
        args = None, None, {'evidence': []}, {'owner': row}, {}, {'owner': False}, junctions
        layout = Layout('owner', (0, 160))
        old, new = RegisteredFamily(*args), RegisteredFamily(*args)
        expected = [old.allows(layout, a, b) for a, b in product(spans, repeat=2)]
        charge = []
        atlas = SharedAtlas(None, shape_pruning=True)
        atlas.shape_logical_charge = charge.append
        with atlas.activate():
            got = [new.allows(layout, a, b) for a, b in product(spans, repeat=2)]
            self.assertTrue(crossing_shape(atlas, junctions).exposes((0, 38), (125, 170)))
            junctions.append(Junction(0, ref[:205], 'A', ref[205]))
            self.assertFalse(crossing_shape(atlas, junctions).exposes((0, 38), (125, 170)))
        self.assertEqual(got, expected)
        counters = atlas.snapshot()['counters']
        self.assertGreater(counters['shape.proof_pairs_confined_to_corridor'], 0)
        self.assertEqual(counters['shape.proof_layouts_routed'], 1)
        self.assertEqual(sum(charge), 3*(len(expected)-1))
