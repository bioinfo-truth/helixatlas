from itertools import product
from random import Random
import unittest

from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_track_branch import TrackBranches


def compatible(arms, query):
    return all(agrees(raw, seq, start - pos, 0)
               for pos, raw in arms for start, seq in query)


class TrackBranchTests(unittest.TestCase):
    def test_route_matches_exhaustive_after_each_registration(self):
        rng = Random(3817)
        for _ in range(48):
            tracks = TrackBranches(-8, lambda: None)
            population = []
            def arms():
                return tuple((rng.randrange(-8, 12), ''.join(rng.choices('ACGT', k=rng.randrange(1, 7))))
                             for _ in range(2))
            query = arms()
            for i in range(1, 10):
                observation = arms() if i % 3 else population[-1][0]
                bit = tracks.register(i, observation)
                population.append((observation, bit))
                full = (1 << len(tracks.rows)) - 1
                for mask in (full, rng.randrange(full + 1)):
                    for request in (query, query[:1], arms(), ()):
                        expected = 0
                        for original, row in population:
                            if compatible(original, request):
                                expected |= mask & row
                        self.assertEqual(tracks.extend(mask, request), expected)
                        left = tracks.extend(mask, request[:1])
                        self.assertEqual(tracks.extend(left, request[1:]), expected)

    def test_unknown_is_compatible_but_does_not_link_sites(self):
        tracks = TrackBranches(0, lambda: None)
        pairs = [((0,'A'),(10,'C')), ((0,'G'),(10,'T')), ((0,'A'),(4,'A')), ((4,'A'),(5,'A'))]
        for i,pair in enumerate(pairs):
            tracks.register(i, pair)
        fork = tracks.next_fork(15, 0)
        self.assertEqual((fork.position, fork.uncovered), (0, 8))
        self.assertEqual(fork.observed, {'A': 5, 'G': 2})
        self.assertEqual(fork.compatible, {'A': 13, 'G': 10})
        self.assertIsNone(tracks.next_fork(fork.compatible['G'], 1))
        expected = {'AC':13, 'AT':12, 'GC':8, 'GT':10}
        for a,b in product('AG','CT'):
            self.assertEqual(tracks.extend(15, ((0,a),(10,b))), expected[a+b])
        ac, alternate = tracks.register(4,pairs[0]), tracks.register(4,pairs[1])
        self.assertNotEqual(ac, alternate)
        self.assertEqual(tracks.members[0], [0,4])
        self.assertEqual(tracks.members[1], [1,4])

    def test_same_union_different_mate_geometry_keeps_contact_identity(self):
        tracks = TrackBranches(0, lambda: None)
        a = tracks.register('a', ((0,'AAAA'),(2,'AAAA')))
        b = tracks.register('b', ((0,'AAAA'),(0,'AAAAAA')))
        self.assertNotEqual(a,b)
        self.assertEqual(list(tracks.anchors([[0,a]], ((4,'AA'),))), [('a',1)])
        tracks.register('copy', ((0,'AAAA'),(2,'AAAA')))
        self.assertEqual(list(tracks.anchors([[0,a]], ((4,'AA'),))), [('a',1),('copy',1)])


    def test_new_paired_observations_reveal_a_previously_uncovered_branch(self):
        tracks = TrackBranches(0, lambda: None)
        g = tracks.register("g", ((0, "G"), (4, "A")))
        a = tracks.register("a", ((0, "A"), (10, "C")))
        self.assertIsNone(tracks.next_fork(g, 1))
        self.assertEqual(tracks.extend(g, ((10, "T"),)), g)
        gt = tracks.register("gt", ((0, "G"), (10, "T")))
        gc = tracks.register("gc", ((0, "G"), (10, "C")))
        prefix = tracks.extend(g | a | gt | gc, ((0, "G"),))
        fork = tracks.next_fork(prefix, 1)
        self.assertEqual(fork.position, 10)
        self.assertEqual(fork.observed, {"C": gc, "T": gt})
        self.assertEqual(fork.compatible, {"C": g | gc, "T": g | gt})
        self.assertEqual(fork.uncovered, g)
