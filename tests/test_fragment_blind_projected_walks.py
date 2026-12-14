import itertools
import unittest

import numpy as np

from scripts.fragment_blind_projected_walks import ProjectedLibrary, continuations, directed_triples
from scripts.fragment_projected_rejoins import meetings
from scripts.fragment_projected_thread_trace import corroborated, trace


def port_rows():
    # Two exits, then a shared end. Distinct opposite mates disambiguate some relays.
    return np.array([
        [[[8,10,12],[50,52,54]],[[40,42,44],[80,82,84]]],
        [[[8,10,14],[60,62,64]],[[40,42,46],[90,92,94]]],
        [[[10,12,16],[50,52,56]],[[42,44,48],[80,82,86]]],
        [[[10,14,16],[60,62,66]],[[42,46,48],[90,92,96]]],
        [[[12,16,18],[30,32,34]],[[44,48,50],[100,102,104]]],
    ],dtype=np.uint16)


def brute_link(a,b):
    for flip,swap in itertools.product((0,1),repeat=2):
        witness=[set() for _ in range(2)]
        for v,m in itertools.product(range(2),repeat=2):
            x=list(map(int,a[v,m]))
            if flip:x=[n^1 for n in x[::-1]]
            y=list(map(int,b[v,m^swap]))
            if set(zip(x,x[1:])) & set(zip(y,y[1:])):
                witness[v].add(m)
        if all(witness):
            yield bool(witness[0]&witness[1])


class BlindWalkTests(unittest.TestCase):
    def test_index_matches_all_pairs_and_inversions(self):
        a=port_rows()
        for ports in (a,a[:,:,::-1],a[...,::-1]^1,a[::-1]):
            lib=ProjectedLibrary(ports)
            for i,x in enumerate(ports):
                expected={}
                for j,y in enumerate(ports):
                    witnesses=list(brute_link(x,y))
                    if i!=j and witnesses:expected[j]=any(witnesses)
                self.assertEqual(dict(lib.neighbours(i)),expected)
            result=lib.local(0,limit=1)
            self.assertEqual(result['groups'],[(0,0)])
            self.assertIsNotNone(result['resource_unresolved'])

    def test_fork_and_missing_join(self):
        a=port_rows()
        def exits(rows):
            triples=directed_triples(a,rows,0)
            forks=continuations(triples)
            local=dict(triples=[[*k,list(v)] for k,v in triples.items()],forks=forks)
            return next(f for f in trace(a,0,local) if (f['incoming'],f['centre'])==(8,10))['exits']
        arms=exits(range(5))
        self.assertEqual([x['right'] for x in arms],[12,14])
        self.assertEqual([step[0][:2] for step in arms[0]['steps']],[(12,16),(16,18)])
        self.assertEqual([step[0][:2] for step in arms[1]['steps']],[(14,16)])
        self.assertEqual(exits(range(4))[0]['steps'][0][0][:2],(12,16))

    def test_pair_corroboration_can_be_lost(self):
        a=port_rows()
        a[2,1,0]=[100,102,104]
        self.assertTrue(corroborated(a,0,(0,0,0),(2,0,0)))
        a[2,1,1]=[340,342,344]
        self.assertFalse(corroborated(a,0,(0,0,0),(2,0,0)))
        self.assertFalse(corroborated(a,0,(0,0,0),(0,1,1)))

    def test_same_edge_and_same_witness_are_distinguished(self):
        left = dict(right=3, steps=[[(6,7,(1,0,0))], [(7,8,(3,1,0))]])
        right = dict(right=4, steps=[[(6,7,(2,1,0))], [(7,8,(3,1,0))]])
        shared = meetings(dict(exits=[left,right]))
        self.assertEqual(shared[0]['shared_read_ends'], [])
        self.assertEqual(shared[1]['shared_read_ends'], [dict(witness=(3,1,0),exits=[3,4])])
