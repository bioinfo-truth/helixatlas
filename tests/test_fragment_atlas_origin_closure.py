from collections import defaultdict
import unittest
from tests.test_fragment_atlas_origin import sequence,row
from tests.test_fragment_atlas_origin_relay import PairIndex,CFG
from scripts.fragment_atlas_origin import annotate_origin
from scripts.fragment_atlas_origin_relay import annotate_origin_relay
from scripts.fragment_atlas_origin_closure import ClosureCache, annotate_origin_closure, rooted_paths
from scripts.fragment_atlas_origin_options import with_source_phase_options


def scenario(roles,flagged=(),unknown=(),external=()):
    s=sequence()
    ix=PairIndex([row(n,s,p) for n,p in roles+list(external)])
    cache=ClosureCache(ix)
    a,b=dict(seed='a'),dict(seed='b')
    poses={n:([p,p+180],False) for n,p in roles}
    bridge=[n for n,p in roles if n not in ('a','b')]
    ph=dict(bridge_ids=bridge,remaining=1,options=[dict(paths=[['A','C'],['G','T']],contradicted_by=['x']),
                                                    dict(paths=[['A','T'],['G','C']],contradicted_by=[])])
    joined=dict(status='joined',seeds=['a','b'],allocations=[dict(owners=poses,phases=[ph])])
    first=annotate_origin(ix,a,b,joined,CFG,cache=cache.v1)
    prior=annotate_origin_relay(ix,a,b,joined,CFG,cache=cache,baseline=first)
    owners=prior['allocations'][0]['owners']
    assert owners['x']['status']=='local_track_supported'
    for n in flagged:owners[n]['status']='alternative_context_observed'
    for n in unknown:owners[n]['status']='source_unresolved'
    result=annotate_origin_closure(ix,a,b,joined,CFG,cache=cache,baseline=first,relay=prior)
    output=with_source_phase_options(joined,result)['allocations'][0]
    return output['owners']['x'],output['source_phase_options'][0]


class ClosureTests(unittest.TestCase):
    def test_only_route_through_competing_or_unresolved_owner_remains_conditional(self):
        series=[('a',0),('b',9),('r',95),('x',191)]
        for args in ({'flagged':['r']},{'unknown':['r']}):
            x,phase=scenario(series,**args)
            self.assertEqual(x['reason'],'no_grounded_path_through_verified_sources')
            self.assertEqual(phase['remaining'],2)

    def test_independent_route_survives_regardless_of_original_selected_path(self):
        x,phase=scenario([('a',0),('b',9),('r',92),('s',98),('x',191)],flagged=['r'])
        self.assertEqual(x['status'],'local_track_supported')
        self.assertIn('s',x['grounded_certificate']['path'])
        self.assertNotIn('r',x['grounded_certificate']['path'])
        self.assertEqual(phase['remaining'],1)

    def test_no_positive_cycle_can_start_itself(self):
        graph=defaultdict(list,{'a':['bad'],'bad':['x'],'x':['z'],'z':['x']})
        self.assertEqual(set(rooted_paths(graph,{'a'},{'x','z'})),{'a'})
        graph['a'].append('z')
        self.assertEqual(set(rooted_paths(graph,{'a'},{'x','z'})),{'a','x','z'})

    def test_unenrolled_independently_certified_physical_helper_survives(self):
        x,phase=scenario([('a',0),('b',9),('x',190)],external=[('outside',92)])
        self.assertEqual(x['status'],'local_track_supported')
        proof=x['grounded_certificate']['path']
        self.assertTrue(any(isinstance(p,dict) and p.get('independently_checked_helper')=='outside' for p in proof))
        self.assertEqual(phase['remaining'],1)
