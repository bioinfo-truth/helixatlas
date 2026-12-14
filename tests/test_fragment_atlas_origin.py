import random
import unittest

from helixatlas_path.solver import PairObservation
from scripts.fragment_atlas_origin import OriginCache, OriginPolicy, _reverse, annotate_origin
from scripts.fragment_whole_index import IndexLimit


def sequence():
    rng=random.Random(819)
    return ''.join(rng.choices('ACGT',k=720))


def row(name,s,start,extent=330,reverse=False):
    a,b=s[start:start+150],_reverse(s[start+extent-150:start+extent])
    if reverse:a,b=b,a
    return PairObservation(name,a,b,'I'*150,'I'*150)


class Index:
    def __init__(self,records):
        self.records={r.pair_id:r for r in records}
        self.groups={}
        for r in records:
            self.groups.setdefault((r.r1,r.r2),[]).append(r)
        self.keys=list(self.groups)
        self.queries=0
    def get(self,n):return self.records[n]
    def group_sequences(self,g):return self.keys[g]
    def group_rows(self,g):return iter(self.groups[self.keys[g]])
    def lookup_groups(self,words,*,k,max_groups):
        self.queries+=1
        w,=words
        groups=[g for g,(a,b) in enumerate(self.keys) if any(v in s for v in (w,_reverse(w)) for s in (a,b))]
        if len(groups)>max_groups:raise IndexLimit(matched_groups=len(groups),matched_rows=len(groups),max_groups=max_groups,max_rows=None)
        return groups


def run(records,poses,cache=None):
    ix=cache.index if cache else Index(records)
    roles=list(poses)
    j=dict(status='joined',allocations=[dict(owners=poses,phases=[dict(bridge_ids=roles)]*3)])
    return annotate_origin(ix,dict(seed='a'),dict(seed='b'),j,cache=cache)


class OriginTests(unittest.TestCase):
    def setUp(self):
        self.s=sequence()
        self.reads=[row(n,self.s,start) for n,start in [('a',5),('b',19),('x',40),('u',3),('v',11)]]
        self.poses={n:([start,start+180],False) for n,start in [('a',5),('b',19),('x',40)]}

    def test_two_arms_directly_match_with_staggered_starts_and_cache_is_shared(self):
        ix=Index(self.reads)
        cache=OriginCache(ix)
        out=run(self.reads,self.poses,cache)
        a=out['allocations'][0]
        self.assertEqual(a['owners']['x']['status'],'local_track_supported')
        self.assertEqual(a['bridge_sets'][0]['usable_roles'],['a','b','x'])
        self.assertEqual(a['phase_bridge_set'],[0,0,0])
        queries=ix.queries
        self.assertEqual(run(self.reads,self.poses,cache),out)
        self.assertEqual(queries,ix.queries)
        self.assertEqual(out['summary']['phases_with_usable_bridges'],3)

    def test_two_staggered_remote_continuations_kept_at_crossing_and_no_vote_by_duplicates(self):
        at=32
        other=self.s[:at]+next(b for b in 'ACGT' if b!=self.s[at])+self.s[at+1:]
        alt=row('r',other,2)
        first=self.reads+[alt,row('dup',other,2)]
        self.assertEqual(run(first,self.poses)['allocations'][0]['owners']['x']['status'],'local_track_supported')
        mixed=run(first+[row('t',other,9)],self.poses)
        owner=mixed['allocations'][0]['owners']['x']
        self.assertEqual(owner['status'],'alternative_context_observed')
        self.assertIn(at,[i for i,_ in owner['open_forks']])
        self.assertNotIn('x',mixed['allocations'][0]['bridge_sets'][0]['usable_roles'])
        self.assertIn('x',mixed['allocations'][0]['bridge_sets'][0]['candidate_roles'])

    def test_crossing_the_discriminator_on_one_actual_molecule_preserves_local_support(self):
        at=63
        other=self.s[:at]+next(b for b in 'ACGT' if b!=self.s[at])+self.s[at+1:]
        mixed=run(self.reads+[row('r',other,2),row('t',other,9)],self.poses)
        owner=mixed['allocations'][0]['owners']['x']
        self.assertEqual(owner['status'],'local_track_supported')
        self.assertIn(at,[i for i,_ in owner['crossed_forks']])

    def test_reversal_missing_arm_and_explicit_resource_limit(self):
        rev=self.reads[:2]+[row('x',self.s,40,reverse=True)]+self.reads[3:]
        poses=self.poses|{'x':([40,220],True)}
        self.assertEqual(run(rev,poses)['allocations'][0]['owners']['x']['status'],'local_track_supported')
        x=self.reads[2]
        altered=self.reads[:2]+[PairObservation('x',x.r1,'T'*150,x.q1,x.q2)]+self.reads[3:]
        self.assertEqual(run(altered,self.poses)['allocations'][0]['owners']['x']['status'],'source_unresolved')
        limited=OriginCache(Index(self.reads),OriginPolicy(max_groups=1))
        self.assertEqual(run(self.reads,self.poses,limited)['allocations'][0]['owners']['x']['status'],'resource_unresolved')

    def test_exact_register_ambiguity_and_no_seed_self_attestation(self):
        periodic='ACCAGGTA'*100
        r=[row(n,periodic,s) for n,s in [('a',0),('b',17),('x',32)]]
        poses={n:([s,s+180],False) for n,s in [('a',0),('b',17),('x',32)]}
        o=run(r,poses)['allocations'][0]['owners']['x']
        self.assertEqual(o['reason'],'second_seed_supported_paired_register')
        same={n:([5,185],False) for n in ('a','b','x')}
        self.assertEqual(run(self.reads,same)['summary']['owner_decisions'],{'source_unresolved':3})

    def test_width_outside_register_and_non_agreeing_bases_remain_unresolved(self):
        at=96;x=self.reads[2]
        a=x.r1[:at]+next(b for b in 'ACGT' if b!=x.r1[at])+x.r1[at+1:]
        altered=self.reads[:2]+[PairObservation('x',a,x.r2,x.q1,x.q2)]+self.reads[3:]
        o=run(altered,self.poses)['allocations'][0]['owners']['x']
        self.assertEqual(o['reason'],'qualified_disagreement_with_anchor_context')
        self.assertEqual(run(self.reads,{'a':self.poses['a'],'b':self.poses['b']})['summary']['phase_records'],3)
