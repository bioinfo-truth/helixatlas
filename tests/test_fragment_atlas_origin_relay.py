from types import SimpleNamespace
import unittest

from scripts.fragment_atlas_origin_relay import RelayCache, annotate_origin_relay, competition, _reverse
from scripts.fragment_atlas_origin_options import with_source_phase_options
from tests.test_fragment_atlas_origin import Index, row, sequence

CFG=SimpleNamespace(minimum_insert=150,maximum_insert=420)

class PairIndex(Index):
    def lookup_groups(self,words,*,k,max_groups):
        if len(words)==1 and len(words[0])==k:return super().lookup_groups(words,k=k,max_groups=max_groups)
        needles={v for s in words for raw in (s,_reverse(s)) for v in [raw[i:i+k] for i in range(len(raw)-k+1)]}
        return [i for i,ends in enumerate(self.keys) if any(s[j:j+k] in needles for s in ends for j in range(len(s)-k+1))]


def fixture(s,located,extra=(),alternate=None,bridge='x'):
    alternate=alternate or {}
    observed=[row(n,alternate.get(n,s),pos) for n,pos in located]+list(extra)
    ix=PairIndex(observed)
    poses={n:([pos,pos+180],False) for n,pos in located}
    phase=dict(sites=[90,290],remaining=1,bridge_ids=[bridge],options=[
        dict(paths=[['A','A'],['G','G']],contradicted_by=[]),dict(paths=[['A','G'],['G','A']],contradicted_by=[bridge])])
    joined=dict(status='joined',seeds=['a','b'],allocations=[dict(owners=poses,phases=[phase])])
    result=annotate_origin_relay(ix,dict(seed='a'),dict(seed='b'),joined,CFG,cache=RelayCache(ix))
    scored=with_source_phase_options(joined,result)
    allocation=scored['allocations'][0]
    return allocation['owners'][bridge],allocation['source_phase_options'][0]


def substitute(s,sites):
    letters=list(s)
    for i in sites:letters[i]=next(b for b in 'ACGT' if b!=s[i])
    return ''.join(letters)


class RelayTests(unittest.TestCase):
    def test_long_natural_staggered_paired_relay_extends_past_both_original_seeds(self):
        dec,ph=fixture(sequence(),[('a',0),('b',9),('near',84),('middle',170),('x',256)])
        self.assertEqual(dec['status'],'local_track_supported')
        self.assertGreater(len(dec['direct_relay']),3)
        self.assertEqual(ph['remaining'],1)

    def test_unenrolled_globally_recalled_paired_neighbour_bridges_to_seed(self):
        s=sequence()
        dec,ph=fixture(s,[('a',0),('b',9),('x',190)],extra=[row('helper',s,92)])
        self.assertEqual(dec['neighbour_relay']['neighbour_id'],'helper')
        self.assertEqual(dec['status'],'local_track_supported')

    def test_shared_core_has_two_distinct_coupled_external_continuations(self):
        s=sequence();other=substitute(s,[80,89])
        dec,ph=fixture(s,[('a',0),('b',9),('x',109)],extra=[row('remote1',other,44),row('remote2',other,57)])
        self.assertEqual(dec['reason'],'coupled_competing_paired_continuation')
        self.assertEqual(dec['competing_context']['sites'],[80,89])
        self.assertEqual(set(n for n,_ in dec['competing_context']['bridge_side_sources']),{'remote1','remote2'})
        self.assertEqual(ph['remaining'],2)

    def test_sparse_supported_local_allele_cannot_be_called_a_remote_placement(self):
        s=sequence();other=substitute(s,[85])
        d,ph=fixture(s,[('a',0),('b',9),('x',109)],extra=[row('rare1',other,44),row('rare2',other,57)])
        self.assertTrue(d['replicated_local_or_single_marker_branch'])
        self.assertEqual(d['status'],'local_track_supported')
        self.assertEqual(ph['remaining'],1)

    def test_actual_sparse_allele_owner_keeps_its_seed_tether_through_observed_flanks(self):
        s=sequence();other=substitute(s,[100])
        d,ph=fixture(s,[('a',160),('b',170),('main',65),('x',62),('rare2',69)],
                     alternate={'x':other,'rare2':other})
        self.assertEqual(d['status'],'local_track_supported')
        self.assertEqual(ph['remaining'],1)

    def test_exploding_register_set_is_explicit_and_reopens_both_eligible_options(self):
        d,ph=fixture('A'*720,[('a',0),('b',9),('x',60)])
        self.assertEqual(d['status'],'resource_unresolved')
        self.assertEqual(ph['remaining'],2)

    def test_unknown_and_observationally_repeated_registers_retain_original_candidates(self):
        s=sequence()
        d,ph=fixture(s,[('a',0),('b',9),('x',332)])
        self.assertEqual((d['status'],ph['remaining']),('source_unresolved',2))
        period=s[:76]*10
        d,ph=fixture(period,[('a',0),('b',9),('x',49)])
        self.assertEqual((d['reason'],ph['remaining']),('competing_observed_paired_register',2))

    def test_joint_markers_need_same_staggered_molecules_and_single_marker_can_exclude_track(self):
        root={('a',(0,80)):{1:'A',5:'G'},('b',(3,83)):{1:'A',5:'G'}}
        data={('w',(0,80)):{1:'G',5:'C'},('z',(3,83)):{1:'G',5:'C'}}
        self.assertIsNone(competition({1:'A'},data,root)[0])
        self.assertIsNotNone(competition({},data,root)[0])
        data={('w',(0,80)):{1:'G'},('z',(3,83)):{1:'G'},('m',(9,89)):{5:'C'},('n',(15,95)):{5:'C'}}
        self.assertIsNone(competition({},data,root)[0])
