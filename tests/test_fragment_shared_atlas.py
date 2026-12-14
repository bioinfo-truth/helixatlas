"""Cross-window reuse retains the complete original local inference language."""
from dataclasses import replace
import unittest

from scripts.fragment_shared_atlas import SharedAtlas, CatalogLimit, agrees, mark_seed_group, paired_agrees
from scripts.fragment_pair_frontier import tokens,Walk,WalkIndex
from scripts.fragment_seed_geometry import admissible_insert
from scripts.fragment_whole_inference import InferenceLimits,infer_seed,infer_pair
from tests.test_fragment_whole_inference import MemoryIndex,fixture,CFG,IndexLimit


def science(task):
    return {k:v for k,v in task.items() if k!='timings'}


class SharedAtlasTests(unittest.TestCase):
    def test_directed_trajectory_projection_matches_window_histograms(self):
        import numpy as np
        from collections import Counter
        from scripts.fragment_strand_directions import direction,TRIPLE,VIEWS,K,REACH
        word=('ACGTTGCAGATCCGATAGCT'*2)[:K];flank='GATTACAG'
        a=SharedAtlas(None)
        for left in (False,True):
            raw=flank+word if left else word+flank
            baseline=Counter(word[i:i+3] for i in range(K-2));slope=np.zeros(64)
            for step in range(1,REACH+1):
                at=REACH-step if left else step
                shifted=raw[at:at+K]
                observed=Counter(shifted[i:i+3] for i in range(K-2))
                for triple,index in TRIPLE.items():slope[index]+=step*(observed[triple]-baseline[triple])
            expected=[]
            for view in VIEWS:
                vector=slope@view;norm=np.linalg.norm(vector)
                expected.append(vector/norm if norm else None)
            direction.cache_clear()
            with a.activate():
                with a.window('one'):actual=direction(word,flank,left)
                for x,y in zip(actual,expected):np.testing.assert_array_equal(x,y)
                if actual[0] is not None:actual[0][0]=999
                direction.cache_clear()
                with a.window('two'):again=direction(word,flank,left)
                for x,y in zip(again,expected):np.testing.assert_array_equal(x,y)
        direction.cache_clear()
        self.assertEqual(a.snapshot()['counters']['directed_tangent.cross_window_hits'],2)

    def test_repeat_sources_keep_all_relative_placements(self):
        raw='ACGT'*40
        sources=[(Walk(1,False,0,0),raw),(Walk(2,False,0,12),raw)]
        original=WalkIndex(sources,('contiguous',),keep_sources=True).find(raw,3,-100,200)
        a=SharedAtlas(None)
        with a.activate():
            with a.window('one'):WalkIndex(sources,('contiguous',),keep_sources=True).find(raw,3,-100,200)
            with a.window('two'):shared=WalkIndex(sources,('contiguous',),keep_sources=True).find(raw,3,-100,200)
        self.assertEqual(shared,original)
        self.assertGreater(len(shared),2)

    def test_cross_seed_reuse_and_identical_logical_work(self):
        ix=MemoryIndex(fixture(5));a=SharedAtlas(ix)
        baseline=infer_seed(ix,'next',CFG)
        with a.activate():
            first=infer_seed(a,'seed',CFG);before=a.snapshot()
            second=infer_seed(a,'next',CFG);delta=a.delta(before)['counters']
            pair=infer_pair(a,first,second,CFG)
        self.assertEqual(science(second),science(baseline))
        self.assertEqual(pair['status'],'joined')
        for kind in ('source_projection','raw_overlap','paired_overlap','paired_geometry'):
            self.assertGreater(delta.get(kind+'.cross_window_hits',0),0,kind)
            self.assertGreater(delta.get(kind+'.cross_seed_group_hits',0),0,kind)
        self.assertEqual(delta['physical_rows_read'],0) # Complete identity/Q directory, not partial IDs.
        self.assertGreater(delta['quality_catalog.cross_window_hits'],0)
        cold=SharedAtlas(ix)
        with cold.activate():
            alone=infer_seed(cold,'next',CFG)
        self.assertEqual(science(alone),science(second))
        self.assertLess(delta['raw_overlap.executions'],cold.snapshot()['counters']['raw_overlap.executions'])

    def test_disabled_same_worker_and_caps_are_equivalent(self):
        ix=MemoryIndex(fixture());on=SharedAtlas(ix);off=SharedAtlas(ix,enabled=False)
        with on.activate():
            infer_seed(on,'seed',CFG)
            warm=infer_seed(on,'next',CFG)
            stopped=infer_seed(on,'next',CFG,InferenceLimits(max_structure_calls=100))
        with off.activate():
            plain=infer_seed(off,'next',CFG)
            cold_stop=infer_seed(off,'next',CFG,InferenceLimits(max_structure_calls=100))
        self.assertEqual(science(warm),science(plain))
        self.assertEqual(science(stopped),science(cold_stop))
        self.assertEqual(stopped['status'],'resource_unresolved')
        self.assertEqual(off.snapshot()['cache_entries'],0)

    def test_complete_physical_quality_catalog_replays_tighter_budget(self):
        rows=fixture(5)
        rows=[replace(r,q1='J'*150) if r.pair_id=='next.1' else r for r in rows]
        ix=MemoryIndex(rows);a=SharedAtlas(ix)
        with a.activate():
            warm_full=infer_seed(a,'seed',CFG)
            before=a.snapshot()
            warm_limited=infer_seed(a,'seed',CFG,InferenceLimits(max_quality_groups=2))
        cold_limited=infer_seed(ix,'seed',CFG,InferenceLimits(max_quality_groups=2))
        self.assertEqual(science(warm_limited),science(cold_limited))
        self.assertEqual(warm_limited['status'],'resource_unresolved')
        self.assertEqual(a.delta(before)['counters']['physical_rows_read'],0)
        self.assertEqual(warm_full['status'],'bounded_complete')
        b=SharedAtlas(ix)
        for _ in range(2):
            with self.assertRaises(CatalogLimit) as error:b.group_quality_catalog(1,max_classes=1)
            self.assertEqual(error.exception.read_rows,2)
        self.assertEqual(b.snapshot()['cache_entries'],0)

    def test_all_projection_offsets_and_views_retained(self):
        raw='ACGT'*40;a=SharedAtlas(None)
        for view,width in (('contiguous',25),('spaced',21)):
            expected=[(i,raw[i:i+width] if view=='contiguous' else raw[i:i+9]+raw[i+12:i+width])
                      for i in range(len(raw)-width+1)]
            with a.activate():
                with a.window('one'):one=list(tokens(raw,view,1))
                with a.window('two'):two=list(tokens(raw,view,1))
            self.assertEqual(one,expected);self.assertEqual(two,expected)
            self.assertGreater(len(one),len({word for _,word in one}))
        self.assertEqual(a.snapshot()['counters']['source_projection.cross_window_hits'],2)

    def test_scope_and_geometry_are_part_of_the_exact_request(self):
        a=SharedAtlas(None)
        with a.activate():
            with a.window('one'):
                mark_seed_group(('ACGT','TGCA'))
                self.assertTrue(agrees('ACGT','CGTA',1,3))
                self.assertFalse(agrees('ACGT','CGTA',0,3))
                self.assertTrue(paired_agrees('ACGT','CGTA',1))
                self.assertTrue(admissible_insert(CFG,230))
            with a.window('two'):
                mark_seed_group(('ACGT','TGCA')) # different ID, same sequence group
                self.assertTrue(agrees('ACGT','CGTA',1,3))
                self.assertFalse(admissible_insert(replace(CFG,maximum_insert=200),230))
        c=a.snapshot()['counters']
        self.assertEqual(c['raw_overlap.cross_window_hits'],1)
        self.assertEqual(c.get('raw_overlap.cross_seed_group_hits',0),0)
        self.assertEqual(c['paired_geometry.executions'],2)

    def test_bounded_memory_eviction_never_changes_results(self):
        a=SharedAtlas(None,max_bytes=2500,max_entries=2)
        with a.activate():
            for i in range(30):
                raw='A'*i+'C'
                self.assertTrue(agrees(raw,raw,0,1))
                self.assertLessEqual(a.snapshot()['charged_bytes'],2500)
                self.assertLessEqual(a.snapshot()['cache_entries'],2)
        self.assertGreater(a.snapshot()['counters']['evictions'],0)
        a.clear();self.assertEqual(a.snapshot()['charged_bytes'],0)
        zero=SharedAtlas(None,max_bytes=0)
        with zero.activate():self.assertTrue(agrees('A','A',0,1))
        self.assertEqual(zero.snapshot()['cache_entries'],0)

    def test_no_cache_of_incomplete_lookup_and_caller_cannot_mutate_cache(self):
        ix=MemoryIndex(fixture());a=SharedAtlas(ix)
        seq=ix.get('seed').r1
        for _ in range(2):
            with self.assertRaises(IndexLimit):a.lookup_groups([seq],max_groups=0)
        self.assertEqual(a.snapshot()['counters']['index_lookup_groups.executions'],2)
        first=a.lookup_groups([seq]);first.clear()
        self.assertGreater(len(a.lookup_groups(seq)),0)
        self.assertEqual(a.snapshot()['counters']['index_lookup_groups.hits'],1)
        with self.assertRaises(ValueError):a.lookup_groups(seq,max_groups=True)
        with self.assertRaises(ValueError):a.lookup_groups(seq,k=25.)

    def test_incomplete_native_work_receipt_is_not_stale(self):
        class RecordingIndex(MemoryIndex):
            def lookup_groups(self,*args,**kwargs):
                self.last_query_work={'complete':False,'postings_examined':7}
                raise IndexLimit('bounded retrieval')
        a=SharedAtlas(RecordingIndex(fixture()))
        a.last_query_work={'complete':True,'postings_examined':1}
        with self.assertRaises(IndexLimit):a.lookup_groups(['A'*150])
        self.assertEqual(a.last_query_work,{'complete':False,'postings_examined':7})

    def test_context_isolation_and_original_index_ownership(self):
        a=SharedAtlas(None)
        with a.activate():agrees('ACGT','ACGT',0,4)
        before=a.snapshot()
        agrees('ACGT','ACGT',0,4)
        self.assertEqual(a.snapshot(),before)
        with a:agrees('ACGT','ACGT',0,4)
        self.assertEqual(a.snapshot()['counters']['raw_overlap.hits'],1)


if __name__=='__main__':unittest.main()
