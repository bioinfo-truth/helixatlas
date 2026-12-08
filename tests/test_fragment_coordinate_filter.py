"""Literal exhaustive oracles for directed coordinates and old-order budgets."""
from dataclasses import replace
from itertools import product
from random import Random
import unittest

from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_coordinate_filter import boundary_offset_cloud,PairedCoordinateCloud
from scripts.fragment_seed_geometry import matching_offsets
from scripts.fragment_shared_atlas import SharedAtlas
from scripts.fragment_whole_inference import infer_seed,InferenceLimits
from scripts.fragment_pair_frontier import PairedFrontier
from helixatlas_path.solver import PairObservation
from tests.test_fragment_whole_inference import CFG,MemoryIndex,fixture


def chargeable(a,b,bounds=None):
    return a<=b and (bounds is None or bounds[0]<=a<=b<=bounds[1])


def geometry(a,b,cfg,length):
    return a<=b and cfg.minimum_insert<=length+b-a<=cfg.maximum_insert and (
        not cfg.allowed_inserts or length+b-a in cfg.allowed_inserts)


class CoordinateFilterTests(unittest.TestCase):
    def test_boundary_cloud_literal_all_offsets_and_repeats(self):
        rng=Random(173)
        pairs=[('ACGT'*12,'ACGT'*8),('A'*80,'A'*40),('','ACGT'),('ACGT','')]
        for _ in range(40):
            x=''.join(rng.choices('ACGT',k=45));pairs.append((x,x[rng.randrange(8):]+rng.choice('ACGT')))
        a=SharedAtlas(None,shape_pruning=True)
        with a.activate():
            for ref,raw in pairs:
                for minimum in (-1,0,1,4,25,38,90):
                    expected=[p for p in range(minimum-len(raw),len(ref)-minimum+1)
                              if agrees(ref,raw,p,minimum)]
                    cloud=boundary_offset_cloud(ref,raw,minimum)
                    self.assertTrue(set(expected)<=set(cloud))
                    self.assertEqual(list(matching_offsets(ref,raw,minimum)),expected)
        self.assertGreater(a.snapshot()['counters']['offset_filter.pruned_offsets'],0)

    def test_pair_points_and_budget_prefix_random_orders(self):
        rng=Random(174)
        for _ in range(80):
            left=rng.sample(range(-20,40),rng.randrange(3,18))
            right=rng.sample(range(-20,40),rng.randrange(3,18))
            cfg=replace(CFG,minimum_insert=154,maximum_insert=162,
                        allowed_inserts=() if rng.randrange(2) else (154,158,162))
            cloud=PairedCoordinateCloud(left,right,150,cfg)
            count=0;prefix={};expected=[]
            for a,b in product(left,right):
                count+=chargeable(a,b)
                if geometry(a,b,cfg,150):expected.append((a,b));prefix[a,b]=count
            actual=[];paid=0
            for a,b,credit in cloud.steps():
                paid+=credit
                if a is not None:
                    paid+=1;actual.append((a,b));self.assertEqual(paid,prefix[a,b])
            self.assertEqual(actual,expected);self.assertEqual(paid,count)

    def test_sorted_trunk_union_keeps_extra_points_and_budget(self):
        left=list(range(-8,18));right=list(range(-4,26))
        cfg=replace(CFG,minimum_insert=155,maximum_insert=159,allowed_inserts=(155,159))
        bounds=(-5,20);extra={(-10,-9),(2,3),(2,7),(19,25),(6,11),(3,8),(30,31)}
        original=sorted(set(product(left,right))|extra)
        cloud=PairedCoordinateCloud(left,right,150,cfg,bounds=bounds)
        expected={p for p in product(left,right) if chargeable(*p,bounds) and geometry(*p,cfg,150)}|extra
        count=0;prefix={}
        for p in original:
            count+=chargeable(*p,bounds)
            if p in expected:prefix[p]=count
        actual=[];paid=0
        for a,b,credit in cloud.steps_with_extra(extra):
            paid+=credit
            if a is not None:
                paid+=chargeable(a,b,bounds);actual.append((a,b));self.assertEqual(paid,prefix[a,b])
        self.assertEqual(actual,sorted(expected));self.assertEqual(paid,count)

    def test_whole_window_and_tight_budget_are_gate_invariant(self):
        ix=MemoryIndex(fixture(5))
        for limit in (InferenceLimits(),InferenceLimits(max_structure_calls=200)):
            a=SharedAtlas(ix,shape_pruning=False);b=SharedAtlas(ix,shape_pruning=True)
            with a.activate():old=infer_seed(a,'seed',CFG,limit)
            with b.activate():new=infer_seed(b,'seed',CFG,limit)
            old.pop('timings',None);new.pop('timings',None)
            self.assertEqual(new,old)

    def test_dense_frontier_retains_all_pair_options_pending_and_owners(self):
        cfg=replace(CFG,minimum_insert=154,maximum_insert=162,allowed_inserts=(154,158,162))
        seed=PairObservation('seed','A'*150,'T'*150)
        rows=[PairObservation(name,seed.r1,seed.r2) for name in ('p','p2')]
        graph=PairedFrontier(seed,8,rows,cfg)
        rng=Random(181);left=list(range(-10,26));right=list(range(-20,41))
        rng.shuffle(left);rng.shuffle(right)
        observations={0:{(False,0):dict.fromkeys(left),(False,1):dict.fromkeys(right)}}
        old=graph.resolve(observations)
        a=SharedAtlas(None,shape_pruning=True);paid=[]
        a.shape_logical_charge=paid.append
        with a.activate():new=graph.resolve(observations)
        self.assertEqual(new,old)
        self.assertEqual(graph.members[seed.r1,seed.r2],['p','p2'])
        self.assertGreater(len(new[0][seed.r1,seed.r2]),1)
        self.assertGreater(len(new[1]),0)
        positive=sum(b>=a for a,b in product(left,right))
        valid=sum(geometry(a,b,cfg,150) for a,b in product(left,right))
        self.assertEqual(sum(paid),positive-valid)
        self.assertEqual(a.snapshot()['counters']['paired_filter.pruned_points'],len(left)*len(right)-valid)


if __name__=='__main__':unittest.main()
