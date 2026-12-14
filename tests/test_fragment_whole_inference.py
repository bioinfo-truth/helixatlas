"""Small full-pool controls for the whole-library inference boundary."""
from collections import defaultdict
from dataclasses import replace
import json
import random
import unittest

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_whole_inference import (
    InferenceLimits, NominationPlan, _digest, _quality, _subset,
    infer_seed, infer_pair, index_fingerprint, iter_physical_ids,
    iter_seed_tasks, merge_memberships, suggest_neighbors,
)
from scripts.fragment_integrated_local import integrated_window
from scripts.fragment_trunk_links import trunk_patches


class IndexLimit(RuntimeError):
    pass


class MemoryIndex:
    """Exhaustive exact lookup, independent of the production disk postings."""
    def __init__(self, rows):
        self.rows = {r.pair_id: r for r in rows}
        grouped = defaultdict(list)
        for row in rows:
            grouped[row.r1, row.r2].append(row)
        self.groups = dict(enumerate(grouped.values()))
        self.manifest = dict(schema='test', inputs=[dict(sha256=_digest(sorted(self.rows)))])

    def get(self, name): return self.rows[name]
    def iter_groups(self): return iter(self.groups)
    def group_rows(self, g): return iter(self.groups[g])
    def group_size(self, g): return len(self.groups[g])
    def group_sequences(self, g): return self.groups[g][0].r1, self.groups[g][0].r2
    def lookup_groups(self, sequences, *, k=25, max_groups=None):
        words = {s[i:i+k] for s in sequences for i in range(len(s)-k+1)}
        answer = []
        for g in self.groups:
            pair = self.group_sequences(g)
            if any(s[i:i+k] in words for raw in pair for s in (raw,reverse_complement(raw))
                   for i in range(len(s)-k+1)):
                answer.append(g)
        if max_groups is not None and len(answer)>max_groups:
            raise IndexLimit('all matching groups exceed budget')
        return answer


def fixture(copies=3):
    rng = random.Random(58711)
    template = ''.join(rng.choices('ACGT',k=600))
    positions = [('seed',0,80,1), ('next',15,85,copies), ('far',55,135,2)]
    return [PairObservation(name if i==0 else f'{name}.{i}',template[a:a+150],
                           reverse_complement(template[b:b+150]),'I'*150,'I'*150)
            for name,a,b,n in positions for i in range(n)]


CFG = GrowthConfig(overlap=38,minimum_insert=150,maximum_insert=302,
    minimum_start=-350,maximum_start=400,maximum_hops=12,budget=300000,
    factor_registered_proofs=True)


class WholeInferenceTests(unittest.TestCase):
    def test_fingerprint_content_not_build_location_or_clock(self):
        a = dict(schema='s',inputs=[dict(path='/a',sha256='abc',bytes=3)],
                 settings=dict(inputs=[dict(path='/a',sha256='abc')],length=150),
                 files={'data':dict(bytes=8,sha256='def')},stages={'x':{'seconds':1}},
                 qc_receipt=dict(path='/a/qc',sha256='varies'))
        b = json.loads(json.dumps(a)); b['inputs'][0]['path']='/b'
        b['settings']['inputs'][0]['path']='/b'; b['stages']['x']['seconds']=9
        b['qc_receipt']={'path':'/b/qc','sha256':'different'}
        self.assertEqual(index_fingerprint(a),index_fingerprint(b))
        b['inputs'][0]['sha256']='changed'
        self.assertNotEqual(index_fingerprint(a),index_fingerprint(b))

    def test_full_pool_and_index_window_agree(self):
        rows=fixture(1); ix=MemoryIndex(rows)
        result=infer_seed(ix,'seed',CFG)
        self.assertEqual(result['status'],'bounded_complete')
        first,patch,_=trunk_patches({'seed':(rows[0].r1,rows[0].r2)},rows)
        baseline=integrated_window(rows[0],first['seed'],patch['seed'],ix.rows,CFG)
        for key in ('status','minimum_paths','candidates','supported','explanations'):
            self.assertEqual(result['window'][key],baseline[key],key)
        self.assertTrue(result['evidence_boundary']['complete_superset'])

    def test_repeated_task_science_is_identical_and_reciprocal_join(self):
        ix=MemoryIndex(fixture())
        a=infer_seed(ix,'seed',CFG); b=infer_seed(ix,'seed',CFG)
        a.pop('timings'); b.pop('timings')
        self.assertEqual(a,b)
        other=infer_seed(ix,'next',CFG)
        linked=infer_pair(ix,a,other,CFG)
        self.assertEqual(linked['status'],'joined')
        self.assertTrue(any(n['seed']=='next' for n in suggest_neighbors(ix,a,CFG)))

    def test_alias_mass_and_seed_exclusion(self):
        ix=MemoryIndex(fixture(12))
        task=infer_seed(ix,'next',CFG)
        self.assertEqual(task['status'],'bounded_complete')
        self.assertEqual(task['physical_counts']['candidates_excluding_seed'],14)
        owners=merge_memberships(task['role_memberships'].values())
        ids=list(iter_physical_ids(ix,owners))
        self.assertEqual(set(ids),set(ix.rows))
        self.assertEqual(len(ids),len(set(ids)))

    def test_membership_union_preserves_finite_exceptions(self):
        ix=MemoryIndex(fixture(4)); rows=list(ix.group_rows(1))
        a=dict(index_group=1,index_fingerprint=index_fingerprint(ix),quality_key=_quality(rows[0]),
               quality_signature=[rows[0].q1,rows[0].q2],physical_count=4,
               quality_class_physical_count=4,representative_ids=[r.pair_id for r in rows[:2]])
        left=_subset(a,excluded=['next']); right=_subset(a,included=['next'])
        union=merge_memberships([left,right,left])
        self.assertEqual(union[0]['physical_count'],4)
        self.assertEqual(set(iter_physical_ids(ix,union)),{r.pair_id for r in rows})
        self.assertEqual(merge_memberships([_subset(a,included=['next'])]*2)[0]['physical_count'],1)

    def test_caps_are_explicit_not_partial_windows(self):
        ix=MemoryIndex(fixture())
        for limits in (InferenceLimits(max_sequence_groups=1),InferenceLimits(max_structure_calls=1)):
            result=infer_seed(ix,'seed',CFG,limits)
            self.assertEqual(result['status'],'resource_unresolved')
            self.assertIsNone(result['window'])

    def test_nomination_has_complete_mass_and_unexamined_shape(self):
        rows=fixture()+[PairObservation('invalid','N'*150,'A'*150)]
        ix=MemoryIndex(rows)
        tasks=list(iter_seed_tasks(ix,CFG,NominationPlan(max_morphology_groups=0)))
        self.assertEqual(sum(t['physical_members'] for t in tasks),len(rows))
        self.assertTrue(all(t['structure_key'] for t in tasks))
        self.assertTrue(any(t['status']=='ineligible' for t in tasks))
        self.assertTrue(all(t['morphology_status']!='observed' for t in tasks))
        json.dumps(tasks)

    def test_input_order_does_not_define_evidence_boundary(self):
        rows=fixture(); a=infer_seed(MemoryIndex(rows),'seed',CFG)
        shuffled=[rows[0],*reversed(rows[1:])]
        b=infer_seed(MemoryIndex(shuffled),'seed',CFG)
        for key in ('status','minimum_paths','supported','candidates','explanations'):
            self.assertEqual(a['window'][key],b['window'][key])


if __name__=='__main__': unittest.main()
