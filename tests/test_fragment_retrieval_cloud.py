"""Dense paired-start input, sparse alternatives and explicit residual scopes."""
from dataclasses import replace
from random import Random
import json
import unittest

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_retrieval_cloud import run_cloud,CloudLimits
from tests.test_fragment_whole_inference import MemoryIndex,CFG


def material(width=4,extra_copies=0):
    rng=Random(20261201);raw=''.join(rng.choices('ACGT',k=1000))
    alternative=raw[:245]+('A' if raw[245]!='A' else 'G')+raw[246:]
    def pair(name,a,b,template=raw,q='I'):
        return PairObservation(name,template[a:a+150],reverse_complement(template[b:b+150]),q*150,q*150)
    seed=pair('seed',200,280)
    rows=[seed]+[pair(f'grid.{a}.{b}',200+a,280+b) for a in range(width) for b in range(width)]
    rows += [pair('sparse.one',188,270,alternative),pair('sparse.two',197,283,alternative)]
    rows += [pair(f'copy.{i}',188,270,alternative) for i in range(extra_copies)]
    foreign=PairObservation('foreign',raw[200:250]+''.join(rng.choices('ACGT',k=100)),
                            ''.join(rng.choices('ACGT',k=150)),'I'*150,'I'*150)
    rows.append(foreign)
    return rows,pair,raw,alternative[245]


class RetrievalCloudTests(unittest.TestCase):
    def test_mate_partition_preserves_candidates_atoms_and_alleles(self):
        rows,_,_,_=material();ix=MemoryIndex(rows)
        old=run_cloud(ix,'seed',CFG)
        self.assertEqual(old,run_cloud(ix,'seed',CFG,mate_partition=False))
        new=run_cloud(ix,'seed',CFG,mate_partition=True)
        self.assertEqual(new['status'],old['status'])
        self.assertEqual(new['allele_support'],old['allele_support'])
        self.assertEqual(new['quality_classes'],old['quality_classes'])
        for key in ('first_group_ids','second_group_ids'):
            self.assertEqual(new['retrieval'][key],old['retrieval'][key])
        def poses(result,group,field):
            out=[]
            for p in group[field]:
                p=dict(p)
                if 'path_id' in p:p['path_id']=result['paths'][p['path_id']]['sequence']
                if 'path_ids' in p:p['path_ids']=[result['paths'][i]['sequence'] for i in p['path_ids']]
                out.append(json.dumps(p,sort_keys=True))
            return sorted(out)
        for a,b in zip(old['groups'],new['groups']):
            self.assertEqual(a['group_id'],b['group_id'])
            for field in ('candidate_layouts','registered_layouts','partial_candidates','outside_scope_candidates'):
                self.assertEqual(poses(old,a,field),poses(new,b,field),field)
        for field in ('trajectory_atoms','observed_steps'):
            def normalize(result):
                return [dict(p,path_ids=sorted(result['paths'][i]['sequence'] for i in p['path_ids'])) for p in result[field]]
            self.assertEqual(normalize(old),normalize(new))
        self.assertTrue(any(g.get('deferred_path_addresses') for g in new['groups']))
        self.assertLess(new['work']['query_word_probes'],old['work']['query_word_probes'])
        self.assertEqual(new['work']['structural_operations'],old['work']['structural_operations'])

    def test_one_mate_can_become_paired_in_the_second_scope(self):
        rows,pair,_,_=material()
        rows += [pair('extension',100,180),pair('one_then_both',40,120)]
        ix=MemoryIndex(rows)
        a=run_cloud(ix,'seed',CFG);b=run_cloud(ix,'seed',CFG,mate_partition=True)
        self.assertEqual(a['allele_support'],b['allele_support'])
        g=next(g for g in ix.iter_groups() if 'one_then_both' in {p.pair_id for p in ix.group_rows(g)})
        first=dict(zip(b['retrieval']['first_group_ids'],b['retrieval']['first_mate_masks']))
        second=dict(zip(b['retrieval']['second_group_ids'],b['retrieval']['second_mate_masks']))
        self.assertIn(first[g],(1,2));self.assertEqual(second[g],3)
        self.assertTrue(next(p for p in b['groups'] if p['group_id']==g)['registered_layouts'])

    def test_whole_index_single_mate_decoder_matches_unchanged_pair_decoder(self):
        from scripts.fragment_whole_index import WholeIndex
        pair=('ACGT'*37+'AC','TGCA'*37+'TG')
        def packed(raw):
            raw+='AA';base={b:i for i,b in enumerate('ACGT')}
            return bytes(sum(base[raw[i+j]]<<(6-2*j) for j in range(4)) for i in range(0,152,4))
        ix=object.__new__(WholeIndex)
        ix.manifest={'counts':{'sequence_groups':1}}
        ix._views={'sequences.bin':packed(pair[0])+packed(pair[1])}
        self.assertEqual(ix.group_sequences(0),pair)
        self.assertEqual(tuple(ix.group_mate_sequence(0,m) for m in(0,1)),pair)
        with self.assertRaises(ValueError):ix.group_mate_sequence(0,True)
        with self.assertRaises(KeyError):ix.group_mate_sequence(1,0)

    def test_sparse_allele_and_exact_physical_quality_locators(self):
        rows,_,_,base=material(extra_copies=20);ix=MemoryIndex(rows)
        r=run_cloud(ix,'seed',CFG)
        self.assertEqual(r['status'],'bounded_complete')
        site=next(s for s in r['allele_support'] if s['frame']=='paired' and s['site']==45)
        a=site['alleles'][base]
        self.assertEqual(a['physical_count'],22)
        self.assertEqual(len(a['high_quality_independent_starts']),2)
        self.assertIn(base,site['conditional_branch_alleles'])
        for member in a['members']:
            q=r['quality_classes'][member['quality_class_id']]
            if 'physical_ids' in q:ids=q['physical_ids']
            else:ids=[p.pair_id for p in ix.group_rows(q['group_id']) if p.q1==q['q1'] and p.q2==q['q2'] and p.pair_id not in q['excluded_ids']]
            self.assertEqual(len(ids),member['physical_count'])
            self.assertNotIn('q1',member)
        foreign=next(g for g in r['groups'] if 'foreign' in {p.pair_id for p in ix.group_rows(g['group_id'])})
        self.assertFalse(foreign['registered_layouts'])
        self.assertTrue(foreign['partial_candidates'])
        self.assertTrue(r['retrieval']['remote_tail_query_recipes'])
        json.dumps(r,allow_nan=False)

    def test_dense_unique_start_pairs_share_path_structure(self):
        rows,_,_,_=material(width=33)
        r=run_cloud(MemoryIndex(rows),'seed',CFG)
        self.assertEqual(r['status'],'bounded_complete')
        self.assertGreater(len(r['retrieval']['first_group_ids']),1024)
        self.assertGreater(sum(bool(g['registered_layouts']) for g in r['groups']),1024)
        self.assertLess(r['work']['structural_operations'],10000)
        self.assertGreater(r['work']['actual_operations'],r['work']['structural_operations'])
        self.assertLess(len(r['paths']),200)

    def test_quality_weakens_support_without_deleting_candidate(self):
        rows,_,_,base=material()
        rows=[replace(p,q1='!'*150,q2='!'*150) if p.pair_id=='sparse.two' else p for p in rows]
        r=run_cloud(MemoryIndex(rows),'seed',CFG)
        site=next(s for s in r['allele_support'] if s['frame']=='paired' and s['site']==45)
        self.assertIn(base,site['candidate_alleles'])
        self.assertEqual(site['alleles'][base]['physical_count'],2)
        self.assertEqual(len(site['alleles'][base]['high_quality_independent_starts']),1)
        self.assertNotIn(base,site['conditional_branch_alleles'])

    def test_second_scope_uses_only_first_paired_registered_paths(self):
        rows,pair,_,_=material()
        rows += [pair('extension',100,180),pair('second',0,60)]
        ix=MemoryIndex(rows);r=run_cloud(ix,'seed',CFG)
        g=next(g for g in ix.iter_groups() if 'second' in {p.pair_id for p in ix.group_rows(g)})
        self.assertNotIn(g,r['retrieval']['first_group_ids'])
        self.assertIn(g,r['retrieval']['second_group_ids'])
        self.assertTrue(next(x for x in r['groups'] if x['group_id']==g)['registered_layouts'])

    def test_all_resource_boundaries_keep_replay_addresses(self):
        rows,_,_,_=material(width=33);ix=MemoryIndex(rows)
        for cfg,limits in ((replace(CFG,budget=1),None),(replace(CFG,budget=500),None),
                           (CFG,CloudLimits(max_actual_operations=1)),
                           (CFG,CloudLimits(max_output_memberships=1))):
            r=run_cloud(ix,'seed',cfg,limits=limits)
            self.assertEqual(r['status'],'resource_unresolved')
            self.assertIn('first_query',r['retrieval'])
            self.assertFalse(r['retrieval']['complete_for_registered_source_scope'])
            if r['resource_stage']=='first_registration':
                self.assertEqual(set(r['unresolved_group_ids'])|{g['group_id'] for g in r['groups']},set(r['retrieval']['first_group_ids']))

    def test_repeat_and_symbolic_bridge_never_become_unique_origin(self):
        seed=PairObservation('seed','A'*150,'T'*150,'I'*150,'I'*150)
        ix=MemoryIndex([seed,replace(seed,pair_id='other')])
        r=run_cloud(ix,'seed',replace(CFG,allowed_inserts=(165,250)))
        self.assertEqual(r['skeleton']['bridge'],'symbolic')
        self.assertEqual(r['skeleton']['seed_offset_candidates'],[15,100])
        self.assertTrue(all(not g['registered_layouts'] for g in r['groups']))
        self.assertTrue(all(g['origin_unresolved'] for g in r['groups']))


if __name__=='__main__':unittest.main()
