"""Grade the frozen, reference-free source annotation after both prediction sets seal."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from scripts.fragment_whole_grade import Physical, sealed_report
from scripts.fragment_whole_index import WholeIndex
from scripts.fragment_whole_runstate import digest, fingerprint, pack, read_json, unpack, write_json

SUPPORTED = 'local_track_supported'
DISPOSITIONS = {SUPPORTED,'source_unresolved','alternative_context_observed','resource_unresolved'}


def bound_grade(sample, grade):
    summary=read_json(grade/'grade.json')
    if summary['sealed']['report_sha256']!=digest(sample/'report.json'):
        raise ValueError('Reference-grade input and sealed report differ')
    if any(digest(grade/name)!=checksum for name,checksum in summary['diagnostic_sha256'].items()):
        raise ValueError('A sealed reference-grade artifact changed')
    pairs=read_json(grade/'scored-pairs.json')
    if len(pairs)!=summary['total_join_pairs']:
        raise ValueError('Missing graded pair')
    return {tuple(r['seeds']):r for r in pairs},read_json(grade/'query-status.json')['mapped']


def reference_placement(seed, target, pose):
    if seed is None or target is None:
        return 'reference_unresolved'
    (left,right),flip=pose
    shift=((right+149,left) if flip else (left,right+149))
    sign=-1 if seed['reverse'] else 1
    projected=[seed['origin']+sign*d for d in shift]
    actual=[target['origin'],target['r2_left'] + (0 if target['reverse'] else 149)]
    if (seed['contig']==target['contig'] and projected==actual
            and target['reverse']==(seed['reverse']^flip)):
        return 'correct_placement'
    return 'wrong_placement'


def three_way(current):
    if not current:
        return 'not_recovered_in_new_phase'
    if len(current)==1:
        return next(iter(current))
    return 'differing_dispositions_by_allocation'


def status_table(subjects, observed):
    counts=Counter()
    for n in subjects:counts[three_way(observed.get(n,set()))]+=1
    return dict(physical_ids=len(subjects),by_current_disposition=dict(counts))


def single_phase_roster(scored):
    """Positive- and wrong-source denominators tied to the original single-phase site and seed."""
    events=defaultdict(lambda:defaultdict(set))
    for pair,row in scored.items():
        for p in row['physical_phases']:
            if p['remaining']!=1 or 'absolute_sites' not in p:
                continue
            key=(pair,p['reference_contig'],*p['absolute_sites'])
            for n,check in p['witnesses'].items():
                if check['status']=='physical_placement_disagrees':labels=['baseline_misplaced']
                elif check['status']=='calls_support_surviving_paths':
                    labels=['baseline_correct_bridge']
                    if p['status']=='contradicted_physical_witness':labels+=['baseline_correct_in_contested']
                    if p['status']=='all_reported_bridges_reference_supported':labels+=['baseline_correct_in_fully_supported']
                    if p['status']=='partially_reference_supported':labels+=['baseline_correct_in_partially_supported']
                else:labels=[]
                for label in labels:events[label][key].add(n)
    return events


def frame_comparison(old,new):
    baseline={k for k,r in old.items() if r['status']=='correct'}
    called={k for k,r in new.items() if r['frames']}
    before={k for k,r in old.items() if r['frames']}
    retained=[];changed=[];absent=[]
    for k in sorted(baseline):
        if k not in called:absent.append(k)
        elif new[k]['frames']==old[k]['frames'] and new[k]['status']=='correct':retained.append(k)
        else:changed.append(dict(seeds=k,old=old[k]['frames'],new=new[k]['frames'],grade=new[k]['status']))
    return dict(original_correct=len(baseline),unchanged_and_reference_correct=len(retained),
                original_correct_missing=absent,original_correct_changed=changed,
                newly_asserted=[dict(seeds=k,frames=new[k]['frames'],grade=new[k]['status']) for k in sorted(called-before)],
                current_frame_grades=dict(Counter(r['status'] for r in new.values())))


def annotation_for(blind, metas, meta, joined):
    if blind is None:
        if 'origin_evidence' not in joined:raise ValueError('Missing source annotation from sealed science')
        return joined['origin_evidence']
    row=metas[tuple(meta['seeds'])]
    p=blind/row['artifact']
    if row['source_join_sha256']!=meta['sha256'] or digest(p)!=row['sha256']:
        raise ValueError('Changed blind replay or original join')
    data=unpack(p)
    if data['identity']['origin_rule_sha256']!=row['origin_rule_sha256'] or data['identity']['seeds']!=meta['seeds']:
        raise ValueError('Blind replay reports an unexpected frozen source rule or seed')
    return data['annotation']


def grade_origin(baseline_sample,baseline_grade,sample,reference_grade,output,blind=None,index_dir=None):
    report,tasks,pairs,binding=sealed_report(sample)
    old,_=bound_grade(baseline_sample,baseline_grade);new,mapped=bound_grade(sample,reference_grade)
    if len(new)!=len(pairs):raise ValueError('Every sealed automatic join needs a grade')
    events=single_phase_roster(old)
    baseline_loci={k for cohort in events.values() for k in cohort}
    origin_manifest=None;metas={}
    if blind is not None:
        origin_manifest=read_json(blind/'sealed.json')
        if origin_manifest['source_report_sha256']!=binding['report_sha256']:raise ValueError('Different blind inputs')
        metas={tuple(row['seeds']):row for row in origin_manifest['pairs']}
        if set(metas)!=set(new):raise ValueError('Unsealed prediction denominator')
    identity=dict(report_sha256=binding['report_sha256'],science_sha256=binding['science'],
                  baseline_grade=digest(baseline_grade/'grade.json'),reference_grade=digest(reference_grade/'grade.json'),
                  blind_prediction=digest(blind/'sealed.json') if blind else None,grader_sha256=digest(__file__))
    if output.exists():
        old_result=read_json(output/'origin-grade.json')
        if old_result['identity']!=identity or any(digest(output/p)!=v for p,v in old_result['artifacts'].items()):
            raise ValueError('Destination belongs to a different source run')
        return old_result
    cohorts=defaultdict(lambda:defaultdict(set))
    source_ids=defaultdict(lambda:defaultdict(set));source_counts=defaultdict(Counter)
    phase_counts=Counter();option_counts=Counter();recovery=Counter();reasons=Counter()
    role_tally=Counter();truth_dispositions=defaultdict(set);owner_rows=[];recovered=set()
    evidence=defaultdict(lambda:defaultdict(lambda:Counter()))
    examples={}
    with WholeIndex(index_dir or sample/'index_store') as index:
        if report['input_sha256']!=[i['sha256'] for i in index.manifest['inputs']] or report['counts']!=index.manifest['counts']:
            raise ValueError('Source index is not bound to the scientific report')
        physical=Physical(index)
        for meta,item in pairs:
            k=tuple(meta['seeds']);n,m=k
            annot=annotation_for(blind,metas,meta,item)
            current=new[k]
            if annot['input_status']!=item['status'] or len(annot['allocations'])!=len(item.get('allocations',[])):
                raise ValueError('Source annotation allocation and prediction differ')
            for ai,(allocation,au) in enumerate(zip(item.get('allocations',[]),annot['allocations'],strict=True)):
                owners=au['owners'];poses=allocation['owners']
                if owners.keys()!=poses.keys():raise ValueError('Missing source owner denominator')
                by_role={r:physical.role(r,[tasks[n],tasks[m]]) for r in owners}
                decisions={}
                for role,physical_ids in by_role.items():
                    label=owners[role]['status'];reason=owners[role]['reason']
                    if label not in DISPOSITIONS:raise ValueError('Unrecognized source decision')
                    role_tally[label]+=1
                    for owner in physical_ids:
                        if owner in decisions and decisions[owner]!=(label,pose_identity(poses[role])):
                            raise ValueError('Source policies disagree for the same physical owner')
                        if owner in decisions:continue
                        decisions[owner]=(label,pose_identity(poses[role]))
                        correct=reference_placement(mapped.get(n),mapped.get(owner),poses[role])
                        source_counts[label][correct]+=1;source_ids[label][correct].add(owner)
                        reasons[label,reason]+=1
                        owner_rows.append(dict(seeds=k,allocation=ai,id=owner,role=role,pose=poses[role],decision=label,reason=reason,reference=correct))
                        if (label,correct) not in examples:examples[label,correct]=owner_rows[-1]
                phase_grade=[p for p in current['physical_phases'] if p['allocation']==ai]
                for pi,(ph,grade,ref) in enumerate(zip(allocation['phases'],phase_grade,au['phase_bridge_set'],strict=True)):
                    bset=au['bridge_sets'][ref]
                    if sorted(ph['bridge_ids'])!=sorted(bset['candidate_roles']):raise ValueError('Candidate bridge denominator changed')
                    accepted=set(bset['usable_roles'])
                    if accepted!={role for role in ph['bridge_ids'] if owners[role]['status']==SUPPORTED}:
                        raise ValueError('Usable bridge subset disagrees with owner decisions')
                    physical_candidates={i for role in ph['bridge_ids'] for i in by_role[role]}
                    if set(grade['witnesses'])!=physical_candidates:raise ValueError('Reference source ledger and original physical roles disagree')
                    if grade['phase']!=pi or grade['sites']!=ph['sites']:
                        raise ValueError('Scored phase pointer changed')
                    accepted_options=[o for o in ph['options'] if not set(o['contradicted_by'])&accepted]
                    option_counts[ph['remaining'],len(accepted_options)]+=1
                    support={i for role in accepted for i in by_role[role]}
                    grades={i:grade['witnesses'][i]['status'] for i in support}
                    if 'absolute_sites' in grade:
                        key=(k,grade['reference_contig'],*grade['absolute_sites'])
                        if key in baseline_loci:
                            recovered.add(key)
                            for label,cohort in events.items():
                                if key not in cohort:continue
                                for i in cohort[key]&physical_candidates:
                                    phase_decision=decisions[i][0]
                                    cohorts[label][i].add(phase_decision)
                                    evidence[label][i][phase_decision]+=1
                    if ph['remaining']==1:
                        phase_counts['original_single_phase_records']+=1
                        label='no_usable_source' if not support else 'usable_source_present'
                        phase_counts[label]+=1
                        if label=='usable_source_present':
                            phase_counts['retained_reference_misplaced_source']+=any(z=='physical_placement_disagrees' for z in grades.values())
                            phase_counts['has_reference_correct_joint_bases']+=any(z=='calls_support_surviving_paths' for z in grades.values())
                            phase_counts['has_two_reference_correct_haplotypes']+=(len({grade['witnesses'][i]['bases'] for i,z in grades.items() if z=='calls_support_surviving_paths'})>=2)
                    if len(accepted_options)==1:
                        recovery['single_phase_after_using_only_source_supported_bridges']+=1
                        recovery['with_known_wrong_usable_bridge']+=any(z=='physical_placement_disagrees' for z in grades.values())
    cohort_summary={};roster_detail={}
    for label,cohort in events.items():
        original=set().union(*cohort.values())
        cohort_summary[label]=status_table(original,cohorts[label])
        roster_detail[label]={i:dict(evidence[label][i]) for i in sorted(original)}
    output.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=output.parent,prefix='.origin-score-') as temp:
        work=Path(temp)/'result';work.mkdir()
        pack(work/'physical-owners.json.gz',owner_rows);write_json(work/'original-bridge-ids.json',roster_detail)
        out=dict(identity=identity,frames=frame_comparison(old,new),original_single_phase_bridge_cohorts=cohort_summary,
                 original_grade_loci_with_covered_source_claims=len(baseline_loci),same_seed_and_locus_recovered=len(recovered),
                 role_placements_by_decision=dict(role_tally),physical_allocation_decisions={k:dict(v) for k,v in source_counts.items()},
                 distinct_physical_ids_per_category={k:{z:len(owners) for z,owners in v.items()} for k,v in source_ids.items()},
                 physical_reason_counts={f'{k}/{z}':v for (k,z),v in reasons.items()},
                 phase_support=dict(phase_counts),conditional_option_diagnostic=dict(recovery),
                 original_to_source_supported_option_counts={f'{a}=>{b}':v for (a,b),v in option_counts.items()},
                 scope='Strict post-seal reference audit on one previously revealed library; dropping unresolved bridges widens phase option sets only. Physical track support is conditional on observed context.',
                 examples=list(examples.values()),artifacts={p.name:digest(p) for p in work.iterdir()})
        write_json(work/'origin-grade.json',out)
        work.rename(output)
    return out


def pose_identity(p):return tuple(p[0]),bool(p[1])


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    for name in ('baseline_sample','baseline_grade','sample','reference_grade','output'):
        p.add_argument(name,type=Path)
    p.add_argument('--blind',type=Path);p.add_argument('--index-dir',type=Path)
    args=p.parse_args()
    outcome=grade_origin(**vars(args))
    print(json.dumps(outcome,indent=2))
