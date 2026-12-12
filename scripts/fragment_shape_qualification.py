"""Independent PE150 reference qualification of two complete, sealed shape-search runs."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from scripts.fragment_stage4_opportunity import calls_from_sam
from scripts.fragment_stage4_score import evaluate, reference_pose
from scripts.fragment_whole_grade import COMP, Physical, absolute_phase, map_physical, ref_anchor, sealed_report
from scripts.fragment_whole_index import IndexLimit, WholeIndex
from scripts.fragment_whole_runstate import digest, pack, read_json, unpack, write_json

MIN_START, MAX_BASE = -350, 549
MAX_SPARSE_GROUPS, MAX_SPARSE_IDS, CHUNK = 4096, 200000, 16000


def survey_interval(anchor, contig_length):
    sign=-1 if anchor['reverse'] else 1
    a,b=sorted(anchor['origin']+sign*x for x in (MIN_START,MAX_BASE))
    return max(1,a),min(contig_length,b)


def public_alleles(task,anchor):
    """Observed, independently-started alleles in the same 1-based reference orientation."""
    window=task.get('window') or {}
    out={}
    for item in window.get('allele_support',[]):
        bases=item['confirmed']
        if len(bases)<2:continue
        i=anchor['origin']+(-1 if anchor['reverse'] else 1)*item['site']
        out[i]=sorted(b.translate(COMP) if anchor['reverse'] else b for b in bases)
    return out


def predicted_sparse(task,anchor):
    out={}
    for item in (task.get('window') or {}).get('allele_support',[]):
        observed={base:{tuple(start) for start in starts} for base,starts in item['high_quality_paired_starts'].items()
                  if base in item['confirmed']}
        sparse=sparse_allele(observed)
        if sparse is not None:
            site=anchor['origin']+(-1 if anchor['reverse'] else 1)*item['site']
            out[site]=sparse['minority'].translate(COMP) if anchor['reverse'] else sparse['minority']
    return out


def sparse_allele(counter):
    supported=sorted((len(starts),base) for base,starts in counter.items() if len(starts)>=2)
    if len(supported)!=2 or supported[1][0]<2*supported[0][0]:return None
    return dict(minority=supported[0][1],minority_starts=supported[0][0],
                majority=supported[1][1],majority_starts=supported[1][0])


def reference_contigs(panel):
    seqs={};parts=[];current=None
    with panel.open() as f:
        for line in f:
            if line.startswith('>'):
                if current is not None:seqs[current]=''.join(parts)
                current=line[1:].strip().split()[0];parts=[]
            else:parts.append(line.strip().upper())
    if current is not None:seqs[current]=''.join(parts)
    return seqs


def sparse_audit(index,models,positions,panel,exe,work):
    """Independently recruit at the nominated reference coordinates; score missing branches too."""
    seed_ids=sorted(set().union(*(set(tasks) for _,tasks,_ in models.values())))
    seqs=reference_contigs(panel);window_records={};groups_by_seed={};group_to_seeds=defaultdict(list)
    for seed in seed_ids:
        if seed not in positions:
            window_records[seed]=dict(status='seed_reference_unresolved');continue
        a=ref_anchor(positions[seed]);seq=seqs[a['contig']];lo,hi=survey_interval(a,len(seq))
        rec=dict(reference_contig=a['contig'],interval=[lo,hi],anchor=a)
        try:groups=index.lookup_groups([seq[lo-1:hi]],k=38,max_groups=MAX_SPARSE_GROUPS)
        except IndexLimit:
            window_records[seed]=rec|dict(status='reference_group_limit');continue
        count=sum(index.group_size(g) for g in groups)
        if count>MAX_SPARSE_IDS:
            window_records[seed]=rec|dict(status='reference_physical_limit',physical_ids=count);continue
        groups_by_seed[seed]=groups
        for g in groups:group_to_seeds[g].append(seed)
        window_records[seed]=rec|dict(status='eligible',sequence_groups=len(groups),physical_ids=count)
    del seqs
    per_name={n:seeds for g,seeds in group_to_seeds.items() for n in index.group_ids(g)}
    sparse=work/'sparse';sparse.mkdir()
    writes={};names=sorted(per_name);mapped_counts=Counter();remap=Counter();chunks=[]
    with TemporaryDirectory(dir=sparse) as scratch:
        scratch=Path(scratch)
        output_ids={seed:str(i) for i,seed in enumerate(sorted(groups_by_seed))}
        for seed,number in output_ids.items():writes[seed]=gzip.open(scratch/f'{number}.gz','wt',compresslevel=1)
        try:
            for offset in range(0,len(names),CHUNK):
                dest=sparse/f'chunk-{offset//CHUNK:04d}';dest.mkdir()
                block=set(names[offset:offset+CHUNK])
                mapped,why=map_physical(index,block,panel,exe,dest)
                mapped_counts['queried']+=len(block);mapped_counts['strictly_mapped']+=len(mapped)
                mapped_counts.update({f'unresolved/{x}':n for x,n in Counter(r for reasons in why.values() for r in reasons).items()})
                for n,pos in mapped.items():
                    if n in positions:
                        remap['compared']+=1
                        remap['different']+=ref_anchor(pos)!=ref_anchor(positions[n])
                    one,two=pos[:2];record=None
                    for seed in per_name[n]:
                        region=window_records[seed]
                        if one[2]!=region['reference_contig']:continue
                        lo,hi=region['interval']
                        if not any(int(m[3])<=hi and int(m[3])+149>=lo for m in (one,two)):continue
                        if record is None:
                            record=json.dumps([n,one[:11],two[:11]],separators=(',',':'))+'\n'
                        writes[seed].write(record)
                for path in dest.glob('queries-*.fastq'):path.unlink()
                chunks.append(dict(ordinal=offset//CHUNK,ids=len(block),strict=len(mapped),
                                   sam_sha256=digest(dest/'reference.sam.gz')))
        finally:
            for f in writes.values():f.close()
        statuses={model:Counter() for model in models};unique=defaultdict(set)
        for seed,number in output_ids.items():
            reg=window_records[seed];lo,hi=reg['interval']
            support=defaultdict(lambda:defaultdict(dict))
            with gzip.open(scratch/f'{number}.gz','rt') as f:
                for line in f:
                    n,a,b=json.loads(line)
                    start=tuple(int(m[3])+149*bool(int(m[1])&16) for m in (a,b))+(bool(int(a[1])&16),)
                    for pos,base in calls_from_sam(a,b).items():
                        if lo<=pos<=hi:support[pos][base].setdefault(start,n)
            truth={i:z for i,b in support.items() if (z:=sparse_allele(b)) is not None}
            reg['sparse_reference_sites']=[dict(site=i,**z,minority_start_representatives=[
                dict(paired_start=start,id=n) for start,n in sorted(support[i][z['minority']].items())])
                for i,z in sorted(truth.items())]
            reg['models']={}
            for model,(_,tasks,_) in models.items():
                state=tasks.get(seed,{}).get('status','not_nominated')
                predicted=public_alleles(tasks.get(seed,{}),reg['anchor'])
                recovered=sorted(i for i,z in truth.items() if {z['minority'],z['majority']}<=set(predicted.get(i,[])))
                # An emitted branch can be tested for independent two-start support
                # even if the assay finds a balanced (non-sparse) branch there.
                assessed={i:b for i,b in predicted.items() if lo<=i<=hi}
                supported=[i for i,b in assessed.items() if all(len(support[i][base])>=2 for base in b)]
                called_sparse={i:b for i,b in predicted_sparse(tasks.get(seed,{}),reg['anchor']).items() if lo<=i<=hi}
                confirmed_sparse=[i for i,b in called_sparse.items() if i in truth and truth[i]['minority']==b]
                c=statuses[model];c['scorable_seed_windows']+=1;c['sparse_seed_locus_opportunities']+=len(truth)
                c['sparse_seed_loci_recovered']+=len(recovered);c['all_called_biallelic_or_more_in_band']+=len(assessed)
                c['called_alleles_independently_supported_at_two_or_more_starts']+=len(supported)
                c['reported_sparse_alleles_in_band']+=len(called_sparse)
                c['reported_sparse_allele_and_imbalance_reproduced']+=len(confirmed_sparse)
                c['complete_scorable_windows']+=state=='bounded_complete'
                c['opportunities_with_complete_window']+=len(truth) if state=='bounded_complete' else 0
                unique['assayed'].update((reg['reference_contig'],i,z['minority'],z['majority']) for i,z in truth.items())
                unique[model].update((reg['reference_contig'],i,truth[i]['minority'],truth[i]['majority']) for i in recovered)
                reg['models'][model]=dict(status=state,predicted=assessed,sparse_recovered=recovered,all_alleles_start_supported=supported,
                                          published_sparse_alleles=called_sparse,sparse_allele_and_imbalance_reproduced=confirmed_sparse)
    pack(sparse/'window-evidence.json.gz',window_records)
    result=dict(raw_seed_denominator=len(seed_ids),interval_states=dict(Counter(r['status'] for r in window_records.values())),
                unique_recruited_physical_ids=len(names),strict_mapping=dict(mapped_counts),repeated_reference_checks=dict(remap),
                distinct_site_allele_pairs={k:len(v) for k,v in unique.items()},results={k:dict(v) for k,v in statuses.items()},
                complete_chunk_receipts=chunks,observability='Independent strict reference survey in the union of sealed local seed bands; bounded exact-38 retrieval.')
    write_json(sparse/'summary.json',result)
    return result


def inspect_model(model,index,tasks,joined_rows,positions):
    physical=Physical(index)
    windows={n:t.get('window') or {} for n,t in tasks.items()}
    frames=Counter();source=Counter();phase=Counter();classes=Counter();unique=defaultdict(set);records=[]
    for meta,raw in joined_rows:
        k=tuple(meta['seeds']);expanded=physical.expand_join(meta,raw,tasks);frame=evaluate(expanded,windows,positions)
        frames[frame['status']]+=1
        rec=dict(seeds=k,scientific_status=raw['status'],frames=raw.get('frames',[]),reference_frame_grade=frame['status'],
                 truth_frame=frame.get('reference'),local_status=frame['local_status'],conditional_frames=raw.get('conditional_frames',[]),
                 scoped_promotions=frame.get('joint_owner_score',{}),conditional_frame_truth_retained=None,owners=[],phases=[])
        if rec['conditional_frames'] and frame['status']!='reference_unresolved':
            rec['conditional_frame_truth_retained']=frame.get('reference') in rec['conditional_frames']
        origin=raw.get('origin_evidence',{})
        for ai,(a,public) in enumerate(zip(raw.get('allocations',[]),origin.get('allocations',[]),strict=True)):
            lifted=expanded['allocations'][ai]
            checked_frame=('reference_unresolved' if any(n not in positions for n in k) else
                           'correct' if frame.get('reference')==a['frame'] else 'wrong')
            if a['owners'].keys()!=public['owners'].keys():raise ValueError('Incomplete source-owner table')
            role_ids={r:physical.role(r,[tasks[n] for n in k]) for r in a['owners']}
            statuses={}
            for role,ids in role_ids.items():
                decision=public['owners'][role]['status'];pose=a['owners'][role]
                for n in ids:
                    if n in statuses:
                        if statuses[n]!=decision:raise ValueError('Physical source decision differs across aliases')
                        continue
                    statuses[n]=decision
                    truth='unscorable' if k[0] not in positions or n not in positions else (
                        'correct' if reference_pose(positions[k[0]],positions[n])==pose else 'wrong')
                    source[f'{decision}/{truth}']+=1;unique[f'{decision}/{truth}'].add(n)
                    rec['owners'].append(dict(allocation=ai,id=n,role=role,status=decision,reason=public['owners'][role]['reason'],reference=truth))
            for pi,(original,closed) in enumerate(zip(a['phases'],public['source_phase_options'],strict=True)):
                bset=public['bridge_sets'][closed['candidate_bridge_set']];used=set(bset['usable_roles'])
                if set(bset['candidate_roles'])!=set(original['bridge_ids']) or used!={r for r in original['bridge_ids'] if public['owners'][r]['status']=='local_track_supported'}:
                    raise ValueError('Public bridge roles do not reconcile')
                opts=[]
                for option,published in zip(original['options'],closed['options'],strict=True):
                    reject=[n for n in option['contradicted_by'] if n not in original['bridge_ids'] or n in used]
                    if published['remaining_blockers']!=reject or published['paths']!=option['paths']:raise ValueError('Incorrect public phase blocker or path')
                    opts.append(dict(option,contradicted_by=reject))
                survivors=[i for i,opt in enumerate(opts) if not opt['contradicted_by']]
                if survivors!=closed['admissible_option_indices'] or len(survivors)!=closed['remaining']:raise ValueError('Incorrect public phase set')
                classes[f"{original['remaining']}=>{len(survivors)}"]+=1
                candidates=set(lifted['phases'][pi]['bridge_ids']);usable={n for r in used for n in role_ids[r]}
                ph=dict(allocation=ai,phase=pi,sites=original['sites'],seed_frame=checked_frame,original_remaining=original['remaining'],remaining=len(survivors),
                        candidate_physical_ids=sorted(candidates),usable_physical_ids=sorted(usable))
                if len(survivors)==1:
                    phase['all_published_single_option']+=1
                    phase[f'single_frame/{checked_frame}']+=1
                if k[0] in positions:
                    contig,coords,paths=absolute_phase(positions[k[0]],dict(original,options=opts))
                    seen={};unscored=[];wrong=[];allele_conflict=[]
                    for n in sorted(usable):
                        if n not in positions:unscored.append(n);continue
                        if reference_pose(positions[k[0]],positions[n])!=lifted['owners'][n]:wrong.append(n);continue
                        calls=calls_from_sam(*positions[n][:2])
                        if not all(i in calls for i in coords):unscored.append(n);continue
                        bases=''.join(calls[i] for i in coords);seen[n]=bases
                        if survivors and bases not in {h for option in paths for h in option}:allele_conflict.append(n)
                    ph.update(contig=contig,reference_sites=coords,paths=paths,observed_bases=seen,wrong_physical_origins=wrong,
                              unresolved_or_missing_q20=unscored,bases_conflicting_with_survivors=allele_conflict)
                    if len(survivors)==1 and checked_frame=='correct':
                        phase['single_option']+=1;phase['single_with_any_wrong_origin']+=bool(wrong)
                        phase['single_with_any_allele_contradiction']+=bool(allele_conflict)
                        phase['single_with_any_compatible_molecule']+=bool(set(seen.values())&set(paths[0]))
                        phase['single_with_both_haplotypes_observed']+=set(paths[0])<=set(seen.values())
                rec['phases'].append(ph)
        records.append(rec)
    return dict(joins=len(records),seed_frames=dict(frames),physical_source_allocations=dict(source),
                distinct_physical_ids_by_source_truth={k:len(v) for k,v in unique.items()},
                public_phase_option_counts=dict(classes),single_phase_evidence=dict(phase)),records


def full_field_comparison(models,roots):
    """Compare every uncompressed seed and join field, counting operational differences separately."""
    def walk(a,b,path,changed):
        if a==b:return
        if isinstance(a,dict) and isinstance(b,dict):
            for name in a.keys()|b.keys():
                key=path+(name,)
                if name not in a or name not in b:changed[key]+=1
                else:walk(a[name],b[name],key,changed)
        elif isinstance(a,list) and isinstance(b,list):
            if len(a)!=len(b):changed[path+('length',)]+=1
            for left,right in zip(a,b):walk(left,right,path+('[]',),changed)
        else:changed[path]+=1
    out={}
    for kind in ('windows','pairs'):
        tables={}
        for model,(report,_,_) in models.items():
            tables[model]=report['windows'] if kind=='windows' else {tuple(r['seeds']):r for r in report['pairs']}
        left,right=tables['shared'],tables['shape-search'];counts=Counter();details=[]
        for key in sorted(left.keys()|right.keys()):
            if key not in left or key not in right:
                counts['missing_scientific_item']+=1;details.append(dict(key=key,missing='shared' if key not in left else 'shape-search'));continue
            counts['compared']+=1
            if left[key]['sha256']==right[key]['sha256']:
                counts['all_fields_identical']+=1;continue
            a=unpack(roots['shared']/left[key]['artifact']);b=unpack(roots['shape-search']/right[key]['artifact'])
            changed=Counter();walk(a,b,(),changed)
            if not changed:
                counts['all_fields_identical']+=1;continue
            operational=lambda p: p[:2]==('task','work') or p[:3]==('task','window','work') or p[:1]==('work',)
            scope='only_work_counters_differ' if all(operational(p) for p in changed) else 'scientific_fields_differ'
            counts[scope]+=1
            details.append(dict(key=key,classification=scope,all_differing_paths={'.'.join(p):v for p,v in sorted(changed.items())}))
        out[kind]=dict(counts=dict(counts),items=details)
    return out


def qualify(root,baseline,candidate,output,stage):
    checkpoints={k:sealed_report(p) for k,p in [('shared',baseline),('shape-search',candidate)]}
    ready=read_json(root/'ready.json');panel=Path(ready['reference']);exe=stage/'tools/minimap2-2.30/minimap2'
    if digest(panel)!=ready['reference_sha256'] or digest(root/'calibration.json')!=ready['calibration_sha256']:
        raise ValueError('Frozen reference or held-out geometry changed')
    identity=dict(ready=digest(root/'ready.json'),library=ready['run'],mapper_sha256=digest(exe),reference_sha256=digest(panel),
                  reports={k:v[3]['report_sha256'] for k,v in checkpoints.items()},grader=digest(__file__))
    if output.exists():
        old=read_json(output/'qualification.json')
        if old['identity']!=identity or any(digest(output/p)!=v for p,v in old['files'].items()):raise ValueError('Changed independent qualification')
        return old
    models={}
    for model,(r,tasks,joins,binding) in checkpoints.items():
        if (r['sample']!=ready['run'] or r['input_sha256']!=[i['sha256'] for i in ready['raw_mates']]
                or r['calibration_sha256']!=ready['calibration_sha256'] or r['counts']['input_pairs']!=ready['ena_raw_pairs']):
            raise ValueError('Sealed model does not use the frozen independent material')
        models[model]=(r,tasks,joins)
    if models['shared'][0]['counts']!=models['shape-search'][0]['counts']:raise ValueError('Model observation denominators differ')
    with TemporaryDirectory(dir=output.parent,prefix='.reference-qualification-') as temp, WholeIndex(baseline/'index_store') as index:
        work=Path(temp)/'result';work.mkdir()
        if index.manifest['counts']!=models['shared'][0]['counts'] or [x['sha256'] for x in index.manifest['inputs']]!=models['shared'][0]['input_sha256']:
            raise ValueError('Unbound raw physical evidence')
        physical=Physical(index);wanted=set()
        for _,tasks,joins in models.values():
            wanted.update(tasks)
            for meta,row in joins:
                for a in row.get('allocations',[]):
                    for r in a['owners']:wanted.update(physical.role(r,[tasks[n] for n in meta['seeds']]))
        positions,reasons=map_physical(index,wanted,panel,exe,work)
        for p in work.glob('queries-*.fastq'):p.unlink()
        write_json(work/'source-reference-reasons.json',reasons)
        summaries={};all_records={}
        for model,(_,tasks,joins) in models.items():
            summaries[model],records=inspect_model(model,index,tasks,joins,positions)
            pack(work/f'{model}-join-evidence.json.gz',records)
            all_records[model]={tuple(r['seeds']):r for r in records}
        pairs=set(all_records['shared'])|set(all_records['shape-search'])
        pair_diffs=[]
        for k in sorted(pairs):
            a=all_records['shared'].get(k);b=all_records['shape-search'].get(k)
            if a!=b:
                pair_diffs.append(dict(seeds=k,present=[a is not None,b is not None],
                    frames=[None if x is None else x['frames'] for x in (a,b)],
                    source_or_placement_diff=bool(a and b and a['owners']!=b['owners']),
                    phase_or_evidence_diff=bool(a and b and a['phases']!=b['phases'])))
        del all_records
        sparse=sparse_audit(index,models,positions,panel,exe,work)
        full=full_field_comparison(models,{'shared':baseline,'shape-search':candidate})
        pack(work/'full-field-comparison.json.gz',full)
        files={str(p.relative_to(work)):digest(p) for p in work.rglob('*') if p.is_file()}
        window_ids=set(models['shared'][1])|set(models['shape-search'][1]);window_diffs=[]
        window_fields=('status','seed_insert','minimum_paths','supported','candidates','branch_sites_independent_starts','allele_support',
                       'explanations','conditional_quality_paths','symbolic_covers')
        for n in sorted(window_ids):
            projected=[]
            for m in ('shared','shape-search'):
                task=models[m][1].get(n)
                if task is None:projected.append(None);continue
                window=task.get('window') or {}
                projected.append(dict(seed=n,outcome=task['status'],physical_counts=task.get('physical_counts'),
                                      role_memberships=task.get('role_memberships'),fields={k:window.get(k) for k in window_fields}))
            if projected[0]!=projected[1]:window_diffs.append(n)
        result=dict(identity=identity,input_physical=ready['ena_raw_pairs'],analysis_pool=index.manifest['counts'],
                    joined_query_ids=len(wanted),strictly_mapped=len(positions),unmapped_or_unscorable=len(reasons),
                    models=summaries,union_join_count=len(pairs),different_join_evidence=pair_diffs,
                    union_window_count=len(window_ids),different_window_evidence=window_diffs,
                    full_field_comparison={k:v['counts'] for k,v in full.items()},sparse=sparse,files=files)
        write_json(work/'qualification.json',result);work.rename(output)
    return result


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    for n in ('root','baseline','candidate','output','stage'):parser.add_argument(n,type=Path)
    args=parser.parse_args();result=qualify(**vars(args));print(json.dumps(result['models'],indent=2))
