"""Post-seal source- and strand-aware grading of dense PE150 retrieval cloud outputs."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
import gzip
from itertools import groupby
from functools import lru_cache
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from scripts.fragment_shape_qualification import reference_contigs,sparse_allele
from scripts.fragment_stage4_opportunity import calls_from_sam
from scripts.fragment_stage4_score import reference_pose
from scripts.fragment_whole_grade import COMP,map_physical,ref_anchor,strict_pair
from scripts.fragment_whole_index import WholeIndex
from scripts.fragment_whole_runstate import digest,fingerprint,pack,unpack,read_json,write_json


def sam_pairs(path):
    with gzip.open(path,'rt') as f:
        records=(l.rstrip().split('\t') for l in f if not l.startswith('@'))
        for n,rs in groupby(records,key=lambda r:r[0]):
            pose,why=strict_pair(rs)
            yield n,pose,why


def paired_starts(pose):
    a,b,_=pose
    return (int(a[3])+149*bool(int(a[1])&16),int(b[3])+149*bool(int(b[1])&16),bool(int(a[1])&16))


def local_label(anchor,site,base):
    return ((-1 if anchor['reverse'] else 1)*(site-anchor['origin']),base.translate(COMP) if anchor['reverse'] else base)


def mate_records(pose):
    return [dict(sam_flag=int(m[1]),contig=m[2],pos1=int(m[3]),mapq=int(m[4]),cigar=m[5],
                 five_prime=int(m[3])+149*bool(int(m[1])&16)) for m in pose[:2]]


def observed_mates(pose,site):
    out=[]
    for i,m in enumerate(pose[:2],1):
        j=site-int(m[3])
        if 0<=j<150:
            rev=bool(int(m[1])&16)
            out.append(dict(mate=i,original_read_offset=149-j if rev else j,reference_base=m[9][j],phred=ord(m[10][j])-33))
    return out


def freeze(original,grade_root):
    """Reproduce the original reference-side assay without opening any new predictions."""
    q=original/'qualify-v1';ref=q/'reference';sparse=ref/'sparse'
    ready=read_json(original/'ready.json');cal=read_json(original/'calibration.json');old=read_json(ref/'qualification.json')
    sens=read_json(q/'sparse-insert-sensitivity.json')
    panel=Path(ready['reference']);ipath=q/'A-full'/ready['run']/'index_store';output=grade_root/'frozen'
    sources=[original/'ready.json',original/'calibration.json',ref/'qualification.json',ref/'reference.sam.gz',
             sparse/'window-evidence.json.gz',q/'sparse-insert-sensitivity.json',q/'resource-diagnosis.json',ipath/'manifest.json',
             grade_root/'protocol.md',*sorted(sparse.glob('chunk-*/reference.sam.gz'))]
    binding={str(p):digest(p) for p in sources}
    if old['identity']['reference_sha256']!=digest(panel):raise ValueError('Published panel changed')
    if any(digest(ref/f)!=h for f,h in old['files'].items()):raise ValueError('Changed original graded artifact')
    if output.exists():
        m=read_json(output/'manifest.json')
        if m['source_receipts']!=binding or any(digest(output/p)!=h for p,h in m['files'].items()):
            raise ValueError('Frozen qualification changed')
        return m
    wins=unpack(sparse/'window-evidence.json.gz')
    seed_poses={n:p for n,p,_ in sam_pairs(ref/'reference.sam.gz') if p and n in wins}
    known={(x['seed'],x['site']):x for x in sens['rows']}
    seqs=reference_contigs(panel);groups={};by_name={};rows={}
    with WholeIndex(ipath) as index, TemporaryDirectory(dir=grade_root,prefix='.freeze-') as temp:
        work=Path(temp)/'result';work.mkdir()
        for n,w in wins.items():
            if w['status']!='eligible':continue
            if ref_anchor(seed_poses[n])!=w['anchor']:raise ValueError('Different independent seed placement')
            lo,hi=w['interval']
            gs=index.lookup_groups([seqs[w['reference_contig']][lo-1:hi]],k=38,max_groups=4096)
            if len(gs)!=w['sequence_groups']:raise ValueError('Different original candidate group count')
            groups[n]=gs
        del seqs
        for g in sorted(set().union(*map(set,groups.values()))):
            names=list(index.group_ids(g))
            for n in names:by_name[n]=g
            rows[g]=[]
        mapped=0
        for f in sorted(sparse.glob('chunk-*/reference.sam.gz')):
            for n,p,_ in sam_pairs(f):
                if n not in by_name:raise ValueError('Unaccounted reference-survey physical source')
                if p:
                    mapped+=1
                    rows[by_name[n]].append((n,p))
        manifest_rows={};evidence={};cells={};positives=[];counts=Counter()
        for n,w in wins.items():
            reg={k:v for k,v in w.items() if k not in ('sparse_reference_sites','models')}
            if n in seed_poses:reg['seed_mates']=mate_records(seed_poses[n])
            manifest_rows[n]=reg
            if w['status']!='eligible':continue
            lo,hi=w['interval'];s0={x['site']:x for x in w['sparse_reference_sites']}
            full=defaultdict(lambda:defaultdict(set));limited=defaultdict(lambda:defaultdict(set))
            witnesses=defaultdict(list)
            for g in groups[n]:
                for ident,p in rows[g]:
                    if p[0][2]!=w['reference_contig']:continue
                    if not any(int(m[3])<=hi and int(m[3])+149>=lo for m in p[:2]):continue
                    key=paired_starts(p);in_bound=cal['minimum_insert']<=p[2]<=cal['maximum_insert']
                    for i,b in calls_from_sam(*p[:2]).items():
                        if not lo<=i<=hi:continue
                        full[i][b].add(key)
                        if in_bound:limited[i][b].add(key)
                        if i in s0:
                            rel,local=local_label(w['anchor'],i,b)
                            witnesses[i].append(dict(id=ident,group=g,base=b,seed_base=local,seed_site=rel,insert=p[2],
                                in_calibrated_range=in_bound,mates=mate_records(p),observed=observed_mates(p,i),
                                seed_relative_pose=reference_pose(seed_poses[n],p)))
            old_sites={i:z for i,bases in full.items() if (z:=sparse_allele(bases))}
            if set(old_sites)!=set(s0):raise ValueError(f'Different sparse sites for {n}')
            cells[n]=[]
            for i,b in sorted(full.items()):
                rel,_=local_label(w['anchor'],i,'A')
                cells[n].append([rel,[len(b.get(c,())) for c in 'ACGT'],[len(limited[i].get(c,())) for c in 'ACGT']])
            for i,z in old_sites.items():
                if not all(z[k]==s0[i][k] for k in z):raise ValueError('Original sparse branch independent starts changed')
                in_bound=sparse_allele(limited[i])
                same=bool(in_bound and all(in_bound[k]==z[k] for k in ('majority','minority')))
                if same!=known[n,i]['same_sparse_allele']:raise ValueError('Different calibrated subset')
                rel,minor=local_label(w['anchor'],i,z['minority']);_,major=local_label(w['anchor'],i,z['majority'])
                positives.append(dict(seed=n,site=rel,minor=minor,major=major,reference_site=i,contig=w['reference_contig'],
                                      full=z,calibrated=in_bound,in_calibrated=same))
                evidence[f'{n}/{rel}']=witnesses[i];counts['retained_calibrated']+=same
        if len(positives)!=62 or counts['retained_calibrated']!=60 or len({p['seed'] for p in positives})!=13:
            raise ValueError('The prespecified denominator must reproduce exactly')
        write_json(work/'sites.json',sorted(positives,key=lambda p:(p['seed'],p['site'])))
        write_json(work/'windows.json',manifest_rows);pack(work/'physical-evidence.json.gz',evidence);pack(work/'survey-counts.json.gz',cells)
        summary=dict(schema='retrieval-cloud-reference-v1',scope='previously revealed PE150 library; reference evidence excluded from predictor',
                     total_seed_roster=len(wins),surveyable=len(groups),original_sparse_alleles=len(positives),positive_windows=13,
                     calibrated_sparse_alleles=counts['retained_calibrated'],strictly_mapped_survey_ids=mapped,
                     survey_candidate_ids=len(by_name),seed_strict=len(seed_poses),counts_base_order='reference A,C,G,T',
                     calibrated_insert=[cal['minimum_insert'],cal['maximum_insert']],source_receipts=binding,
                     files={p.name:digest(p) for p in work.iterdir()})
        write_json(work/'manifest.json',summary);work.rename(output)
    return summary


def verify_inputs(batch, enrollment, frozen):
    """Validate the entire prediction seal and the original 195 windows before scoring any."""
    seal=read_json(batch/'seal.json')
    if seal.get('status')!='complete' or seal['report_sha256']!=digest(batch/'report.json'):
        raise ValueError('Complete scientific batch seal is required')
    report=read_json(batch/'report.json')
    binding=read_json(batch/'binding.json')
    plan=read_json(enrollment)
    if (report['binding_sha256']!=digest(batch/'binding.json') or
            binding['plan_sha256']!=digest(enrollment) or binding['enrollment']!=plan or
            binding['implementation_sha256']!=fingerprint(read_json(batch/'implementation.json'))):
        raise ValueError('Invalid prediction binding')
    manifest=read_json(frozen/'manifest.json')
    if any(digest(frozen/f)!=h for f,h in manifest['files'].items()):
        raise ValueError('Frozen reference-side evidence changed')
    ipath=Path(plan['index'])
    if not (binding['index_manifest_sha256']==plan['index_manifest_sha256']==digest(ipath/'manifest.json')==
            manifest['source_receipts'][str(ipath/'manifest.json')]):
        raise ValueError('Index mismatch between original survey and prediction')
    windows=read_json(frozen/'windows.json')
    if set(windows)!=set(plan['windows']) or set(report['windows'])!=set(windows) or report['all_windows']!=len(windows):
        raise ValueError('Incomplete or different enrollment')
    files={}
    for seed,r in report['windows'].items():
        if r['seed']!=seed or r['artifact']!=fingerprint(seed)+'.json.gz':
            raise ValueError('Wrong window identity')
        f=batch/'windows'/r['artifact']
        if not f.resolve().is_relative_to((batch/'windows').resolve()) or digest(f)!=r['sha256']:
            raise ValueError(f'Window changed: {seed}')
        files[seed]=f
    return plan,report,windows,files


def collect_positions(index, names, original, directory, mapper):
    """Reuse original SAMs for known identities; map every newly claimed molecule by the same rules."""
    ref=original/'qualify-v1/reference'
    ready=read_json(original/'ready.json')
    panel=Path(ready['reference'])
    if digest(panel)!=ready['reference_sha256']:
        raise ValueError('Mapping panel changed')
    poses={};reasons={};sources={}
    for f in [*sorted((ref/'sparse').glob('chunk-*/reference.sam.gz')),ref/'reference.sam.gz']:
        for name,pose,why in sam_pairs(f):
            if name not in names or name in sources:continue
            sources[name]='original_reference_assay'
            if pose:poses[name]=pose
            else:reasons[name]=why
    missing=sorted(names-sources.keys())
    new=directory/'added-alignments'
    for start in range(0,len(missing),12000):
        part=new/f'chunk-{start//12000:05d}';part.mkdir(parents=True)
        ids=set(missing[start:start+12000])
        good,bad=map_physical(index,ids,panel,mapper,part)
        for f in part.glob('queries-*.fastq'):f.unlink()
        if set(good)|set(bad)!=ids or set(good)&set(bad):raise ValueError('Incomplete secondary mapping')
        sources.update(dict.fromkeys(ids,'post-seal_alignment'))
        poses.update(good);reasons.update(bad)
    if len(poses)+len(reasons)!=len(names):raise ValueError('Unaccounted adjudication denominator')
    record=dict(reused=len(sources)-len(missing),newly_mapped=len(missing),strict=len(poses),
                unscorable=len(reasons),failure_reasons=dict(Counter(r for why in reasons.values() for r in why)),
                panel_sha256=ready['reference_sha256'],mapper_sha256=digest(mapper))
    return poses,reasons,record


def coverage_row(win, cell, site, bases):
    """Classify a proposed set against the independent bounded survey without using absence as proof."""
    if win['status']!='eligible':return dict(status='unsurveyable_seed')
    anchor=win['anchor']
    absolute=anchor['origin']+(-site if anchor['reverse'] else site)
    if not win['interval'][0]<=absolute<=win['interval'][1]:return dict(status='outside_assay_interval')
    def local_vector(vector):
        return {b:int(vector['ACGT'.index(b.translate(COMP) if anchor['reverse'] else b)]) for b in 'ACGT'}
    historical,calibrated=cell.get(site,([0]*4,[0]*4))
    h,c=local_vector(historical),local_vector(calibrated)
    def label(v):
        if all(v[b]>=2 for b in bases):return 'all_proposed_alleles_two_starts'
        if sum(v.values())>=2:return 'not_reproduced_with_other_coverage'
        return 'insufficient_reference_coverage'
    return dict(status=label(c),historical_status=label(h),calibrated_starts=c,historical_starts=h,
                reference_site=absolute,contig=win['reference_contig'])


class PhysicalEvidence:
    """Keep quality-equivalent members distinct and use both ends to adjudicate their positions."""
    def __init__(self,index,positions,reasons):
        self.index=index
        self.positions=positions
        self.reasons=reasons
        self.calls=lru_cache(maxsize=2048)(lambda n:calls_from_sam(*self.positions[n][:2]))
        self.members=lru_cache(maxsize=4096)(self._members)

    def _members(self,group,q1,q2,excluded):
        return tuple(p.pair_id for p in self.index.group_rows(group)
                     if p.q1==q1 and p.q2==q2 and p.pair_id not in excluded)

    def names(self,membership):
        if 'physical_ids' in membership:
            names=tuple(membership['physical_ids'])
        else:
            names=self.members(membership['group_id'],membership['q1'],membership['q2'],
                               tuple(membership.get('excluded_ids',())))
        if 'physical_count' in membership and len(names)!=membership['physical_count']:
            raise ValueError('Changed membership count for a sequence/quality group')
        if len(set(names))!=len(names):
            raise ValueError('Duplicate identity within a provenance locator')
        return names

    def classification(self,seed,source,expected_pose,absolute_site,reference_base):
        if seed not in self.positions:return 'seed_mapping_unresolved'
        if source not in self.positions:
            if source not in self.reasons:raise ValueError('Source omitted from mapping denominator')
            return 'source_mapping_unresolved'
        a=self.positions[seed];b=self.positions[source]
        ref_pose=reference_pose(a,b)
        if ref_pose is None:return 'different_contig'
        if ref_pose!=expected_pose:
            if ref_pose[1]!=expected_pose[1]:return 'different_orientation'
            return 'different_paired_coordinates'
        call=self.calls(source).get(absolute_site)
        if call is None:return 'no_matching_quality_call'
        if call!=reference_base:return 'contradicted_base'
        if not 150<=b[2]<=354:return 'consistent_outside_calibrated_insert'
        return 'confirmed'


def qc_claims(all_claims):
    """Classify each proposed allele pair from its own witnesses with independent correct paired starts."""
    return {b:len({r['paired_start'] for r in rows if r['result']=='confirmed'})
            for b,rows in all_claims.items()}


def frame_site(anchor, offset, relative):
    if anchor is None:return None
    return anchor['origin']+(-1 if anchor['reverse'] else 1)*(offset+relative)


def reference_base(anchor, base):
    return base.translate(COMP) if anchor and anchor['reverse'] else base


def frame_data(frame,anchor):
    kind=frame['seed_mate']
    if kind in ('paired','R1'):return 0,'seed_R1'
    if kind=='R2':return (None if anchor is None else anchor['insert']-150),'symbolic_R2'
    raise ValueError(f'Unexpected seed frame: {kind}')


def quality_locator(member,classes):
    """Resolve either inline quality locators or the equivalent factored class address."""
    if 'quality_class_id' in member:
        locator=classes[member['quality_class_id']]
        if locator.get('group_id')!=member.get('group_id') or locator['physical_count']!=member['physical_count']:
            raise ValueError('Factored physical witness class disagrees with occurrence record')
        return locator
    return member.get('quality_membership',member)


def quality_classes(data):
    classes={}
    for rec in data.get('quality_classes',()):
        i=rec['quality_class_id']
        if i in classes:raise ValueError('Duplicate physical quality class')
        classes[i]=rec
    return classes


def score_allele(seed,frame,site,base,members,audit,known,anchor,classes=None):
    shift,mode=frame_data(frame,anchor);absolute=None if shift is None else frame_site(anchor,shift,site)
    observations={}
    for member in members:
        starts=member['starts']
        placement=None if shift is None or None in starts else [[s+shift for s in starts],bool(member['flipped'])]
        locator=quality_locator(member,classes)
        for ident in audit.names(locator):
            if not member['high_quality_count']:
                result='reported_below_Q20'
            elif placement is None and seed in audit.positions and None in starts:
                if ident!=seed:raise ValueError('Unexpected partial paired support for a non-seed sequence')
                call=audit.calls(ident).get(absolute)
                result='root_single_arm_confirmed' if call==reference_base(anchor,base) else 'root_single_arm_unconfirmed'
            else:
                result=audit.classification(seed,ident,placement,absolute,reference_base(anchor,base))
            pair=paired_starts(audit.positions[ident]) if ident in audit.positions else None
            key=(ident,tuple(starts),bool(member['flipped']))
            row=dict(id=ident,group_id=member['group_id'],starts=starts,flipped=bool(member['flipped']),result=result,
                     paired_start=pair,in_original_positive_witnesses=(ident in known))
            if key in observations and observations[key]!=row:raise ValueError('Inconsistent repeated allele provenance')
            observations[key]=row
    rows=list(observations.values())
    return rows


def retrieval_witnesses(data, witnesses):
    """Follow the frozen site witnesses from retrieval through each complete two-end layout."""
    first=set(data.get('retrieval',{}).get('first_group_ids',()))
    second=set(data.get('retrieval',{}).get('second_group_ids',()))
    groups={g['group_id']:g for g in data.get('groups',())}
    frames={f['id']:f for f in data.get('frames',())}
    steps=defaultdict(lambda:defaultdict(set))
    for w in witnesses:
        if not w['in_calibrated_range']:continue
        g=w['group'];base=w['seed_base']
        # Reference-derived starts are only used here, after the complete prediction seal.
        key=(w['mates'][0]['five_prime'],w['mates'][1]['five_prime'],bool(w['mates'][0]['sam_flag']&16))
        steps[base]['survey'].add(key)
        if g in first:steps[base]['first_retrieved'].add(key)
        if g in second:steps[base]['second_retrieved'].add(key)
        if g not in groups:continue
        for field in ('candidate_layouts','registered_layouts'):
            for lay in groups[g][field]:
                if frames[lay['frame']]['seed_mate']=='R2':continue
                if [lay['starts'],lay['flipped']]==w['seed_relative_pose']:
                    steps[base][field].add(key)
    return {b:{k:len(v) for k,v in st.items()} for b,st in steps.items()}


def positive_table(frozen_sites,branch_rows,per_window):
    out=[]
    for site in frozen_sites:
        seed=site['seed'];coord=site['site'];bases={site['minor'],site['major']}
        options=branch_rows.get((seed,coord),[])
        def summarizes(xs):
            valid=[r for r in xs if bases<=set(r['candidate_alleles'])]
            conditional=[r for r in valid if bases<=set(r['conditional_alleles'])]
            verified=[r for r in conditional if all(r['true_calibrated_starts'].get(b,0)>=2 for b in bases)]
            return dict(candidate=bool(valid),conditional=bool(conditional),reference_verified_both=bool(verified),
                        reference_verified_minor=any(r['true_calibrated_starts'].get(site['minor'],0)>=2 for r in conditional),
                        frames=[r['frame'] for r in valid],
                        max_correct_starts_by_allele={b:max((r['true_calibrated_starts'].get(b,0) for r in valid),default=0) for b in sorted(bases)})
        main=[r for r in options if r['frame_mode']=='seed_R1']
        all_frames=summarizes(options)
        out.append(dict(**site,window_status=per_window[seed]['status'],r1=summarizes(main),
                        including_posthoc_R2=all_frames))
    return out


def total_positive(rows,key):
    return {f:sum(r[key][f] for r in rows) for f in
            ('candidate','conditional','reference_verified_minor','reference_verified_both')}


def site_summaries(branches):
    counts=Counter();coverage=Counter()
    for r in branches:
        counts['rows']+=1
        counts['conditional_biallelic']+=len(r['conditional_alleles'])>=2
        counts['physical_confirmed_biallelic']+=sum(r['true_calibrated_starts'].get(b,0)>=2 for b in r['conditional_alleles'])>=2
        coverage[r['reference_survey']['status']]+=1
    return dict(counts=dict(counts),survey_status=dict(coverage))


def group_layouts(seed,data,index,audit):
    """Check every explicit full layout; count multiple surviving origins as alternatives."""
    frames={f['id']:f for f in data.get('frames',())}
    anchor=ref_anchor(audit.positions[seed]) if seed in audit.positions else None
    results=[]
    for group in data.get('groups',()):
        options=defaultdict(set);registered=defaultdict(set)
        for dest,layouts in ((options,group['candidate_layouts']),(registered,group['registered_layouts'])):
            for lay in layouts:
                shift,mode=frame_data(frames[lay['frame']],anchor)
                if shift is None:continue
                dest[(mode,lay['frame'])].add((tuple(s+shift for s in lay['starts']),bool(lay['flipped'])))
        if not options:continue
        for ident in index.group_ids(group['group_id']):
            strict=ident in audit.positions and anchor is not None
            pose=reference_pose(audit.positions[seed],audit.positions[ident]) if strict else None
            truth=None if pose is None else (tuple(pose[0]),pose[1])
            for (mode,frame),choices in options.items():
                regs=registered[mode,frame]
                status=('reference_unresolved' if not strict else 'truth_retained' if truth in choices and len(choices)>1
                        else 'correct_single_conditional_placement' if truth in choices else
                        'different_contig' if pose is None else 'wrong_local_placement')
                rstatus=('none' if not regs else 'reference_unresolved' if not strict else
                         'agrees' if truth in regs else 'disagrees')
                results.append(dict(group=group['group_id'],id=ident,frame=frame,frame_mode=mode,choices=len(choices),
                                    registered=len(regs),status=status,registered_status=rstatus))
    return results


def grade(original,enrollment,frozen,batch,output,mapper):
    plan,report,windows,files=verify_inputs(batch,enrollment,frozen)
    # Verify frozen alignment/geometry inputs as well as the derived denominator.
    manifest=read_json(frozen/'manifest.json')
    if any(digest(Path(f))!=sha for f,sha in manifest['source_receipts'].items()):
        raise ValueError('An original reference source changed')
    if output.exists():raise FileExistsError(output)
    sites=read_json(frozen/'sites.json')
    old_witnesses=unpack(frozen/'physical-evidence.json.gz')
    positive={(r['seed'],r['site']):r for r in sites}
    survey=unpack(frozen/'survey-counts.json.gz')
    with WholeIndex(plan['index']) as index, TemporaryDirectory(dir=output.parent,prefix='.grade-') as temp:
        work=Path(temp)/'result';work.mkdir()
        wanted=set(windows);gids=set()
        for seed,f in files.items():
            data=unpack(f)
            if data['seed']!=seed or data['status']!=report['windows'][seed]['status']:
                raise ValueError('Prediction content identity mismatch')
            for g in data.get('groups',()):
                if g['candidate_layouts'] or g['registered_layouts']:gids.add(g['group_id'])
            classes=quality_classes(data)
            for site in data.get('allele_support',()):
                for a in site['alleles'].values():
                    for m in a.get('members',()):
                        if m.get('group_id') is not None:gids.add(m['group_id'])
                        wanted.update(quality_locator(m,classes).get('physical_ids',()))
        for g in gids:wanted.update(index.group_ids(g))
        poses,why,mapping=collect_positions(index,wanted,original,work,mapper)
        audit=PhysicalEvidence(index,poses,why)
        target_retrieval={};per_window={};branch_by_site=defaultdict(list);all_branches=[]
        pose_counts=Counter();registrations=Counter();witness_counts=Counter();unique_by_placement=defaultdict(set)
        total_evidence=0; layouts_dir=work/'per-window';layouts_dir.mkdir()
        for seed,path in files.items():
            data=unpack(path);win=windows[seed];anchor=win.get('anchor')
            if anchor is None and seed in poses:anchor=ref_anchor(poses[seed])
            frames={r['id']:r for r in data.get('frames',())}
            for p in sites:
                if p['seed']==seed:
                    k=seed,p['site']
                    target_retrieval[k]=retrieval_witnesses(data,old_witnesses[f'{seed}/{p["site"]}'])
            true_counts={r[0]:r[1:] for r in survey.get(seed,[])}
            layouts=group_layouts(seed,data,index,audit)
            local_layouts=Counter(r['status'] for r in layouts);local_regs=Counter(r['registered_status'] for r in layouts)
            for r in layouts:unique_by_placement[r['status']].add(r['id'])
            pose_counts.update(local_layouts);registrations.update(local_regs)
            local_branches=[];traces=[]
            classes=quality_classes(data)
            for site in data.get('allele_support',()):
                candidates=sorted(site['candidate_alleles']);conditional=sorted(site['conditional_alleles'])
                if len(candidates)<2:continue
                frame=frames[site['frame']]
                offset,mode=frame_data(frame,anchor)
                coord=site['site'] if offset==0 else None if offset is None else site['site']+offset
                known={o['id'] for o in old_witnesses.get(f'{seed}/{coord}',())}
                support={b:score_allele(seed,frame,site['site'],b,a.get('members',()),audit,known,anchor,classes)
                         for b,a in site['alleles'].items()}
                r=dict(seed=seed,frame=frame['id'],frame_mode=mode,site=site['site'],r1_site=coord,
                       candidate_alleles=candidates,conditional_alleles=conditional,
                       true_calibrated_starts=qc_claims(support),target_coordinate=(seed,coord) in positive,
                       reference_survey=coverage_row(win,true_counts,coord,candidates) if coord is not None else dict(status='unsurveyable_seed'))
                if coord is not None:branch_by_site[seed,coord].append(r)
                local_branches.append(r);all_branches.append(r)
                for b,rs in support.items():
                    for x in rs:
                        traces.append(dict(frame=r['frame'],site=r['site'],base=b,**x))
                        witness_counts[x['result']]+=1
            total_evidence+=len(traces)
            key=fingerprint(seed)
            pack(layouts_dir/(key+'.json.gz'),dict(seed=seed,conditional_physical_rows=traces,
                                                 candidate_physical_layouts=layouts,branch_rows=local_branches))
            per_window[seed]=dict(status=data['status'],reason=data.get('reason'),reference_status=win['status'],
                                  is_positive_window=any(p['seed']==seed for p in sites),
                                  branch_counts=site_summaries(local_branches),layouts=dict(local_layouts),registrations=dict(local_regs),
                                  witness_rows=len(traces),artifact=key+'.json.gz')
        scored=positive_table(sites,branch_by_site,per_window)
        for r in scored:r['historical_witness_retrieval']=target_retrieval[r['seed'],r['site']]
        pack(work/'branches.json.gz',all_branches);write_json(work/'target-sites.json',scored)
        write_json(work/'windows.json',per_window)
        calibrated=[r for r in scored if r['in_calibrated']]
        main=[r for r in all_branches if r['frame_mode']=='seed_R1']
        summary=dict(scope=manifest['scope'],frozen_sha256=digest(frozen/'manifest.json'),seal_sha256=digest(batch/'seal.json'),
                     report_sha256=digest(batch/'report.json'),grader_sha256=digest(Path(__file__)),
                     endpoint='seed R1 coordinate; no cross-window phase or unique biological source asserted',
                     total_windows=len(per_window),surveyable_windows=manifest['surveyable'],target_windows=manifest['positive_windows'],
                     window_status=dict(Counter(r['status'] for r in per_window.values())),
                     positive_window_status=dict(Counter(r['status'] for r in per_window.values() if r['is_positive_window'])),
                     source_mapping=mapping,total_original=len(scored),calibrated=len(calibrated),baseline_original=0,baseline_calibrated=0,
                     all_original=total_positive(scored,'r1'),all_calibrated=total_positive(calibrated,'r1'),
                     posthoc_R2_including_original=total_positive(scored,'including_posthoc_R2'),
                     posthoc_R2_including_calibrated=total_positive(calibrated,'including_posthoc_R2'),
                     reported_R1=site_summaries(main),reported_R1_outside_targets=site_summaries([r for r in main if not r['target_coordinate']]),
                     symbolic_R2=site_summaries([r for r in all_branches if r['frame_mode']=='symbolic_R2']),
                     candidate_layouts_by_seed_physical_frame=dict(pose_counts),registered_by_seed_physical_frame=dict(registrations),
                     distinct_physical_ids_by_candidate_outcome={k:len(v) for k,v in unique_by_placement.items()},
                     conditional_support_rows=total_evidence,conditional_support_results=dict(witness_counts),
                     unconditional_source_assertions=0)
        write_json(work/'summary.json',summary)
        receipt={str(p.relative_to(work)):digest(p) for p in work.rglob('*') if p.is_file()}
        write_json(work/'receipt.json',dict(status='complete',files=receipt));work.rename(output)
    return summary


def validate_raw_flank(pair, members, paths, site):
    """Verify that the two reported 38-mers belong to the very same source pair on each side."""
    ids=pair['members']
    if len(set(ids))!=2 or len(pair['anchors'])!=2:raise ValueError('Invalid two-member flank edge')
    a,b=(members[i] for i in ids)
    if a['base']==b['base']:raise ValueError('Flank edge joins identical central alleles')
    for side,anchor in enumerate(pair['anchors']):
        start,end=anchor['start'],anchor['end']
        if end-start!=38 or (side==0 and end>site) or (side==1 and start<=site):
            raise ValueError('Reported flank does not lie fully on its stated side of the observed site')
        strings=[]
        for m,k in zip((a,b),anchor['mates'],strict=True):
            offset=start-m['starts'][k]
            if not 0<=offset<=150-38:raise ValueError('Flank outside its named original mate')
            strings.append(paths[m['path_ids'][k]][offset:offset+38])
        if strings[0]!=strings[1]:raise ValueError('Flank disagrees between the declared raw mates')
    return a,b


def qualified_sources(member,records,classes,audit,index,paths,seed):
    """Independently resolve a factored member to the raw Q20 physical rows and original two reads."""
    from pilot import reverse_complement
    g=member['group_id'];flipped=member['flipped']
    if g is None:
        root=index.get(seed);r1,r2=root.r1,root.r2
    else:r1,r2=index.group_sequences(g)
    pair=[r2,reverse_complement(r1)] if flipped else [r1,reverse_complement(r2)]
    if pair!=[paths[i] for i in member['path_ids']]:raise ValueError('Mismatch between indexed raw reads and reported paths')
    names=set()
    for key in member['quality_class_ids']:
        loc=classes[key]
        if loc.get('group_id')!=g:raise ValueError('Certificate class belongs to a different sequence group')
        resolved=audit.names(loc)
        if names.intersection(resolved):raise ValueError('Overlapping witness classes for one certificate member')
        names.update(resolved)
    found=[]
    for name in sorted(names):
        k=name,tuple(member['starts']),flipped
        row=records[k]
        if row['group_id']!=g or row['result']=='reported_below_Q20':
            raise ValueError('Flank certificate used a different or low-quality conditional source')
        found.append(row)
    if not found:raise ValueError('Empty quality membership in a physical certificate')
    return found


def flank_evaluation(site,paths,classes,records,audit,index,seed):
    certificate=site['flank_evidence']
    members={m['id']:m for m in certificate['members']}
    if len(members)!=len(certificate['members']):raise ValueError('Duplicate certificate member address')
    qualified_pairs={tuple(sorted(bs)) for bs in certificate['supported_allele_pairs']}
    scored={};unknown={'seed_mapping_unresolved','source_mapping_unresolved'}
    def records_for(m):
        i=m['id']
        if i not in scored:
            scored[i]=qualified_sources(m,records.get(m['base'],{}),classes,audit,index,paths,seed)
        return scored[i]
    edges=defaultdict(list)
    for p in certificate['pairs']:
        a,b=validate_raw_flank(p,members,paths,site['site'])
        tag=tuple(sorted((a['base'],b['base'])))
        if tag in qualified_pairs:edges[tag].append((a,b))
    outcomes=[]
    for bases in sorted(qualified_pairs):
        true=defaultdict(set);potential=defaultdict(set);wrong=defaultdict(set);physical=defaultdict(set)
        # All members of a class share the reported local layout. Cross-allele read sets
        # must be disjoint; hence every cross product contains different physical identities.
        for a,b in edges[bases]:
            aa,bb=records_for(a),records_for(b)
            if {r['id'] for r in aa}&{r['id'] for r in bb}:raise ValueError('One molecule cannot support opposite central alleles')
            for m,left,right in ((a,aa,bb),(b,bb,aa)):
                matches=[r for r in right if r['result']=='confirmed']
                uncertain=[r for r in right if r['result'] in unknown]
                for r in left:
                    physical[m['base']].add(r['id'])
                    if r['result']=='confirmed' and matches:
                        true[m['base']].add(tuple(r['paired_start']))
                    if (matches or uncertain) and (r['result']=='confirmed' or r['result'] in unknown):
                        potential[m['base']].add((tuple(r['starts']),r['flipped']))
                    if r['result'] in {'different_contig','different_orientation','different_paired_coordinates','contradicted_base'}:
                        wrong[m['base']].add(r['id'])
        if all(len(true[b])>=2 for b in bases):status='verified'
        elif all(len(potential[b])>=2 for b in bases):status='reference_unresolved'
        elif any(wrong.values()):status='contradicted_physical_support'
        else:status='insufficient_registered_support'
        outcomes.append(dict(bases=list(bases),status=status,verified_starts={b:len(true[b]) for b in bases},
                             possible_starts={b:len(potential[b]) for b in bases},edge_count=len(edges[bases]),
                             n_physical={b:len(physical[b]) for b in bases},contradicting_ids={b:sorted(wrong[b]) for b in bases}))
    return outcomes


def flank_grade(enrollment,frozen,batch,graded,claims_path,output):
    """Independently score each strengthened certificate in the complete sealed batch."""
    plan,report,windows,files=verify_inputs(batch,enrollment,frozen)
    summary=read_json(graded/'summary.json');receipt=read_json(graded/'receipt.json')
    if receipt['status']!='complete' or summary['report_sha256']!=digest(batch/'report.json'):
        raise ValueError('Physical adjudication is not bound to this complete prediction')
    def annotated(f):
        if receipt['files'][str(f.relative_to(graded))]!=digest(f):raise ValueError('Physical grade was modified')
        return unpack(f) if f.name.endswith('.gz') else read_json(f)
    old=read_json(claims_path)['sites'];statuses={(r['seed'],r['frame'],r['site']):r['status'] for r in old}
    references=annotated(graded/'target-sites.json')
    targets={(r['seed'],r['site']):r for r in references}
    contrasts=defaultdict(dict);breakdown=Counter();pairs=Counter();out=[]
    with WholeIndex(plan['index']) as index:
        audit=PhysicalEvidence(index,{},{})
        for seed,f in files.items():
            data=unpack(f);claims=annotated(graded/'per-window'/(fingerprint(seed)+'.json.gz'))
            classes=quality_classes(data);paths={p['path_id']:p['sequence'] for p in data.get('paths',())}
            frames={r['id']:r for r in data.get('frames',())}
            active={(r['frame'],r['site']) for r in data.get('allele_support',()) if len(r['conditional_alleles'])>=2}
            observations=defaultdict(lambda:defaultdict(dict))
            for r in claims['conditional_physical_rows']:
                if (r['frame'],r['site']) not in active:continue
                k=(r['id'],tuple(r['starts']),r['flipped'])
                observations[r['frame'],r['site']][r['base']][k]=r
            for s in data.get('allele_support',()):
                k=(s['frame'],s['site'])
                if k not in active:continue
                old_status=statuses[seed,*k]
                if 'flank_evidence' not in s:raise ValueError('Missing flank decision for a conditional site')
                cert=s['flank_evidence']
                outcomes=flank_evaluation(s,paths,classes,observations[k],audit,index,seed)
                def disposition(results):
                    for st in ('verified','reference_unresolved','contradicted_physical_support','insufficient_registered_support'):
                        if any(x['status']==st for x in results):return st
                    return 'not_qualified'
                new_status='flank_resource_unresolved' if cert['status']=='resource_unresolved' else disposition(outcomes)
                breakdown[old_status,new_status]+=1
                for row in outcomes:pairs[row['status']]+=1
                shift,mode=frame_data(frames[s['frame']],windows[seed].get('anchor'))
                pos=None if shift is None else s['site']+shift
                target=targets.get((seed,pos))
                if target is not None:
                    desired=sorted((target['major'],target['minor']))
                    exact=[o for o in outcomes if o['bases']==desired]
                    contrasts[seed,pos][mode]='flank_resource_unresolved' if cert['status']=='resource_unresolved' else disposition(exact)
                out.append(dict(seed=seed,site=s['site'],frame=s['frame'],r1_site=pos,frame_mode=mode,
                                raw_flank_status=cert['status'],old_status=old_status,status=new_status,pairs=outcomes))
    if len(out)!=len(old):raise ValueError('Conditional site denominator changed')
    summary_rows=[]
    for r in references:
        states=contrasts.get((r['seed'],r['site']),{})
        summary_rows.append(dict(seed=r['seed'],site=r['site'],in_calibrated=r['in_calibrated'],
                                 original_verified=r['r1']['reference_verified_both'],old_r1_candidate=r['r1']['candidate'],
                                 r1=states.get('seed_R1','not_qualified'),symbolic_R2=states.get('symbolic_R2','not_qualified')))
    calibrated=[r for r in summary_rows if r['in_calibrated']]
    summary=dict(seal_sha256=digest(batch/'seal.json'),grade_receipt_sha256=digest(graded/'receipt.json'),
                 independent_source_claims_sha256=digest(claims_path),grader_sha256=digest(Path(__file__)),
                 original=len(summary_rows),original_endpoint=dict(Counter(r['r1'] for r in summary_rows)),calibrated=len(calibrated),
                 calibrated_endpoint=dict(Counter(r['r1'] for r in calibrated)),
                 original_verified_retained=sum(r['original_verified'] and r['r1']=='verified' for r in summary_rows),
                 conditions=len(out),qualified_site_status=dict(Counter(r['status'] for r in out)),qualified_pairs_status=dict(pairs),
                 before_after=[dict(before=a,after=b,sites=n) for (a,b),n in sorted(breakdown.items())])
    if output.exists():raise FileExistsError(output)
    with TemporaryDirectory(dir=output.parent) as tmp:
        dest=Path(tmp)/'result';dest.mkdir()
        pack(dest/'physical-flanks.json.gz',out);write_json(dest/'target-sites.json',summary_rows);write_json(dest/'summary.json',summary)
        write_json(dest/'receipt.json',dict(status='complete',files={p.name:digest(p) for p in dest.iterdir()}));dest.rename(output)
    return summary


if __name__=='__main__':
    cmd=ArgumentParser(description=__doc__);action=cmd.add_subparsers(dest='action',required=True)
    p=action.add_parser('freeze');p.add_argument('original',type=Path);p.add_argument('grade_root',type=Path)
    p=action.add_parser('grade')
    for name in ('original','enrollment','frozen','batch','output','mapper'):p.add_argument(name,type=Path)
    p=action.add_parser('flanks')
    for name in ('enrollment','frozen','batch','graded','claims','output'):p.add_argument(name,type=Path)
    a=cmd.parse_args()
    if a.action=='freeze':result=freeze(a.original,a.grade_root)
    elif a.action=='grade':result=grade(a.original,a.enrollment,a.frozen,a.batch,a.output,a.mapper)
    else:result=flank_grade(a.enrollment,a.frozen,a.batch,a.graded,a.claims,a.output)
    print(json.dumps(result,indent=2))
