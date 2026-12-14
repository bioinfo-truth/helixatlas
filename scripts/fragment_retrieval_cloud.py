"""Experimental bounded registration of dense PE150 retrievals, without assembly.

The seed defines the coordinate problem. Exact word occurrences register local
homology alternatives, not genomic/copy origin. Both-end unique registration is
conditional on the explicitly listed source scope; remote/off-anchor origins
remain unresolved. Only first-scope paired registrations may extend the second
query. Unregistered tails remain reproducible symbolic queries, not negatives.
No minimum-genome/path solver or calibrated posterior is implemented here.
"""
from collections import defaultdict
from dataclasses import dataclass

from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_seed_geometry import matching_offsets,admissible_insert


K=38


@dataclass(frozen=True)
class CloudLimits:
    minimum_phred: int=20
    minimum_independent_starts: int=2
    max_path_placements: int=4096
    max_group_layouts: int=4096
    max_actual_operations: int=20_000_000
    max_output_memberships: int=2_000_000


class CloudLimit(RuntimeError):pass


def _runs(values):
    out=[]
    for value in sorted(values):
        if out and out[-1][1]+1==value:out[-1][1]=value
        else:out.append([value,value])
    return out


class Registration:
    def __init__(self,index,seed,cfg,limits):
        self.index,self.seed,self.cfg,self.limits=index,seed,cfg,limits
        self.paths=[];self.path_ids={};self.group_pairs={};self.groups={}
        self.work=defaultdict(int);self.scope_poses=[];self.scopes=[]
        self.cache={};self.first=[];self.second=[];self.frames=[]
        self.source_atoms=set();self.pose_keys=set();self.pair_keys=set()
        self.quality_classes=[]
        self.mate_cache={}

    def spend(self,name,count=1):
        self.work[name]+=count;self.work['actual_operations']+=count
        if self.work['actual_operations']>self.limits.max_actual_operations:raise CloudLimit('actual traversal/I/O operation budget')

    def structure(self,name,count=1):
        self.work[name]+=count;self.work['structural_operations']+=count
        if self.work['structural_operations']>self.cfg.budget:raise CloudLimit('structural operation budget')

    def output(self,count=1):
        self.work['output_memberships']+=count
        if self.work['output_memberships']>self.limits.max_output_memberships:raise CloudLimit('output provenance membership budget')

    def path(self,raw):
        if len(raw)!=150 or set(raw)-set('ACGT'):raise ValueError('cloud scope is PE150 uppercase ACGT')
        if raw not in self.path_ids:
            self.path_ids[raw]=len(self.paths)
            self.paths.append(dict(path_id=len(self.paths),sequence=raw,placements=[]))
        return self.path_ids[raw]

    def pair(self,group):
        if group not in self.group_pairs:
            r1,r2=self.index.group_sequences(group);self.spend('sequence_groups_decoded')
            self.group_pairs[group]=((self.path(r1),self.path(reverse_complement(r2))),
                                     (self.path(r2),self.path(reverse_complement(r1))))
        return self.group_pairs[group]

    def scope(self,poses):
        """Collapse coincident word atoms, retaining every observed path address."""
        scope_id=len(self.scopes);table=defaultdict(set)
        registry=[]
        for (frame,pid,start),owners in sorted(poses.items()):
            registry.append(dict(frame=frame,path_id=pid,start=start,owner_group_ids=sorted(owners)))
            raw=self.paths[pid]['sequence']
            for at in range(len(raw)-K+1):
                self.spend('source_word_visits')
                word=raw[at:at+K];atom=word,frame,start+at
                if atom not in self.source_atoms:
                    self.structure('new_word_coordinate_atoms');self.source_atoms.add(atom)
                table[word].add((frame,start+at))
        self.scope_poses.append(registry);self.scopes.append(table)
        self.work['distinct_source_word_atoms']+=sum(len(v) for v in table.values())
        return scope_id

    def points(self,pid,scope):
        key=pid,scope
        if key in self.cache:return self.cache[key]
        raw=self.paths[pid]['sequence'];points=defaultdict(set)
        for at in range(len(raw)-K+1):
            self.spend('query_word_probes')
            for frame,coordinate in self.scopes[scope].get(raw[at:at+K],()):
                self.spend('coordinate_anchor_hits')
                points[frame,coordinate-at].add(at)
                if len(points)>self.limits.max_path_placements:raise CloudLimit('path placement budget')
        result=[]
        for (frame,start),anchors in sorted(points.items()):
            if (pid,frame,start) not in self.pose_keys:
                self.structure('new_read_path_placements');self.pose_keys.add((pid,frame,start))
            self.output()
            result.append(dict(frame=frame,start=start,anchor_scope=scope,
                               matching_read_offset_runs=_runs(anchors),
                               in_scope=self.cfg.minimum_start<=start<=self.cfg.maximum_start))
        self.cache[key]=result
        self.paths[pid]['placements'].extend(result)
        return result

    def hit_mate(self,group,mate):
        key=group,mate
        if key not in self.mate_cache:
            if group in self.group_pairs:
                pid=self.group_pairs[group][0 if mate==0 else 1][0]
                self.mate_cache[key]=self.paths[pid]['sequence']
            else:
                provider=getattr(self.index,'group_mate_sequence',None)
                if provider is not None:
                    raw=provider(group,mate);self.spend('mate_sequences_decoded')
                else:
                    raw=self.index.group_sequences(group)[mate]
                    self.spend('mate_sequences_decoded',2)
                    self.work['fallback_pair_decodes']+=1
                self.mate_cache[key]=raw
        return self.mate_cache[key]

    def register_one(self,group,scope,mask):
        """No hit in a measured mate implies no anchor in this exact scope.

        This says nothing about that mate's sequence/origin: retain its physical
        group address for replay, while projecting both orientations of the hit.
        """
        paths=[[None,None],[None,None]];pending=[];outside=[];deferred=[]
        for mate in (0,1):
            if mask&(1<<mate):
                raw=self.hit_mate(group,mate)
                plus=self.path(raw);reverse=self.path(reverse_complement(raw))
                for flipped,endpoint,pid in ((bool(mate),0,plus),(not bool(mate),1,reverse)):
                    paths[int(flipped)][endpoint]=pid
                    for p in self.points(pid,scope):
                        record=dict(flipped=flipped,mate=endpoint,path_id=pid,**p)
                        (pending if p['in_scope'] else outside).append(record)
            else:
                deferred.extend(dict(group_id=group,original_mate=mate,transform=transform,
                    anchor_scope=scope,status='no_exact_38_anchor_in_this_scope',
                    recipe='index.group_mate_sequence(group_id,original_mate) if available, else index.group_sequences(group_id)[original_mate]; apply transform')
                    for transform in ('identity','reverse_complement'))
        self.work['one_mate_registration_events']+=1
        order=lambda p:(p['flipped'],p['mate'],p['frame'],p['start'])
        pending.sort(key=order);outside.sort(key=order)
        return dict(group_id=group,physical_count=self.index.group_size(group),oriented_path_ids=paths,
            candidate_layouts=[],registered_layouts=[],partial_candidates=pending,outside_scope_candidates=outside,
            status='registration_unresolved',origin_unresolved=True,anchor_scope=scope,
            deferred_path_addresses=deferred,scope_mate_mask=mask,
            physical_membership=dict(group_id=group,recipe='index.group_rows(group_id); all physical IDs retained'))

    def register(self,group,scope,mask=3):
        if mask!=3:return self.register_one(group,scope,mask)
        pair=self.pair(group);layouts=[];pending=[];outside=[]
        for flipped,(p1,p2) in enumerate(pair):
            ends=[self.points(p,scope) for p in (p1,p2)]
            partnered=[set(),set()]
            for i,poses in enumerate(ends):
                outside.extend(dict(flipped=bool(flipped),mate=i,path_id=(p1,p2)[i],**p) for p in poses if not p['in_scope'])
            for left in ends[0]:
                if not left['in_scope']:continue
                for right in ends[1]:
                    if not right['in_scope'] or left['frame']!=right['frame']:continue
                    self.spend('joint_points_examined')
                    a,b=left['start'],right['start'];span=b-a
                    if span<0 or not admissible_insert(self.cfg,150+span):continue
                    self.spend('joint_raw_overlap_checks')
                    if not agrees(self.paths[p1]['sequence'],self.paths[p2]['sequence'],span,0):continue
                    hypothesis=left['frame'],p1,p2,a,b,bool(flipped)
                    if hypothesis not in self.pair_keys:
                        self.structure('new_paired_hypotheses');self.pair_keys.add(hypothesis)
                    self.output()
                    partnered[0].add((left['frame'],a));partnered[1].add((right['frame'],b))
                    layouts.append(dict(frame=left['frame'],starts=[a,b],flipped=bool(flipped),
                        path_ids=[p1,p2],anchor_scope=scope,
                        bridge=dict(status='observed_mate_overlap' if span<150 else 'unsequenced',
                                    interval=None if span<150 else [a+150,b]),
                        conditional=True,origin_unresolved=True))
                    if len(layouts)>self.limits.max_group_layouts:raise CloudLimit('group joint-layout budget')
            for mate,poses in enumerate(ends):
                pending.extend(dict(flipped=bool(flipped),mate=mate,path_id=(p1,p2)[mate],**p)
                    for p in poses if p['in_scope'] and (p['frame'],p['start']) not in partnered[mate])
        registered=layouts if len(layouts)==1 and not pending and not outside else []
        self.work['groups_registered']+=bool(registered)
        return dict(group_id=group,physical_count=self.index.group_size(group),
                    oriented_path_ids=[list(p) for p in pair],candidate_layouts=layouts,
                    registered_layouts=registered,partial_candidates=pending,outside_scope_candidates=outside,
                    status='conditional_registered' if registered else 'registration_unresolved',
                    origin_unresolved=True,anchor_scope=scope,
                    physical_membership=dict(group_id=group,recipe='index.group_rows(group_id); all physical IDs retained'))

    def qualities(self,group):
        """Full exact quality classes, with the seed kept as its own observation."""
        classes={}
        for row in self.index.group_rows(group):
            self.spend('physical_rows_read')
            if row.pair_id==self.seed.pair_id:continue
            key=row.q1,row.q2
            if key not in classes:classes[key]=0
            classes[key]+=1
        out=[]
        for (q1,q2),count in classes.items():
            valid=all(not q or (len(q)==150 and all(33<=ord(c)<=126 for c in q)) for q in (q1,q2))
            self.output()
            record=dict(quality_class_id=len(self.quality_classes),group_id=group,q1=q1,q2=q2,physical_count=count,
                            excluded_ids=[self.seed.pair_id],quality_callable=valid,
                            recipe='index.group_rows(group_id); exact q1,q2; exclude excluded_ids')
            self.quality_classes.append(record);out.append(record)
        return out


def run_cloud(index,seed_id,cfg,*,limits=None,mate_partition=False):
    """Return a JSON-safe, evidence-addressed two-scope local registration.

    Complete group-ID queries are used, not a streaming-query claim. The optional
    limits only bound structural computation; a cap leaves complete input ID
    addresses/query recipes and an explicit non-completion state. No Top-K.
    """
    from scripts.fragment_whole_inference import index_fingerprint
    if type(mate_partition) is not bool:raise ValueError('mate_partition must be boolean')
    cfg=GrowthConfig(**cfg) if isinstance(cfg,dict) else cfg
    limits=CloudLimits(**limits) if isinstance(limits,dict) else limits or CloudLimits()
    if type(cfg.budget) is not int or cfg.budget<1:raise ValueError('positive structural budget required')
    if cfg.overlap!=K:raise ValueError('retrieval cloud v1 uses exact 38-mer anchors')
    if any(type(v) is not int or v<1 for v in (limits.minimum_independent_starts,limits.max_path_placements,limits.max_group_layouts,
                                             limits.max_actual_operations,limits.max_output_memberships)):
        raise ValueError('positive integer cloud limits required')
    if type(limits.minimum_phred) is not int or not 0<=limits.minimum_phred<=93:raise ValueError('invalid phred bound')
    seed=index.get(seed_id);reg=Registration(index,seed,cfg,limits)
    p1=reg.path(seed.r1);p2=reg.path(reverse_complement(seed.r2))
    offsets=[p for p in matching_offsets(seed.r1,reverse_complement(seed.r2),K)
             if p>=0 and admissible_insert(cfg,150+p)]
    if len(offsets)==1:
        reg.frames=[dict(id='paired',seed_mate='paired',orientation='seed_R1_forward',seed_starts=[0,offsets[0]])]
        poses={('paired',p1,0):set(),('paired',p2,offsets[0]):set()}
    else:
        reg.frames=[dict(id='R1',seed_mate='R1',orientation='seed_R1_forward',seed_starts=[0,None]),
                    dict(id='R2',seed_mate='R2',orientation='seed_R2_reverse_complement',seed_starts=[None,0])]
        poses={('R1',p1,0):set(),('R2',p2,0):set()}
    result=dict(schema='fragment-retrieval-cloud-v3' if mate_partition else 'fragment-retrieval-cloud-v2',seed=seed_id,status='resource_unresolved',
        index_fingerprint=index_fingerprint(index),frames=reg.frames,
        skeleton=dict(seed=seed_id,path_ids=[p1,p2],seed_offset_candidates=offsets,
                      bridge='observed_unique_overlap' if len(offsets)==1 else 'symbolic',origin_unresolved=True),
        scope='seed-defined, conditional two-scope observed path registration; no genome/path minimum solved',
        retrieval=dict(k=K,first_group_ids=[],second_group_ids=[],remote_tail_query_recipes=[]),
        paths=reg.paths,groups=[],anchor_scopes=reg.scope_poses,trajectory_atoms=[],observed_steps=[],allele_support=[],
        first_scope_paired_registrations=[],
        quality_classes=reg.quality_classes)
    stage='seed_anchor_scope';pending_ids=set();seed_queries=[seed.r1,seed.r2]
    result['retrieval']['first_query']=dict(sequences=seed_queries,k=K,matching='any mate, either strand, complete exact shared kmer')
    result['retrieval']['first_query_status']='not_executed'
    try:
        reg.scope(poses)
        stage='first_query'
        if mate_partition:
            from scripts.fragment_retrieval_mate_masks import lookup_group_masks
            reg.first,masks=lookup_group_masks(index,seed_queries)
            if len(masks)!=len(reg.first) or any(m not in (1,2,3) for m in masks):raise ValueError('invalid complete mate-mask result')
            first_masks=dict(zip(reg.first,masks))
            result['retrieval']['first_mate_masks']=list(masks)
        else:
            reg.first=list(index.lookup_groups(seed_queries,k=K,max_groups=None));first_masks={}
        result['retrieval']['first_group_ids']=reg.first
        result['retrieval']['first_query_work']=dict(getattr(index,'last_query_work',{}))
        result['retrieval']['first_query_status']='complete'
        pending_ids=set(reg.first)
        if mate_partition:reg.spend('mate_mask_groups_classified',len(reg.first))
        stage='first_registration';pending_ids=set(reg.first);qualified={key:set(owners) for key,owners in poses.items()}
        for group in reg.first:
            item=reg.register(group,0,first_masks.get(group,3));reg.groups[group]=item
            pending_ids.discard(group)
            if item['registered_layouts']:
                layout=item['registered_layouts'][0]
                result['first_scope_paired_registrations'].append(dict(group_id=group,layout=layout))
                for pid,start in zip(layout['path_ids'],layout['starts']):
                    qualified.setdefault((layout['frame'],pid,start),set()).add(group)
            else:
                result['retrieval']['remote_tail_query_recipes'].append(dict(group_id=group,
                    mates=[0,1],k=K,status='symbolic_remote_residual',
                    recipe='index.group_sequences(group_id); both original mates, either strand, exact shared 38mer',
                    reason='not promoted in seed-anchor scope 0; a later second-scope registration is not a third-query license'))
        stage='qualified_first_scope';reg.scope(qualified)
        query_pids=sorted({pid for _,pid,_ in qualified})
        result['retrieval']['second_query']=dict(source_path_ids=query_pids,anchor_scope=1,k=K,
            matching='any mate, either strand, complete exact shared kmer',
            semantics='only actual first-scope paired registered paths plus measured seed paths')
        stage='second_query'
        if mate_partition:
            reg.second,masks=lookup_group_masks(index,[reg.paths[p]['sequence'] for p in query_pids])
            if len(masks)!=len(reg.second) or any(m not in (1,2,3) for m in masks):raise ValueError('invalid complete mate-mask result')
            second_masks=dict(zip(reg.second,masks))
            result['retrieval']['second_mate_masks']=list(masks)
        else:
            reg.second=list(index.lookup_groups([reg.paths[p]['sequence'] for p in query_pids],k=K,max_groups=None));second_masks={}
        result['retrieval']['second_group_ids']=reg.second
        result['retrieval']['second_query_work']=dict(getattr(index,'last_query_work',{}))
        pending_ids=set(reg.first)|set(reg.second)
        if mate_partition:reg.spend('mate_mask_groups_classified',len(reg.second))
        stage='second_registration';pending_ids=set(reg.first)|set(reg.second)
        for group in sorted(pending_ids):
            reg.groups[group]=reg.register(group,1,second_masks.get(group,0) if mate_partition else 3);pending_ids.discard(group)
        stage='base_and_shift_projection'
        atoms=defaultdict(set);steps=defaultdict(set)
        for path in reg.paths:
            for pose in path['placements']:
                if pose['anchor_scope']!=1 or not pose['in_scope']:continue
                frame,start=pose['frame'],pose['start']
                for at,base in enumerate(path['sequence']):
                    reg.spend('projected_path_bases');atom=frame,start+at,base
                    if atom not in atoms:reg.structure('new_site_allele_atoms')
                    if path['path_id'] not in atoms[atom]:reg.output();atoms[atom].add(path['path_id'])
                    if at:
                        edge=frame,start+at-1,path['sequence'][at-1:at+1]
                        if edge not in steps:reg.structure('new_observed_shift_atoms')
                        if path['path_id'] not in steps[edge]:reg.output();steps[edge].add(path['path_id'])
        result['trajectory_atoms']=[dict(frame=f,site=s,base=b,path_ids=sorted(p)) for (f,s,b),p in sorted(atoms.items())]
        result['observed_steps']=[dict(frame=f,site=s,bases=b,path_ids=sorted(p)) for (f,s,b),p in sorted(steps.items())]
        possible=defaultdict(set)
        for frame,site,base in atoms:possible[frame,site].add(base)
        sites={key:bases for key,bases in possible.items() if len(bases)>1}
        support={key:{b:dict(physical_count=0,high_quality_count=0,independent_starts=set(),
                             high_quality_independent_starts=set(),members=[]) for b in bases}
                 for key,bases in sites.items()}
        stage='molecule_quality_and_allele_support'
        for group,item in reg.groups.items():
            if not item['registered_layouts']:continue
            layout=item['registered_layouts'][0];classes=reg.qualities(group)
            item['quality_membership']=[c['quality_class_id'] for c in classes]
            for membership in classes:
                _support(reg,layout,membership,support)
        # The seed is one fixed root observation; identical group members never
        # inherit that root simply because their sequence is equal.
        seed_class=dict(quality_class_id=len(reg.quality_classes),physical_ids=[seed_id],q1=seed.q1,q2=seed.q2,
                        physical_count=1,quality_callable=all(not q or(len(q)==150 and all(33<=ord(c)<=126 for c in q)) for q in(seed.q1,seed.q2)))
        reg.quality_classes.append(seed_class)
        for frame in reg.frames:
            starts=frame['seed_starts']
            layout=dict(frame=frame['id'],starts=starts,flipped=False,path_ids=[p1,p2])
            _support(reg,layout,seed_class,support)
        for (frame,site),bases in sorted(support.items()):
            for rec in bases.values():
                rec['independent_starts']=[list(p) for p in sorted(rec['independent_starts'],key=repr)]
                rec['high_quality_independent_starts']=[list(p) for p in sorted(rec['high_quality_independent_starts'],key=repr)]
            conditional=[base for base,rec in bases.items()
                         if len(rec['high_quality_independent_starts'])>=limits.minimum_independent_starts]
            result['allele_support'].append(dict(frame=frame,site=site,candidate_alleles=sorted(bases),
                conditional_alleles=sorted(conditional),conditional_branch_alleles=sorted(conditional) if len(conditional)>1 else [],
                alleles=bases,conditional=True,origin_unresolved=True,
                interpretation='conditional local branch support; no global unique origin or presence call'))
        result['status']='bounded_complete'
    except CloudLimit as error:
        result['reason']=str(error)
        result['resource_stage']=stage
    result['groups']=[reg.groups[g] for g in sorted(reg.groups)]
    result['unresolved_group_ids']=sorted(pending_ids)
    result['work']=dict(reg.work)
    result['work_definitions']=dict(structural_operations='new word-coordinate, path-placement, paired hypothesis, site-allele and observed-shift atoms',
        actual_operations='Python source/path/row traversal visits; native postings/query counters are separate retrieval query-work receipts',
        output_memberships='retained placement, quality-class and provenance membership references')
    result['retrieval']['complete_for_registered_source_scope']=result['status']=='bounded_complete'
    result['registration_assumptions']='common local coordinate template conditional on the named first-scope source placements; off-anchor and foreign-copy origins remain possible'
    return result


def _support(reg,layout,membership,support):
    frame=layout['frame'];starts=layout['starts'];flipped=layout['flipped']
    q1,q2=membership['q1'],membership['q2']
    qualities=(q2,q1[::-1]) if flipped else (q1,q2[::-1])
    signature=(*starts,flipped)
    for (f,site),bases in support.items():
        if f!=frame:continue
        reg.spend('allele_member_site_visits')
        calls=[]
        for pid,start,q in zip(layout['path_ids'],starts,qualities):
            if start is None or not 0<=site-start<150:continue
            offset=site-start;base=reg.paths[pid]['sequence'][offset]
            phred=ord(q[offset])-33 if membership['quality_callable'] and len(q)==150 else None
            calls.append((base,phred))
        if not calls:continue
        if len({base for base,_ in calls})!=1:raise ValueError('internally conflicting paired support')
        base=calls[0][0]
        if base not in bases:continue
        quality=max((q for _,q in calls if q is not None),default=None)
        high=quality is not None and quality>=reg.limits.minimum_phred
        count=membership['physical_count'];record=bases[base]
        record['physical_count']+=count;record['high_quality_count']+=count*high
        if all(s is not None for s in starts):
            record['independent_starts'].add(signature)
            if high:record['high_quality_independent_starts'].add(signature)
        reg.output()
        record['members'].append(dict(group_id=membership.get('group_id'),starts=starts,flipped=flipped,
            quality_class_id=membership['quality_class_id'],physical_count=count,high_quality_count=count*high,
            conditional=True,origin_unresolved=True))
