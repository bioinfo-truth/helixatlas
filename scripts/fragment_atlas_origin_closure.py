"""Propagate paired-source conditions over all observed proof paths to independent seed roots."""
from collections import Counter, deque

from scripts.fragment_atlas_origin import _arms, _owner, _probes
from scripts.fragment_atlas_origin_relay import (
    MAX_GROUPS, RegisterLimit, RelayCache, _check, anchored_graph, annotate_origin_relay,
    arms, edge, proposals, registry,
)
from scripts.fragment_whole_index import IndexLimit


class ClosureCache(RelayCache):
    """Use the same index-scoped immutable PE150 sequence/group facts as relay v2."""


def rooted_paths(graph, roots, permitted):
    paths={n:[n] for n in sorted(roots)}
    queue=deque(sorted(roots))
    while queue:
        n=queue.popleft()
        for m in graph.get(n,()):
            if m not in paths and m in permitted:
                paths[m]=paths[n]+[m];queue.append(m)
    return paths


class AllocationProofs:
    def __init__(self,cache,seeds,poses,v2,v1,cfg):
        self.cache=cache;self.seeds=tuple(n for n in seeds if n in poses)
        self.poses=poses;self.cfg=cfg;self.v2=v2;self.v1=v1
        self.rows={n:cache.row(n) for n in poses}
        self.arms={n:arms(self.rows[n],p) for n,p in poses.items()}
        self.graph=anchored_graph(self.arms,poses)
        self.registered={(r.r1,r.r2,poses[n]) for n,r in self.rows.items()}
        self.external={};self.certified={};self.helpers={};self.work=Counter()
        self.eligible={n for n,o in v2.items() if o['status']=='local_track_supported'}

    def _external(self,n):
        if n in self.external:return self.external[n]
        own=self.arms[n];raw=self.rows[n];table=registry(own);result=[]
        try:
            groups=self.cache.proposals(raw.r1,raw.r2)
            for g in groups:
                seq=self.cache.sequences(g)
                opts=proposals(seq,table,self.cfg.minimum_insert,self.cfg.maximum_insert,getattr(self.cfg,'allowed_inserts',()))
                if not opts:continue
                for r in self.cache.group_rows(g):
                    if r.pair_id in self.poses:continue
                    positions=[(p,arms(r,p)) for p in opts]
                    valid=[(p,a) for p,a in positions if edge(a,own) and edge(own,a)]
                    if len(valid)!=1:continue
                    p,a=valid[0]
                    if p[0]==self.poses[n][0] or (r.r1,r.r2,p) in self.registered:continue
                    result.append((r.pair_id,p))
                    self.helpers[(r.pair_id,p)]=a
        except (IndexLimit,RegisterLimit):
            self.external[n]=((),True);return self.external[n]
        self.external[n]=(tuple(sorted(set(result))),False)
        self.work['external_paired_candidates']+=len(result)
        return self.external[n]

    def _check_helper(self,h,pose,roots,grounded):
        key=(h,pose,tuple(sorted(roots)),tuple(sorted(grounded)))
        if key in self.certified:return self.certified[key]
        a=self.helpers[h,pose]
        candidates=[p for p in sorted(grounded) if self.poses[p][0]!=pose[0] and edge(a,self.arms[p])]
        if not candidates:
            return None,False
        poses={p:self.poses[p] for p in grounded};poses[h]=pose
        layouts={p:self.arms[p] for p in grounded};layouts[h]=a
        # Every available parent already has an independently rooted certificate.
        # Exclude any other original role and the target from the helper's proof.
        graph={p:[m for m in self.graph[p] if m in grounded] for p in grounded}
        graph[h]=[]
        for p in candidates:graph[p].append(h)
        dec=_check(self.cache,h,pose,roots,poses,layouts,graph,self.cfg)
        if dec['status']=='alternative_context_observed':
            result=None,False
        elif dec['status']=='resource_unresolved':
            result=None,True
        elif dec['status']=='local_track_supported':
            result=candidates[0],False
        else:
            seed_refs={}
            for s in roots:
                observed=_arms(self.rows[s],self.poses[s])
                seed_refs[s]=self.poses[s],observed,_probes(observed,self.cache.v1.policy)
            direct=_owner(self.cache.v1,h,pose,seed_refs) if seed_refs else {}
            result=(candidates[0] if direct.get('status')=='local_track_supported' else None),False
        self.certified[key]=result;self.work['external_source_checks']+=1
        return result

    def _direct(self,n,roots):
        o=self.v1.get(n,{})
        return (o.get('status')=='local_track_supported' and bool(o.get('matched_seed_ids'))
                and set(o['matched_seed_ids'])<=roots)

    def prove(self,target):
        start=self.poses[target][0]
        excluded={n for n,p in self.poses.items() if p[0]==start}
        roots={s for s in self.seeds if s not in excluded}
        if not roots:return None,False
        if self._direct(target,roots):return dict(kind='independent_direct_seed',seeds=sorted(roots)),False
        permitted=self.eligible-excluded
        paths=rooted_paths(self.graph,roots,permitted)
        for n in sorted(permitted-paths.keys()):
            if self._direct(n,roots):paths[n]=[{'verified_directly_by':sorted(roots)},n]
        def extend():
            queue=deque(sorted(paths))
            while queue:
                p=queue.popleft()
                for n in self.graph[p]:
                    if n in paths:continue
                    if n==target:return paths[p]+[n]
                    if n in permitted:
                        paths[n]=paths[p]+[n];queue.append(n)
            return None
        reached=extend()
        if reached:return dict(kind='rooted_paired_path',path=reached),False
        capped=False
        checked=set()
        while True:
            previous=len(paths)
            for n in [target,*sorted(permitted-paths.keys())]:
                helpers,partial=self._external(n);capped|=partial
                for h,p in helpers:
                    if p[0]==start:continue
                    checked.add((h,p))
                    if len(checked)>MAX_GROUPS:return None,True
                    parent,limited=self._check_helper(h,p,roots,paths.keys());capped|=limited
                    if parent is None:continue
                    cert=paths[parent]+[dict(independently_checked_helper=h,starts=p[0],reverse=p[1]),n]
                    if n==target:return dict(kind='rooted_paired_path',path=cert),False
                    paths[n]=cert;break
            reached=extend()
            if reached:return dict(kind='rooted_paired_path',path=reached),False
            if len(paths)==previous:return None,capped


def annotate_origin_closure(index,left_task,right_task,joined,cfg,*,cache=None,baseline=None,relay=None):
    cache=cache if cache is not None else ClosureCache(index)
    from scripts.fragment_atlas_origin import annotate_origin
    if baseline is None:
        existing=joined.get('origin_evidence',{})
        if existing.get('schema')=='helixatlas.paired-origin.v1':baseline=existing
        else:baseline=annotate_origin(index,left_task,right_task,joined,cfg,cache=cache.v1)
    if relay is None:relay=annotate_origin_relay(index,left_task,right_task,joined,cfg,cache=cache,baseline=baseline)
    output=[];counts=Counter();n_used=0
    for raw,prior,first in zip(joined.get('allocations',()),relay['allocations'],baseline['allocations'],strict=True):
        owners={n:dict(o) for n,o in prior['owners'].items()}
        roles=sorted({n for p in raw['phases'] for n in p['bridge_ids'] if owners[n]['status']=='local_track_supported'})
        work={}
        if roles:
            poses={n:(tuple(p[0]),bool(p[1])) for n,p in raw['owners'].items()}
            proofs=AllocationProofs(cache,joined['seeds'],poses,owners,first['owners'],cfg)
            # Frozen eligibility is interrogated independently for each target;
            # no target gains support from its own descendants or evaluation order.
            updates={}
            for n in roles:
                cert,limited=proofs.prove(n)
                if cert:
                    updates[n]=dict(status='local_track_supported',reason='independently_grounded_paired_track',grounded_certificate=cert)
                else:
                    updates[n]=dict(status='resource_unresolved' if limited else 'source_unresolved',
                              reason='upstream_proof_resource_limit' if limited else 'no_grounded_path_through_verified_sources')
            for n,changes in updates.items():owners[n].update(changes,method='paired_origin_closure_v3')
            work=dict(proofs.work)
        sets=[]
        for item in prior['bridge_sets']:
            ids=item['candidate_roles'];used=[n for n in ids if owners[n]['status']=='local_track_supported']
            sets.append(dict(candidate_roles=ids,usable_roles=used,unresolved_roles=[n for n in ids if n not in used]))
        ptr=prior['phase_bridge_set']
        n_used+=sum(bool(sets[p]['usable_roles']) for p in ptr);counts.update(o['status'] for o in owners.values())
        output.append(dict(owners=owners,bridge_sets=sets,phase_bridge_set=ptr,closure_work=work))
    return dict(schema='helixatlas.paired-origin-closure.v3',input_status=joined['status'],policy=relay['policy'],
                scope='seed-grounded paired certificates with uncertain upstream nodes retained as conditions; equivalent unobserved sources remain possible',
                allocations=output,summary=dict(owner_decisions=dict(counts),phase_records=relay['summary']['phase_records'],phases_with_usable_bridges=n_used))
