"""Bridge-centred dual-mate registration to a seed-tethered paired-read neighbourhood."""
from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product

from scripts.fragment_atlas_origin import OriginCache, _arms, _reverse, annotate_origin
from scripts.fragment_whole_index import IndexLimit

K=38
MINQ=20
MAX_GROUPS=1024
MAX_REGISTERS=128
FULL=(1<<150)-1


class RegisterLimit(Exception):
    """A complete paired-register set exceeded the frozen scientific work limit."""


def _shift(mask,delta):
    return mask<<delta if delta>=0 else mask>>-delta


def _run(mask):
    # Powers of two build 32 adjacent high-quality matches, followed by six.
    two=mask&(mask>>1);four=two&(two>>2);eight=four&(four>>4)
    sixteen=eight&(eight>>8);thirtytwo=sixteen&(sixteen>>16)
    return bool(thirtytwo&(four>>32)&(two>>36))


@dataclass(frozen=True)
class Arm:
    start:int
    seq:str
    high:int
    lowbits:int
    highbits:int


@lru_cache(maxsize=16384)
def _bits(seq,quality):
    high=lo=hi=0
    for i,(base,q) in enumerate(zip(seq,quality,strict=True)):
        if base not in 'ACGT' or ord(q)-33<MINQ:continue
        high|=1<<i
        if base in 'CT':lo|=1<<i
        if base in 'GT':hi|=1<<i
    return high,lo,hi


def arms(row,pose):
    return tuple(Arm(start,seq,*_bits(seq,q)) for start,seq,q in _arms(row,pose))


def bits(a,b):
    d=b.start-a.start
    if abs(d)>=150:return 0,0
    common=a.high&_shift(b.high,d)
    mismatch=((a.lowbits^_shift(b.lowbits,d))|(a.highbits^_shift(b.highbits,d)))&common
    return common,mismatch


def edge(child,parent):
    """Both mates connect to an original paired molecule in the same register."""
    for a in child:
        linked=False
        for b in parent:
            common,diff=bits(a,b)
            if diff:return False
            if common and _run(common):
                linked=True
        if not linked:return False
    return True


def anchored_graph(layouts,poses):
    adjacent=defaultdict(list)
    for n,m in combinations(sorted(layouts),2):
        if poses[n][0]==poses[m][0]:continue
        if edge(layouts[n],layouts[m]):adjacent[m].append(n)
        if edge(layouts[m],layouts[n]):adjacent[n].append(m)
    return adjacent


def reachable(graph,seeds,excluded):
    # Physical roots and their measured pair geometry initialize the register.
    path={s:None for s in seeds if s not in excluded}
    q=deque(path)
    while q:
        n=q.popleft()
        for m in graph[n]:
            if m not in path and m not in excluded:
                path[m]=n;q.append(m)
    return path


def trace(path,name):
    route=[name]
    while path[route[-1]] is not None:route.append(path[route[-1]])
    return route[::-1]


@lru_cache(maxsize=4096)
def _read_words(raw):
    return tuple((i,raw[i:i+K]) for i in range(len(raw)-K+1))


def registry(observed):
    positions=defaultdict(set)
    for a in observed:
        for i,w in _read_words(a.seq):
            positions[w].add(a.start+i)
    return positions


def proposals(raw_pair,table,lo,hi,allowed=()):
    seq1,seq2=raw_pair;all_found=set()
    for flip,ends in [(False,(seq1,_reverse(seq2))),(True,(seq2,_reverse(seq1)))]:
        options=[]
        for s in ends:
            options.append({position-i for i,w in _read_words(s) for position in table.get(w,())})
        for x,y in product(*options):
            insert=y-x+150
            if lo<=insert<=hi and (not allowed or insert in allowed):
                all_found.add(((x,y),flip))
                if len(all_found)>MAX_REGISTERS:raise RegisterLimit()
    return sorted(all_found)


class RelayCache:
    def __init__(self,index):
        self.index=index;self.v1=OriginCache(index)
        self.row=self.v1.row
        self.proposals=lru_cache(maxsize=2048)(self._groups)
        self.group_rows=lru_cache(maxsize=2048)(self._group_rows)
        self.sequences=lru_cache(maxsize=4096)(index.group_sequences)

    def _groups(self,one,two):
        return tuple(self.index.lookup_groups((one,two),k=K,max_groups=MAX_GROUPS))

    def _group_rows(self,g):
        # A wholly high-quality observation dominates all masks for literal
        # register matching and witnesses the complete sequence on one molecule.
        profiles={}
        for row in self.index.group_rows(g):
            masks=(_bits(row.r1,row.q1)[0],_bits(row.r2,row.q2)[0])
            if masks==(FULL,FULL):return (row,)
            profiles.setdefault(masks,row)
        return tuple(profiles.values())


def _witnesses(cohort):
    # At most two witnesses suffice for this existence test, but never count two
    # placements of the same physical molecule or two identical starts.
    first=None
    for n,starts in sorted(cohort):
        if first is None:first=(n,starts)
        elif n!=first[0] and starts!=first[1]:
            return [first,(n,starts)]
    return None


def _calls(layout):
    bases={}
    bad=set()
    for a in layout:
        active=a.high
        while active:
            least=active&-active;i=least.bit_length()-1;active^=least
            p=a.start+i;base=a.seq[i]
            if p in bases and bases[p]!=base:bad.add(p)
            else:bases[p]=base
    for p in bad:bases.pop(p,None)
    return bases


def _support_table(observations):
    result=defaultdict(lambda:defaultdict(set))
    for (name,starts),observed in observations.items():
        for p,base in observed.items():result[p][base].add((name,starts))
    return result


def competition(owner,neighbours,rooted):
    """Require both markers on the same staggered molecule on each paired track."""
    obs=_support_table(neighbours);local=_support_table(rooted)
    candidates=[]
    for p in sorted(obs.keys()&local.keys()):
        for b,e in obs[p].items():
            if not _witnesses(e):continue
            for a,f in local[p].items():
                if a!=b and _witnesses(f):candidates.append((p,a,b))
    local_polymorphism=False
    for (i,ai,bi),(j,aj,bj) in combinations(candidates,2):
        if i==j:continue
        other=_witnesses(obs[i][bi]&obs[j][bj]);known=_witnesses(local[i][ai]&local[j][aj])
        if not other or not known:continue
        if any(p in owner and owner[p]!=base for p,base in ((i,bi),(j,bj))):
            local_polymorphism=True;continue
        if _witnesses(local[i][bi]&local[j][bj]):
            local_polymorphism=True;continue
        return dict(sites=[i,j],seed_bases=ai+aj,bridge_neighbour_bases=bi+bj,
                    seed_side_sources=known,bridge_side_sources=other,
                    owner_calls=[owner.get(i),owner.get(j)]),True
    return None,bool(candidates) or local_polymorphism


def _check(cache,name,pose,ref_names,poses,layouts,graph,cfg):
    row=cache.row(name);own=layouts[name];start=pose[0]
    lo,hi=cfg.minimum_insert,cfg.maximum_insert
    allowed=getattr(cfg,'allowed_inserts',())
    excluded={n for n,p in poses.items() if p[0]==start}
    path=reachable(graph,[n for n in ref_names if n in poses],excluded)
    root_obs={(n,poses[n][0]):_calls(layouts[n]) for n in path}
    direct=next((p for p in path if name in graph[p]),None)
    target_calls=_calls(own)
    evidence=dict(seed_tethered_owners=len(path),queried_both_mates=True,
                  direct_relay=trace(path,direct)+[name] if direct is not None else None)
    local_registers=set()
    try:
        for n in path:
            # A second mathematical register needs actual two-mate raw support.
            for loc in proposals((row.r1,row.r2),registry(layouts[n]),lo,hi,allowed):
                if loc!=pose and edge(arms(row,loc),layouts[n]):local_registers.add(loc)
        groups=cache.proposals(row.r1,row.r2)
    except (RegisterLimit,IndexLimit) as error:
        return evidence|dict(status='resource_unresolved',reason=type(error).__name__)
    evidence['global_candidate_groups']=len(groups)
    if local_registers:
        return evidence|dict(status='alternative_context_observed',reason='competing_observed_paired_register',
                             alternative_registers=sorted(local_registers))
    table=registry(own);neighbour_calls={};relay=None;ambiguities=0
    try:
        for g in groups:
            locations=proposals(cache.sequences(g),table,lo,hi,allowed)
            if not locations:continue
            for neighbour in cache.group_rows(g):
                if neighbour.pair_id==name:continue
                observations=[(loc,arms(neighbour,loc)) for loc in locations]
                compatible=[(loc,a) for loc,a in observations if edge(a,own) and edge(own,a)]
                if len(compatible)>1:
                    ambiguities+=1;continue
                if not compatible:continue
                (starts,flip),a=compatible[0]
                if starts==start:continue
                origin=(neighbour.pair_id,starts)
                neighbour_calls[origin]=_calls(a)
                if direct is None and relay is None:
                    for p in path:
                        if (p!=neighbour.pair_id and poses[p][0]!=starts
                                and edge(a,layouts[p]) and edge(own,a)):
                            relay=dict(seed_tether=trace(path,p),neighbour_id=neighbour.pair_id,
                                       neighbour_starts=starts,neighbour_reversed=flip,bridge_id=name)
                            break
    except RegisterLimit:
        return evidence|dict(status='resource_unresolved',reason='global_neighbour_paired_register_limit')
    evidence.update(registered_independent_neighbours=len(neighbour_calls),ambiguous_paired_neighbours=ambiguities,
                    neighbour_relay=relay)
    conflicting,branch=competition(target_calls,neighbour_calls,root_obs)
    evidence['replicated_local_or_single_marker_branch']=branch
    if conflicting:
        return evidence|dict(status='alternative_context_observed',reason='coupled_competing_paired_continuation',
                             competing_context=conflicting)
    if ambiguities:
        return evidence|dict(status='source_unresolved',reason='neighbour_has_multiple_feasible_paired_registers')
    if direct is not None or relay is not None:
        return evidence|dict(status='local_track_supported',reason='paired_relay_to_seed_track')
    return evidence|dict(status='source_unresolved',reason='no_independent_paired_relay_to_seed_track')


def annotate_origin_relay(index,left_task,right_task,joined,cfg,*,cache=None,baseline=None):
    """Keep v1 and the original physical candidates; revisit every source ever named as a bridge."""
    cache=cache if cache is not None else RelayCache(index)
    if cache.index is not index:raise ValueError('Different origin index')
    if baseline is None:
        baseline=joined.get('origin_evidence') or annotate_origin(index,left_task,right_task,joined,cfg,cache=cache.v1)
    result=[];counts=Counter();phases=usable=0
    for a,prior in zip(joined.get('allocations',[]),baseline['allocations'],strict=True):
        poses={n:(tuple(p[0]),bool(p[1])) for n,p in a['owners'].items()}
        bridges={r for ph in a['phases'] for r in ph['bridge_ids']}
        decisions={n:dict(old,method='v1_nonbridge') for n,old in prior['owners'].items()}
        if bridges:
            observations={n:arms(cache.row(n),p) for n,p in poses.items()}
            graph=anchored_graph(observations,poses)
            for n in sorted(bridges):
                decisions[n]=_check(cache,n,poses[n],joined['seeds'],poses,observations,graph,cfg)|dict(method='paired_origin_relay_v2')
        counts.update(x['status'] for x in decisions.values())
        sets=[]
        for roles in prior['bridge_sets']:
            ids=roles['candidate_roles']
            used=[n for n in ids if decisions[n]['status']=='local_track_supported']
            sets.append(dict(candidate_roles=ids,usable_roles=used,unresolved_roles=[n for n in ids if n not in used]))
        pointers=prior['phase_bridge_set']
        phases+=len(pointers);usable+=sum(bool(sets[p]['usable_roles']) for p in pointers)
        result.append(dict(owners=decisions,bridge_sets=sets,phase_bridge_set=pointers))
    return dict(schema='helixatlas.paired-origin-relay.v2',input_status=joined['status'],
                scope='competing paired tracks and feasible registers on observed molecules; genomic source conditional',
                policy=dict(k=K,min_q=MINQ,max_groups=MAX_GROUPS,max_paired_registers=MAX_REGISTERS,
                            minimum_insert=cfg.minimum_insert,maximum_insert=cfg.maximum_insert),
                allocations=result,summary=dict(owner_decisions=dict(counts),phase_records=phases,phases_with_usable_bridges=usable))
