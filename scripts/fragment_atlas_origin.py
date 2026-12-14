"""Test two-sided physical origin within a frozen seed register, without a reference.

An accepted owner is supported on the observed track. Identical unobserved copies
cannot be separated by this test. Source annotations never change science output.
"""
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from functools import lru_cache

from scripts.fragment_whole_index import IndexLimit


@dataclass(frozen=True)
class OriginPolicy:
    k: int = 38
    quality: int = 20
    max_groups: int = 1024


POLICY = OriginPolicy()
SCHEMA = 'helixatlas.paired-origin.v1'
_COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')


def _reverse(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def _arms(row, pose):
    (p, q), flipped = pose
    r1, r2, q1, q2 = row.r1, row.r2, row.q1, row.q2
    if flipped:
        r1, r2, q1, q2 = r2, r1, q2, q1
    return ((p, r1, q1), (q, _reverse(r2), q2[::-1]))


def _probes(arms, policy):
    result = []
    for start, seq, qual in arms:
        end = len(seq)-policy.k
        for offset in sorted({*range(0, end+1, policy.k), end}):
            if offset < 0:
                continue
            word = seq[offset:offset+policy.k]
            score = qual[offset:offset+policy.k]
            if set(word) <= set('ACGT') and min(score) >= chr(33+policy.quality):
                result.append((start+offset, word, (start, seq, qual)))
    return result


class OriginCache:
    """Index-scoped evidence, shared across all join tasks in the same worker."""
    def __init__(self, index, policy=POLICY):
        self.index = index
        self.policy = policy
        self.row = lru_cache(maxsize=4096)(index.get)
        self.probe = lru_cache(maxsize=2048)(self._probe)
        self.quality_sources = lru_cache(maxsize=2048)(self._quality_sources)

    def _quality_sources(self, group):
        # A pile of identical sequences needs at most one high-quality physical
        # witness per base. Many rows are needed only if their qualities differ.
        example = [[None]*150 for _ in (0,1)]
        threshold = chr(33+self.policy.quality)
        for row in self.index.group_rows(group):
            for out, quality in zip(example, (row.q1,row.q2), strict=True):
                for i,q in enumerate(quality):
                    if out[i] is None and q>=threshold:
                        out[i] = row.pair_id
            if all(all(arm) for arm in example):
                break
        return example

    def _probe(self, word):
        """Return branches supported by distinct molecules and staggered starts on both sides."""
        try:
            groups = self.index.lookup_groups([word], k=self.policy.k, max_groups=self.policy.max_groups)
        except IndexLimit:
            return dict(status='resource_unresolved', core=word)
        evidence = defaultdict(dict)
        reverse_word = _reverse(word)
        for group in groups:
            for mate, raw in enumerate(self.index.group_sequences(group)):
                for rev, needle in ((False,word), (True,reverse_word)):
                    raw_at = raw.find(needle)
                    if raw_at<0 or raw.find(needle,raw_at+1)>=0:
                        continue
                    seq = _reverse(raw) if rev else raw
                    at = len(raw)-len(word)-raw_at if rev else raw_at
                    ids = self.quality_sources(group)[mate]
                    for i,base in enumerate(seq):
                        if at<=i<at+len(word) or base not in 'ACGT':
                            continue
                        phys = ids[len(seq)-1-i if rev else i]
                        if phys is None:
                            continue
                        by_source = evidence[i-at,base].setdefault((mate,rev),[])
                        # The index emits distinct paired-sequence groups. In one
                        # mate and orientation a group has only one admitted offset.
                        if len(by_source)<2 and all(x[0]!=at and x[1]!=phys for x in by_source):
                            by_source.append((at,phys))
        calls = defaultdict(dict)
        for (offset,base),strata in evidence.items():
            for (mate,rev),support in strata.items():
                if len(support)==2:
                    calls[offset][base] = dict(mate=mate+1,reverse=rev,starts_and_ids=support)
                    break
        branches = [{'offset':offset,'alleles':alleles} for offset,alleles in sorted(calls.items()) if len(alleles)>1]
        return dict(status='alternative_context_observed' if branches else 'no_replicated_fork_observed',
                    core=word,matched_groups=len(groups),branches=branches)


def _registrations(arms, probes, policy):
    """All paired-register offsets witnessed on the two outward-facing core extensions."""
    threshold = chr(33+policy.quality)
    offsets = []
    for side,(start,seq,qual) in enumerate(arms):
        arm_offsets = defaultdict(set)
        for loc,word,(p,ss,sq),seed in probes:
            at = seq.find(word)
            while at>=0:
                mapped = start+at
                d = loc-mapped
                flank = at-1 if side==0 else at+len(word)
                seed_i = start+d+flank-p
                if (0<=flank<len(seq) and 0<=seed_i<len(ss) and seq[flank]==ss[seed_i]
                        and min(qual[flank],sq[seed_i],min(qual[at:at+len(word)]))>=threshold):
                    arm_offsets[d].add((loc,word,seed))
                at = seq.find(word,at+1)
        offsets.append(arm_offsets)
    return offsets


def _owner(cache, name, pose, refs):
    row = cache.row(name)
    starts,rev = pose
    refs = {s:data for s,data in refs.items() if s!=name and tuple(starts)!=tuple(data[0][0])}
    probes = [(loc,w,arm,s) for s,(_,_,ps) in refs.items() for loc,w,arm in ps]
    arms = _arms(row,pose)
    contracts = _registrations(arms,probes,cache.policy)
    matched = [sorted(a.get(0,())) for a in contracts]
    base = dict(matched_arms=[bool(a) for a in matched],
                matched_seed_ids=sorted({v[2] for side in matched for v in side}))
    if not all(matched):
        return base|dict(status='source_unresolved',reason='missing_outward_seed_anchor_on_one_or_both_mates')
    offsets = set(contracts[0]) & set(contracts[1])
    opposite = _registrations(_arms(row,(starts,not rev)),probes,cache.policy)
    rival = sorted([(d,False) for d in offsets if d!=0]+[(d,True) for d in opposite[0].keys() & opposite[1].keys()])
    if rival:
        return base|dict(status='alternative_context_observed',reason='second_seed_supported_paired_register',alternative_registers=rival)
    cores = sorted({v[1] for m in matched for v in m})
    responses = [cache.probe(w) for w in cores]
    threshold = chr(33+cache.policy.quality)
    def observed(i, arms):
        return {seq[i-start] for start,seq,qual in arms
                if start<=i<start+len(seq) and qual[i-start]>=threshold and seq[i-start] in 'ACGT'}
    alternative=set();resolved=set()
    for m in matched:
        for loc, word, seed in m:
            for branch in cache.probe(word).get('branches',()):
                site=loc+branch['offset']
                direct=observed(site,arms); anchor=observed(site,refs[seed][1])
                if len(direct)==1 and direct==anchor and direct<=branch['alleles'].keys():
                    resolved.add((site,word))
                else:
                    alternative.add((site,word))
    incomplete = [r['core'] for r in responses if r['status']=='resource_unresolved']
    evidence = dict(checked_core_words=cores,open_forks=sorted(alternative),
                    crossed_forks=sorted(resolved),unresolved_core_words=incomplete)
    if alternative:
        return base|evidence|dict(status='alternative_context_observed',reason='replicated_divergent_continuation_near_seed_core')
    if incomplete:
        return base|evidence|dict(status='resource_unresolved',reason='core_global_sequence_group_limit')
    conflicts = set()
    for (start,seq,qual),matched_arm in zip(arms,matched,strict=True):
        selected = {s for _,_,s in matched_arm}
        for s in selected:
            for p,ss,sq in refs[s][1]:
                for i in range(max(start,p),min(start+len(seq),p+len(ss))):
                    if (seq[i-start]!=ss[i-p] and min(qual[i-start],sq[i-p])>=threshold
                            and seq[i-start] in 'ACGT' and ss[i-p] in 'ACGT'):
                        conflicts.add(i)
    if conflicts:
        return base|evidence|dict(status='source_unresolved',reason='qualified_disagreement_with_anchor_context',sites=sorted(conflicts))
    return base|evidence|dict(status='local_track_supported',reason='two_outward_seed_anchors_and_no_observed_incompatible_context')


def annotate_origin(index, left_task, right_task, joined, cfg=None, *, cache=None):
    """Annotate every asserted owner and retain original candidate, membership and phase pointers."""
    cache = cache if cache is not None else OriginCache(index)
    if cache.index is not index:
        raise ValueError('The origin cache belongs to another index')
    out=[]; core_table={}; counts=Counter();phases=usable=0
    tasks=(left_task,right_task)
    for allocation in joined.get('allocations',[]):
        poses=allocation['owners']
        refs={}
        for task in tasks:
            n=task['seed']
            if n in poses:
                arms = _arms(cache.row(n), poses[n])
                refs[n] = poses[n], arms, _probes(arms,cache.policy)
        decisions={n:_owner(cache,n,p,refs) for n,p in sorted(poses.items())}
        counts.update(v['status'] for v in decisions.values())
        for v in decisions.values():
            for word in v.get('checked_core_words',[]):
                if word not in core_table:
                    core_table[word] = cache.probe(word)
        bridge_sets=[];phase_sets=[];sets={}
        for p in allocation.get('phases',[]):
            key=tuple(sorted(p['bridge_ids']))
            if key not in sets:
                sets[key]=len(bridge_sets)
                kept=[n for n in key if decisions[n]['status']=='local_track_supported']
                bridge_sets.append(dict(candidate_roles=key,usable_roles=kept,
                                unresolved_roles=[n for n in key if n not in kept]))
            ref=sets[key]
            phase_sets.append(ref);phases+=1;usable+=bool(bridge_sets[ref]['usable_roles'])
        out.append(dict(owners=decisions,bridge_sets=bridge_sets,phase_bridge_set=phase_sets))
    return dict(schema=SCHEMA,policy=asdict(cache.policy),input_status=joined['status'],scope='observed paired local track; equivalent unobserved copies remain possible',
                allocations=out,core_evidence=core_table,
                summary=dict(owner_decisions=dict(counts),phase_records=phases,phases_with_usable_bridges=usable))
