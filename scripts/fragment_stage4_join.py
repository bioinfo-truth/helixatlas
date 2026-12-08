"""Join two independently solved PE150 windows in compatible physical coordinate frames."""
from collections import defaultdict
from itertools import product

from scripts.fragment_crossing_context import footprint
from scripts.fragment_joint_crossings import close_crossings
from scripts.fragment_seed_link_context import unlinked_seed_branches

WIDTH = 150


def transform(pose, frame):
    (a, b), reverse = pose
    origin, reflected = frame
    if reflected:
        return (origin - b - WIDTH + 1, origin - a - WIDTH + 1), not reverse
    return (origin + a, origin + b), reverse


def proposed_frame(left, right):
    (a, b), rev_a = left
    (c, d), rev_b = right
    if b-a != d-c:
        return None
    return (a+d+WIDTH-1, True) if rev_a != rev_b else (a-c, False)


def scenarios(window):
    poses = {n:{tuple(o["starts"]):o["reversed"] for o in g["options"]} for g in window["supported"] for n in g["ids"]}
    poses[window["seed"]] = {(0,window["seed_insert"]-WIDTH):False}
    result = {}
    for explanation in window["explanations"]:
        choices = {name:(tuple(starts),poses[name][tuple(starts)]) for name,starts in explanation["placements"]}
        if set(choices) != set(poses):
            raise ValueError("local explanation omitted a certified physical owner")
        result[tuple(sorted(choices.items()))] = choices
    return list(result.values())


def start_evidence(poses, rows):
    observations = defaultdict(lambda:defaultdict(set))
    # Exact duplicates share the sequence projection. Physical identities and
    # quality classes remain in the placements ledger.
    seen = set()
    for name,(starts,rev) in poses.items():
        r=rows[name]
        key=(starts,rev,r.r1,r.r2,r.q1,r.q2)
        if key in seen:
            continue
        seen.add(key)
        for i,(b,q) in footprint(r,starts,rev).items():
            if q>=20:
                observations[i][b].add(starts)
    return observations,len(seen)


def confirmed(counts):
    return sorted(b for b,v in counts.items() if len(v)>=2)


def phase_evidence(poses, rows):
    by_signature=defaultdict(list)
    for name,(starts,rev) in poses.items():
        r=rows[name]
        by_signature[(starts,rev,r.r1,r.r2,r.q1,r.q2)].append(name)
    return [(starts, names, footprint(rows[names[0]],starts,rev)) for (starts,rev,*_),names in by_signature.items()]


def phase_at(evidence, sites, alleles):
    links=defaultdict(list)
    marg=[defaultdict(set),defaultdict(set)]
    for starts,names,calls in evidence:
        pair=tuple(calls[i][0] if i in calls and calls[i][1]>=20 else None for i in sites)
        if None not in pair:
            links[pair].extend(names)
        else:
            for j,b in enumerate(pair):
                if b is not None:
                    marg[j][b].add(starts)
    first,second=alleles
    options=[]
    for order in (second,list(reversed(second))):
        paths=list(zip(first,order,strict=True))
        failed=sorted(n for pair,ids in links.items() if pair not in paths for n in ids)
        options.append(dict(paths=paths,contradicted_by=failed))
    independent=all(len(marg[j][b])>=2 for j in (0,1) for b in alleles[j])
    return dict(sites=sites,alleles=alleles,options=options,
                bridge_ids=sorted(n for ids in links.values() for n in ids),
                marginal_starts_without_bridges=[{b:sorted(v) for b,v in m.items()} for m in marg],
                marginals_remain_independent=independent,
                remaining=sum(not o["contradicted_by"] for o in options))


def join(left,right,rows,*,scenario_budget=40000, overlap=38, require_context_agreement=False,
         require_linked_seed_context=False, require_reciprocal_seed_placements=False):
    require_linked_seed_context = require_linked_seed_context or require_reciprocal_seed_placements
    result=dict(seeds=[left["seed"],right["seed"]],frames=[],allocations=[],local_status=[left["status"],right["status"]])
    if any(w["status"]!="bounded_complete" for w in (left,right)):
        return result|dict(status="local_incomplete")
    a,b=scenarios(left),scenarios(right)
    if len(a)*len(b)>scenario_budget:
        return result|dict(status="resource_unresolved")
    witnesses=set()
    allocations=[]
    conditional=[]
    counter=defaultdict(int)
    for x,y in product(a,b):
        shared=x.keys() & y.keys()
        if not shared:
            continue
        grouped=defaultdict(list)
        for n in sorted(shared):
            grouped[(x[n],y[n])].append(n)
        counter["registration_signatures"]+=len(grouped)
        frames={proposed_frame(l,r) for l,r in grouped}
        if None in frames or len(frames)!=1:
            continue
        frame,=frames
        distinct={l[0] for l,r in grouped}
        if len(distinct)<2 or not shared-set(result["seeds"]):
            continue
        moved={n:transform(p,frame) for n,p in y.items()}
        assert all(x[n]==moved[n] for n in shared)
        poses=x|moved
        ev_left,_=start_evidence(x,rows)
        ev_right,_=start_evidence(moved,rows)
        common=ev_left.keys() & ev_right.keys()
        # Keep different evidence populations explicit when moving the seed.
        conflicts=[i for i in sorted(common) if confirmed(ev_left[i]) and confirmed(ev_right[i])
                   and set(confirmed(ev_left[i])).isdisjoint(confirmed(ev_right[i]))]
        branch_challenges = []
        if require_linked_seed_context and not conflicts:
            local_evidence, _ = start_evidence(poses, rows)
            branch_challenges = unlinked_seed_branches(result["seeds"], poses, rows, local_evidence,
                                                       phase_evidence(poses, rows), overlap)
        missing_seeds = sorted(set(result["seeds"]) - shared) if require_reciprocal_seed_placements else []
        if missing_seeds or ((require_context_agreement or require_linked_seed_context) and (conflicts or branch_challenges)):
            # A repeated track and a common locus with different alleles both
            # explain this register. Preserve it without asserting a joint phase.
            conditional.append(dict(frame=frame, shared_ids=sorted(shared), distinct_paired_starts=len(distinct),
                left_owners=x, right_owners=moved, conflicts=[
                    dict(site=i, left_starts={b:sorted(ev_left[i][b]) for b in confirmed(ev_left[i])},
                         right_starts={b:sorted(ev_right[i][b]) for b in confirmed(ev_right[i])})
                    for i in conflicts], **({"seed_branch_challenges":branch_challenges} if branch_challenges else {}),
                **({"seeds_missing_from_opposite_window":missing_seeds} if missing_seeds else {})))
            continue
        inverse = (frame[0] if frame[1] else -frame[0], frame[1])
        move_right = lambda p: transform(p, frame)
        move_left = lambda p: transform(p, inverse)
        right_frame = {n:move_left(p) for n,p in poses.items()}
        extra_left, proofs_left = close_crossings(left,right,poses,rows,move_right,overlap)
        extra_right, proofs_right = close_crossings(right,left,right_frame,rows,move_left,overlap)
        for name, pose in extra_right.items():
            if name in extra_left and extra_left[name] != move_right(pose):
                raise ValueError("joint crossing proofs disagree on the same molecule")
        poses.update(extra_left)
        poses.update({n:move_right(p) for n,p in extra_right.items()})
        witnesses.add(frame)
        all_ev,structure=start_evidence(poses,rows)
        counter["joint_footprint_signatures"]+=structure
        joint_sites=[i for i in all_ev if len(confirmed(all_ev[i]))==2]
        left_sites=[i for i in joint_sites if i in ev_left]
        right_sites=[i for i in joint_sites if i in ev_right]
        tests=set(tuple(sorted((i,j))) for i in left_sites for j in right_sites if i!=j)
        phases=[]
        evidence=phase_evidence(poses,rows) if tests else ()
        for i,j in sorted(tests):
            al=[confirmed(all_ev[t]) for t in (i,j)]
            if any(len(z)!=2 or set(z)!=all_ev[t].keys() for z,t in zip(al,(i,j),strict=True)):
                continue
            phases.append(phase_at(evidence,(i,j),al))
        allocations.append(dict(frame=frame,joint_crossing_proofs=proofs_left+proofs_right,shared_ids=sorted(shared),distinct_paired_starts=len(distinct),
                                owners={n:poses[n] for n in sorted(poses)},shared_observed_sites=len(common),
                                conflicting_confirmed_sites=conflicts,phases=phases))
    if conditional:
        # Other coordinate alternatives remain conditional on co-location as well.
        return result|dict(status="ambiguous_context", conditional_frames=sorted(witnesses|{c["frame"] for c in conditional}),
                           conditional_registrations=conditional, compatible_allocations=allocations,
                           possible_relations=["shared_locus","distinct_occurrences"], work=dict(counter))
    return result|dict(status="joined" if allocations else "unresolved",frames=sorted(witnesses),
                       allocations=allocations,work=dict(counter))
