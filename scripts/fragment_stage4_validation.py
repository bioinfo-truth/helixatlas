"""Discover blinded overlapping seed pairs and replay a raw linkage ablation."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import signal
from scripts.fragment_adapter_qc_validation import WindowTimedOut, alarm_expired
from scripts.fragment_stage3_branch_validation import WINDOW_SECONDS

from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_integrated_local import integrated_window
from scripts.fragment_real_fastq import admissible_seed_quality, seed_offset
from scripts.fragment_stage3_acceptance import read_json, sha, write_json
from scripts.fragment_stage3_branch_validation import load_ready
from scripts.fragment_trunk_links import trunk_patches
from scripts.fragment_stage4_join import join


def solve_seeds(names, rows, config):
    if not names:
        return {}
    first,patch,_=trunk_patches({n:(rows[n].r1,rows[n].r2) for n in names},rows.values())
    out={}
    handler=signal.signal(signal.SIGALRM,alarm_expired)
    try:
        for name in sorted(names):
            signal.setitimer(signal.ITIMER_REAL,WINDOW_SECONDS)
            try:
                out[name]=integrated_window(rows[name],first[name],patch[name],rows,config)
            except WindowTimedOut:
                out[name]=dict(seed=name,status="operational_unfinished",supported=[],candidates=[])
            finally:
                signal.setitimer(signal.ITIMER_REAL,0)
            print(name,out[name]["status"],flush=True)
    finally:
        signal.signal(signal.SIGALRM,handler)
    return out


def neighbors(w, rows, cfg):
    supported={n for r in w["supported"] for n in r["ids"]}
    choices=defaultdict(list)
    for rec in w["candidates"]:
        for n in rec["ids"]:
            if n==w["seed"]:continue
            row=rows[n]
            offset=seed_offset(row,cfg.overlap)
            if offset is None or not cfg.minimum_insert<=150+offset<=cfg.maximum_insert or not admissible_seed_quality(row,cfg.overlap,True):
                continue
            for pose in rec["options"]:
                if pose["starts"][1]-pose["starts"][0]!=offset:continue
                distance=abs(pose["starts"][0])
                if 0<distance<=150:
                    choices["supported" if n in supported else "candidate_only"].append((abs(distance-20),n))
    return {k:min(group)[1] for k,group in choices.items()}


def inputs(manifest):
    f=read_json(manifest)
    paths=tuple(map(Path,f["files"]))
    if any(sha(p)!=f["file_sha256"][str(p)] for p in paths):raise ValueError("frozen FASTQ changed")
    rows={r.pair_id:r for r in load_ready(paths)}
    return f,rows,GrowthConfig(**f["geometry"])


def discover(manifest, output, primary=None, phase_screen=None, *, require_context_agreement=False,
             require_linked_seed_context=False, require_reciprocal_seed_placements=False):
    f,rows,cfg=inputs(manifest)
    seeds=[x["seed"] for x in f["seeds"]]
    windows=solve_seeds(seeds,rows,cfg) if primary is None else {w["seed"]:w for w in read_json(primary)["windows"]}
    if set(windows)!=set(seeds):raise ValueError("incomplete primary windows")
    nominations={n:neighbors(windows[n],rows,cfg) for n in seeds}
    for i,n in enumerate(seeds):
        nominations[n]["cyclic_control"]=seeds[(i+1)%len(seeds)]
    new={m for d in nominations.values() for m in d.values()}-set(windows)
    assays=[]
    if phase_screen:
        screen=read_json(phase_screen)
        if screen["freeze_sha"]!=sha(manifest):
            raise ValueError("enriched seeds do not belong to this frozen sample")
        assays=[tuple(case["seeds"]) for case in screen["selected"]]
        new.update(n for pair in assays for n in pair if n not in windows)
    windows.update(solve_seeds(new,rows,cfg))
    joined=[]
    rules = {k:True for k, enabled in (
        ("require_context_agreement", require_context_agreement),
        ("require_linked_seed_context", require_linked_seed_context),
        ("require_reciprocal_seed_placements", require_reciprocal_seed_placements),
    ) if enabled}
    for n in seeds:
        for label,m in sorted(nominations[n].items()):
            joined.append(dict(kind=label,**join(windows[n],windows[m],rows,overlap=cfg.overlap,**rules)))
    for n,m in assays:
        joined.append(dict(kind="phase_screen",**join(windows[n],windows[m],rows,overlap=cfg.overlap,**rules)))
    write_json(output,dict(freeze_sha=sha(manifest),seed_count=len(seeds),nominations=nominations,
                           screen_sha=sha(phase_screen) if phase_screen else None,enriched_pairs=assays,
                           windows=windows,joins=joined, **rules))


def phase_cases(before, target_sites=None):
    selected=[]
    for w in before["joins"]:
        if len(w["allocations"])!=1:continue
        a=w["allocations"][0]
        for ph in a["phases"]:
            if target_sites is not None and tuple(ph["sites"]) != tuple(target_sites.get(w["seeds"][0], ())):
                continue
            drop=set(ph["bridge_ids"])
            if (drop and not drop.intersection(w["seeds"]) and ph["remaining"]==1
                    and ph["marginals_remain_independent"]):
                selected.append((tuple(w["seeds"]),tuple(ph["sites"]),ph))
    return sorted(selected,key=lambda x:(x[0],x[1]))


def ablate(manifest, discovery, out, *, target_sites=None, case=None):
    _,rows,cfg=inputs(manifest)
    before=read_json(discovery)
    rules={k:True for k in ("require_context_agreement","require_linked_seed_context","require_reciprocal_seed_placements") if before.get(k)}
    selected=phase_cases(before,target_sites)
    if case is not None:
        selected=[x for x in selected if x[:2]==case]
        if not selected:
            raise ValueError("requested replay absent from discovery")
    if not selected:
        write_json(out,dict(status="no_eligible_phase",selected=0))
        return
    seeds,sites,phase=min(selected,key=lambda x:(x[0],x[1]))
    drop=set(phase["bridge_ids"])
    reduced={n:r for n,r in rows.items() if n not in drop}
    w=solve_seeds(set(seeds),reduced,cfg)
    hidden=join(w[seeds[0]],w[seeds[1]],reduced,overlap=cfg.overlap,**rules)
    restored=solve_seeds(set(seeds),rows,cfg)
    full=join(restored[seeds[0]],restored[seeds[1]],rows,overlap=cfg.overlap,**rules)
    write_json(out,replay_result(seeds,sites,phase,len(selected),hidden,full))


def replay_result(seeds,sites,phase,selected_count,hidden,full):
    drop=set(phase["bridge_ids"])
    choices=[p for a in hidden["allocations"] for p in a["phases"] if tuple(p["sites"])==sites]
    recovered=[p for a in full["allocations"] for p in a["phases"] if tuple(p["sites"])==sites]
    valid=bool(choices and recovered and len(choices)==len(hidden["allocations"]) and len(recovered)==len(full["allocations"])
               and all(p["remaining"]==2 and not p["bridge_ids"] and p["marginals_remain_independent"] for p in choices)
               and all(p==phase or read_normalized(p)==phase for p in recovered) and hidden["frames"]==full["frames"])
    return dict(status="contraction_replayed" if valid else "geometry_or_linkage_changed",selected=selected_count,
                        seeds=seeds,sites=sites,removed=sorted(drop),hidden_frames=hidden["frames"],restored_frames=full["frames"],
                        hidden_phase=choices,restored_phase=recovered)


def read_normalized(record):
    import json
    return json.loads(json.dumps(record))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("action",choices=("discover","ablate"));p.add_argument("manifest",type=Path)
    p.add_argument("output",type=Path);p.add_argument("--primary",type=Path);p.add_argument("--discovery",type=Path)
    p.add_argument("--phase-screen",type=Path)
    p.add_argument("--target-screen",type=Path)
    p.add_argument("--require-context-agreement",action="store_true",help="Keep a geometric registration conditional when the windows confirm disjoint alleles")
    p.add_argument("--require-linked-seed-context",action="store_true",
                   help="Also check which observed seed branch physically extends into the opposite seed")
    p.add_argument("--require-reciprocal-seed-placements", action="store_true",
                   help="Require both local windows to place the opposite physical seed before asserting one locus")
    a=p.parse_args()
    if a.action=="discover":discover(a.manifest,a.output,a.primary,a.phase_screen,
        require_context_agreement=a.require_context_agreement,require_linked_seed_context=a.require_linked_seed_context,
        require_reciprocal_seed_placements=a.require_reciprocal_seed_placements)
    else:
        targets=None
        if a.target_screen:
            screen=read_json(a.target_screen)
            if screen["freeze_sha"]!=sha(a.manifest):
                raise ValueError("target assay belongs to another slice")
            targets={n:v["sites"] for n,v in screen["nominees"].items()}
        ablate(a.manifest,a.discovery,a.output,target_sites=targets)
