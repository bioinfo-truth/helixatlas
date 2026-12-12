"""Design a cross-library assay from observed invariant flanks; pass only test seed IDs to inference."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from zlib import crc32

from pilot import reverse_complement
from scripts.fragment_crossing_context import footprint
from scripts.fragment_raster import strands
from scripts.fragment_real_fastq import admissible_seed_quality, fastq_pairs, seed_offset
from scripts.fragment_stage3_acceptance import read_json, sha, write_json
from scripts.fragment_stage4_validation import inputs

K=38
TARGETS=(-275,-220,-160,-100,-40,20,80,140)


def learn(manifest, discovery, ablation, output):
    _,rows,_=inputs(manifest)
    result=read_json(discovery)
    positive=read_json(ablation)
    if positive["status"]!="contraction_replayed":
        raise ValueError("expected a raw development ablation")
    window,=(j for j in result["joins"] if j["seeds"]==positive["seeds"])
    allocation,=window["allocations"]
    variants=defaultdict(set)
    words=defaultdict(lambda:defaultdict(set))
    for name,(starts,rev) in allocation["owners"].items():
        row=rows[name]
        for i,(base,quality) in footprint(row,starts,rev).items():
            if quality>=20:
                variants[i].add(base)
        arms=strands((row.r2,row.r1) if rev else (row.r1,row.r2))
        for start,arm in zip(starts,arms,strict=True):
            for i in range(len(arm)-K+1):
                words[arm[i:i+K]][start+i].add(tuple(starts))
    polymorphic={i for i,bases in variants.items() if len(bases)>1}
    anchors={}
    for word,locations in sorted(words.items()):
        if len(locations)!=1 or reverse_complement(word) in words:
            continue
        pos,starts=next(iter(locations.items()))
        if len(starts)>=2 and not any(i in polymorphic for i in range(pos,pos+K)):
            anchors[word]=pos
    if not anchors:
        raise ValueError("development region has no invariant register")
    write_json(output,dict(discovery_sha=sha(discovery),ablation_sha=sha(ablation),
                           template_origin=positive["seeds"][0],sites=positive["sites"],words=anchors))


def hits(raw, anchors):
    poses=set()
    for i in range(len(raw)-K+1):
        entry=anchors.get(raw[i:i+K])
        if entry:
            pos,rev=entry
            poses.add((pos-(len(raw)-K-i if rev else i),rev))
    return poses


def select(manifest, template, output):
    frozen=read_json(manifest)
    assay=read_json(template)
    cfg=frozen["geometry"]
    anchors={word:(pos,False) for word,pos in assay["words"].items()}
    anchors.update({reverse_complement(word):(pos,True) for word,pos in assay["words"].items()})
    eligible=[]
    for row in fastq_pairs(*map(Path,frozen["files"])):
        if len(row.r1)!=150 or len(row.r2)!=150 or not crc32(row.pair_id.encode())%8:
            continue
        first=hits(row.r1,anchors)
        if not first:
            continue
        second=hits(row.r2,anchors)
        if not second or set(row.r1+row.r2)-set("ACGT"):
            continue
        offset=seed_offset(row,cfg["overlap"])
        if offset is None or not cfg["minimum_insert"]<=150+offset<=cfg["maximum_insert"]:
            continue
        if not admissible_seed_quality(row,cfg["overlap"],True):
            continue
        matches={(min(a,b),rev) for a,rev in first for b,rev_b in second
                 if rev!=rev_b and (a-b if rev else b-a)==offset}
        if len(matches)==1:
            left,rev=matches.pop()
            eligible.append((row.pair_id,left,rev,offset))
    chosen={}
    for site in TARGETS:
        options=[(abs(left-site),name,left,rev,offset) for name,left,rev,offset in eligible if name not in chosen and abs(left-site)<=35]
        if options:
            _,name,left,rev,offset=min(options)
            # The reverse seed's first sequenced base is the outer right endpoint.
            origin=left+offset+149 if rev else left
            sites=sorted((origin-i if rev else i-origin) for i in assay["sites"])
            chosen[name]=dict(target=site,left=left,origin=origin,reflected=rev,sites=sites)
    pairs=[dict(seeds=[n,m]) for i,n in enumerate(chosen) for m in list(chosen)[i+1:]
           if 1<=abs(chosen[n]["left"]-chosen[m]["left"])<=190]
    write_json(output,dict(assay_kind="transfer",freeze_sha=sha(manifest),template_sha=sha(template),
               eligible=len(eligible),nominees=chosen,selected=pairs))


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    actions=parser.add_subparsers(dest="action",required=True)
    learn_args=actions.add_parser("learn")
    for key in ("manifest","discovery","ablation","output"):
        learn_args.add_argument(key,type=Path)
    select_args=actions.add_parser("select")
    for key in ("manifest","template","output"):
        select_args.add_argument(key,type=Path)
    args=vars(parser.parse_args())
    action=args.pop("action")
    (learn if action=="learn" else select)(**args)
