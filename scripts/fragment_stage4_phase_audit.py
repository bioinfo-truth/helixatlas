"""Independently audit raw spanning molecules for a sealed Stage 4 ablation."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zlib import crc32

from scripts.fragment_adapter_qc_validation import record_alignment_input
from scripts.fragment_stage3_acceptance import read_json, sha, write_json
from scripts.fragment_stage4_opportunity import calls_from_sam
from scripts.fragment_stage4_score import reference_pose


def individual_windows(folder, discovery, ablation, phase):
    from scripts.fragment_stage4_join import confirmed, phase_at, phase_evidence, scenarios, start_evidence, transform
    from scripts.fragment_stage4_validation import inputs
    _, rows, _ = inputs(folder / "freeze.json")
    before=read_json(discovery)
    frame,=ablation["restored_frames"]
    result={}
    for ix,seed in enumerate(ablation["seeds"]):
        assignments=[]
        for placement in scenarios(before["windows"][seed]):
            known={name:transform(p,frame) for name,p in placement.items()} if ix else placement
            evidence,_=start_evidence(known,rows)
            sites=phase["sites"]
            alleles=[confirmed(evidence[i]) for i in sites]
            calls=phase_at(phase_evidence(known,rows),sites,phase["alleles"])
            assignments.append(dict(confirmed=alleles,bridge_ids=calls["bridge_ids"],
                                    identifiable_phase=calls["remaining"] if alleles==phase["alleles"] else None))
        result[seed]=assignments
    return result


def audit(stage, folder, panel, ablation_file="ablation.json"):
    disc=folder/"discovery.json"
    score=read_json(folder/"score.json")
    if sha(disc)!=score["discovery_sha256"]:
        raise ValueError("Reference audit requires scored, sealed discovery")
    ab=read_json(folder/ablation_file)
    if ab["status"]!="contraction_replayed":
        return dict(status="no_replayed_contraction")
    sys.path.insert(0,str(stage/"metadata"))
    from mock_reference_calibration import mapped_pairs
    material=read_json(folder/"freeze.json")
    paths=tuple(map(Path,material["files"]))
    seeds=set(ab["seeds"])
    with TemporaryDirectory(dir=folder) as tmp:
        mates=record_alignment_input(paths,Path(tmp),seeds)
        anchors={name:(a,b,length) for name,a,b,length in mapped_pairs(panel,mates,3)}
    if not seeds<=anchors.keys():
        return dict(status="reference_unresolved",seed_count=len(anchors))
    anchor=anchors[ab["seeds"][0]]
    first=anchor[0]
    reverse=bool(int(first[1]) & 16)
    origin=int(first[3])+149*reverse
    sites=[origin-i if reverse else origin+i for i in ab["sites"]]
    comp=str.maketrans("ACGT","TGCA")
    cfg=material["geometry"]
    links={}
    marginal=[defaultdict(set),defaultdict(set)]
    phase=ab["restored_phase"][0]
    for name,a,b,length in mapped_pairs(panel,paths,4):
        if crc32(name.encode())%8==0 or a[2]!=first[2] or not cfg["minimum_insert"]<=length<=cfg["maximum_insert"]:
            continue
        if max(int(a[3]),int(b[3]))+149<min(sites) or min(int(a[3]),int(b[3]))>max(sites):
            continue
        # The engine can recruit from either window; take the full union of
        # reference-local physical owners, then count each read pair once.
        if not any(cfg["minimum_start"]<=starts[0]<=starts[1]<=cfg["maximum_start"]
                   for root in anchors.values()
                   if (pose:=reference_pose(root,(a,b,length))) is not None
                   for starts in [pose[0]]):
            continue
        calls=calls_from_sam(a,b)
        bases=[calls[i].translate(comp) if reverse else calls[i] for i in sites if i in calls]
        starts,_=reference_pose(anchor,(a,b,length))
        if len(bases)==2:
            links[name]=bases
        elif bases:
            marginal[0 if sites[0] in calls else 1][bases[0]].add(tuple(starts))
    remaining=[o["paths"] for o in phase["options"] if not o["contradicted_by"]]
    consistent=bool(len(remaining)==1 and links and all(bs in remaining[0] for bs in links.values()))
    removed=set(ab["removed"])
    missing=sorted(links.keys()-removed)
    starts_verified=all(len(marginal[j][b])>=2 for j in (0,1) for b in phase["alleles"][j])
    return dict(status="raw_witnesses_verified" if consistent and starts_verified and not missing else "partial_or_discordant",
                discovery_sha=sha(disc),ablation_sha=sha(folder/ablation_file),seeds=ab["seeds"],sites=ab["sites"],
                independently_placed_bridges=links,unremoved_reference_bridge_ids=missing,
                removed_without_reference_bridge=sorted(removed-links.keys()),reference_agrees=consistent,
                individual_windows=individual_windows(folder,disc,ab,phase),
                marginals_still_supported=starts_verified,
                remaining_start_counts=[{b:len(starts) for b,starts in rec.items()} for rec in marginal])


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("stage","folder","panel"):
        p.add_argument(name,type=Path)
    p.add_argument("--target",action="store_true")
    args=p.parse_args()
    stem="target-" if args.target else ""
    write_json(args.folder/(stem+"raw-phase-audit.json"),audit(args.stage,args.folder,args.panel,stem+"ablation.json"))
