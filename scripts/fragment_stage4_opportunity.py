"""After unblinding, ask which frozen seeds had reference-local evidence in the input."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zlib import crc32

from scripts.fragment_adapter_qc_validation import record_alignment_input
from scripts.fragment_stage3_acceptance import read_json, sha, write_json
from scripts.fragment_stage4_score import reference_pose


def calls_from_sam(first,second):
    calls=defaultdict(set)
    for mate in (first,second):
        start=int(mate[3])
        for i,(base,q) in enumerate(zip(mate[9],mate[10],strict=True),start):
            if base in "ACGT" and ord(q)>=53:
                calls[i].add(base)
    return {i:next(iter(b)) for i,b in calls.items() if len(b)==1}


def evaluate(name,local):
    starts=defaultdict(lambda:defaultdict(set))
    for pair,name_calls in local.values():
        for i,b in name_calls.items():
            starts[i][b].add(pair)
    variants={i:sorted(alleles) for i,alleles in starts.items()
              if len(alleles)==2 and min(map(len,alleles.values()))>=2}
    phase_pairs=0
    linkable=0
    independent=0
    sites=sorted(variants)
    for k,i in enumerate(sites):
        for j in sites[k+1:]:
            phase_pairs+=1
            marginal=[defaultdict(set),defaultdict(set)]
            bridges={}
            for owner,(pair,bases) in local.items():
                a,b=bases.get(i),bases.get(j)
                if a and b:
                    bridges[owner]=(a,b)
                elif a:
                    marginal[0][a].add(pair)
                elif b:
                    marginal[1][b].add(pair)
            if not bridges:
                continue
            al,bl=variants[i],variants[j]
            families=[set(zip(al,bl)),set(zip(al,reversed(bl)))]
            if sum(set(bridges.values())<=family for family in families)!=1:
                continue
            linkable+=1
            if name not in bridges and all(len(marginal[t][b])>=2 for t,site in enumerate((i,j)) for b in variants[site]):
                independent+=1
    return dict(local_fragments=len(local),independent_start_pairs=len({p for p,calls in local.values()}),
                other_start_pairs=len({p for n,(p,calls) in local.items() if n!=name}),
                confirmed_biallelic_sites=sites,possible_site_pairs=phase_pairs,
                phase_with_raw_witness=linkable,ablation_opportunities=independent)


def audit(stage,folder,panel):
    # Mandatory independent-score receipt: diagnostic reference calls follow unblinding.
    scored=read_json(folder/"score.json")
    if scored["discovery_sha256"]!=sha(folder/"discovery.json"):
        raise ValueError("score and discovery differ")
    sys.path.insert(0,str(stage/"metadata"))
    from mock_reference_calibration import mapped_pairs
    f=read_json(folder/"freeze.json")
    paths=tuple(map(Path,f["files"]))
    names={r["seed"] for r in f["seeds"]}
    with TemporaryDirectory(dir=folder) as d:
        mates=record_alignment_input(paths,Path(d),names)
        anchors={n:(a,b,length) for n,a,b,length in mapped_pairs(panel,mates,3)}
    groups=defaultdict(list)
    for n,(first,second,length) in anchors.items():
        groups[first[2]].append(n)
    local={n:{} for n in anchors}
    cfg=f["geometry"]
    for n,a,b,length in mapped_pairs(panel,paths,4):
        if crc32(n.encode())%8==0 or not cfg["minimum_insert"]<=length<=cfg["maximum_insert"]:
            continue
        calls=None
        for root in groups.get(a[2],()):
            pose,rev=reference_pose(anchors[root],(a,b,length))
            if cfg["minimum_start"]<=pose[0] and pose[1]<=cfg["maximum_start"]:
                if calls is None:
                    calls=calls_from_sam(a,b)
                local[root][n]=(tuple(pose),calls)
    write_json(folder/"opportunity.json",dict(freeze_sha=sha(folder/"freeze.json"),
               unique_reference_seed_count=len(anchors),total_seeds=len(names),seeds={
               n:evaluate(n,local[n]) if n in anchors else {"status":"reference_unresolved"} for n in sorted(names)}))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("stage","folder","panel"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    audit(a.stage,a.folder,a.panel)
