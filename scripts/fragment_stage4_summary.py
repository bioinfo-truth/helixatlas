"""Summarize the prespecified Stage 4 independent predictions and their opportunities."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

from scripts.fragment_stage3_acceptance import read_json, sha, write_json


def summarize(root):
    rows=[]
    scores=[]
    replay=[]
    opp=[]
    hashes={}
    for i in range(3):
        folder=root/"blind"/str(i)
        for file in ("freeze","discovery","ablation","score","opportunity"):
            path=folder/f"{file}.json"
            hashes[str(path)]=sha(path)
        f=read_json(folder/"freeze.json")
        d=read_json(folder/"discovery.json")
        result=read_json(folder/"score.json")
        ablation=read_json(folder/"ablation.json")
        opportunities=read_json(folder/"opportunity.json")["seeds"]
        if d["freeze_sha"]!=sha(folder/"freeze.json") or result["discovery_sha256"]!=sha(folder/"discovery.json"):
            raise ValueError("source mismatch")
        for x in f["seeds"]:
            n=x["seed"]
            rows.append(dict(seed=n,stratum=x["stratum"],local=d["windows"][n]["status"],
                             biological_neighbor=bool(d["nominations"][n].keys()-{"cyclic_control"})))
            opp.append(opportunities[n])
        scores.extend(result["results"])
        verified=False
        for j in result["results"]:
            if j["status"] not in {"correct","truth_retained"} or j["seeds"]!=ablation.get("seeds"):
                continue
            for p in j.get("phases",[]):
                if p["sites"]==ablation.get("sites") and p["remaining"]==1 and p.get("reference_confirmed_alleles",p["reference_placed_bridge_ids"]):
                    verified=True
        replay.append(dict(slice=i,status=ablation["status"],reference_placed_witness=verified))
    scoreable=[x for x in scores if x["status"]!="reference_unresolved"]
    # Count naturally nominated challenges separately from arbitrarily paired seeds.
    challenges=sum(r["kind"]!="cyclic_control" and (r["status"]=="truth_retained" or
                   (r["status"]=="distant_unjoined" and all(s=="bounded_complete" for s in r["local_status"])))
                   for r in scoreable)
    grades=dict(correct_join=any(r["status"]=="correct" for r in scoreable),
                no_known_wrong_join=not any(r["status"]=="wrong" or "wrong" in r.get("joint_owner_score",{}).values() for r in scoreable),
                natural_repeat_or_distant_challenge=bool(challenges),
                independently_scored_phase_and_ablation=any(r["status"]=="contraction_replayed" and
                                                            r["reference_placed_witness"] for r in replay))
    return dict(passed=all(grades.values()),gates=grades,seeds=len(rows),seeds_with_neighbors=sum(x["biological_neighbor"] for x in rows),
                local_status=dict(Counter(x["local"] for x in rows)),scoreable_pairs=len(scoreable),
                reference_grades=dict(Counter(x["status"] for x in scores)),by_kind={k:dict(Counter(r["status"] for r in scores
                          if r["kind"]==k)) for k in sorted({r["kind"] for r in scores})},
                replay=replay,reference_scoreable_primary=sum("local_fragments" in x for x in opp),
                seeds_with_other_starts=sum(x.get("other_start_pairs",0)>0 for x in opp),
                seeds_with_biallelic_sites=sum(bool(x.get("confirmed_biallelic_sites",[])) for x in opp),
                seeds_with_ablation_opportunity=sum(x.get("ablation_opportunities",0)>0 for x in opp),
                source_sha256=hashes)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    write_json(a.root/"blind"/"summary.json",summarize(a.root))
