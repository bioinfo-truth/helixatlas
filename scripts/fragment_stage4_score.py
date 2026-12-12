"""Score frozen cross-window predictions with the separate reference mapper."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from scripts.fragment_adapter_qc_validation import record_alignment_input
from scripts.fragment_stage3_acceptance import read_json, sha, write_json


def reference_frame(left, right):
    a, b = left[0], right[0]
    if a[2] != b[2]:
        return None
    reverse_a, reverse_b = (bool(int(row[1]) & 16) for row in (a, b))
    sign = -1 if reverse_a else 1
    position_a = int(a[3]) + 149 * reverse_a
    position_b = int(b[3]) + 149 * reverse_b
    return [sign * (position_b - position_a), reverse_a != reverse_b]


def reference_pose(anchor, target):
    frame = reference_frame(anchor, target)
    if frame is None:
        return None
    origin, reflected = frame
    if reflected:
        return [[origin - target[2] + 1, origin - 149], True]
    return [[origin, origin + target[2] - 150], False]


def evaluate(item, windows, positions):
    n, m = item["seeds"]
    record = dict(seeds=[n,m], kind=item["kind"], local_status=item["local_status"],
                  frames=item["frames"], discovery_status=item["status"])
    if n not in positions or m not in positions:
        return record | dict(status="reference_unresolved")
    a,b = positions[n],positions[m]
    truth = reference_frame(a,b)
    predicted = item["frames"]
    # A cyclic control may genuinely be adjacent. Classify it from the mapper.
    distant = truth is None or abs(truth[0]) > 1100
    if predicted:
        status = ("correct" if len(predicted)==1 else "truth_retained") if truth in predicted else "wrong"
    else:
        status = "distant_unjoined" if distant else "near_unresolved"
    from scripts.fragment_stage4_opportunity import calls_from_sam
    promoted={c["id"] for allocation in item["allocations"] for c in allocation.get("joint_crossing_proofs",())}
    promoted_scores={}
    for owner in sorted(promoted):
        if owner not in positions:
            promoted_scores[owner]="reference_unresolved"
            continue
        placements=[a["owners"].get(owner) for a in item["allocations"]]
        known=reference_pose(a,positions[owner])
        if known is not None and known in placements:
            promoted_scores[owner]="correct" if all(p==known for p in placements) else "truth_retained"
        elif any(p is None for p in placements):
            promoted_scores[owner]="conditional_unresolved"
        else:
            promoted_scores[owner]="wrong"
    phases=[]
    for allocation in item["allocations"]:
        for ph in allocation["phases"]:
            bridges=ph["bridge_ids"]
            reference_verified=[name for name in bridges if name in positions and
                                reference_pose(a,positions[name])==allocation["owners"][name]]
            verified_calls={}
            origin=int(a[0][3])+(149 if int(a[0][1]) & 16 else 0)
            sign=-1 if int(a[0][1]) & 16 else 1
            complement=str.maketrans("ACGT","TGCA")
            surviving={tuple(c) for option in ph["options"] if not option["contradicted_by"] for c in option["paths"]}
            for name in reference_verified:
                x,y,_=positions[name]
                calls=calls_from_sam(x,y)
                if all(origin+sign*i in calls for i in ph["sites"]):
                    bases=tuple(calls[origin+sign*i].translate(complement) if sign==-1 else calls[origin+i] for i in ph["sites"])
                    if bases in surviving:
                        verified_calls[name]=bases
            phases.append(dict(sites=ph["sites"],remaining=ph["remaining"],bridges=bridges,
                               reference_confirmed_alleles=verified_calls,
                               reference_placed_bridge_ids=reference_verified))
    return record | dict(status=status,reference=truth,distant=distant,phases=phases,joint_owner_score=promoted_scores,
                         seed_insert_agreement=[windows[k].get("seed_insert")==pos[2] for k,pos in ((n,a),(m,b))])


def score(stage, folder, panel):
    if folder.parent.name == "blind":
        ledger = folder.parent / "sealed-predictions.sha256"
        if not ledger.is_file():
            raise ValueError("independent reference scoring requires sealed predictions")
        frozen = {}
        for line in ledger.read_text().splitlines():
            digest, path = line.split(maxsplit=1)
            frozen[Path(path)] = digest
        plan_path=folder.parent.parent/"input/panel-plan.json"
        if plan_path.is_file():
            plan=read_json(plan_path)
            expected=set()
            for i in plan["blocks"]:
                sibling=folder.parent/str(i)
                expected.update(sibling/name for name in ("discovery.json","ablation.json","target-ablation.json"))
                extras=list(sibling.glob("replay-*.json"))
                if len(extras)>plan["max_extra_replays"] or set(extras)!={sibling/f"replay-{j}.json" for j in range(len(extras))}:
                    raise ValueError("unexpected replay series")
                expected.update(extras)
        else:
            expected = {folder.parent / str(i) / name for i in range(3)
                        for name in ("discovery.json", "ablation.json")}
            assay=folder/"phase-screen.json"
            if assay.is_file() and read_json(assay).get("assay_kind")=="transfer":
                expected.update(folder.parent/str(i)/"target-ablation.json" for i in range(3))
        if frozen.keys() != expected or any(sha(path) != digest for path, digest in frozen.items()):
            raise ValueError("independent prediction ledger is incomplete or changed")
    sys.path.insert(0,str(stage/"metadata"))
    from mock_reference_calibration import mapped_pairs
    frozen=read_json(folder/"freeze.json")
    discovery=read_json(folder/"discovery.json")
    windows=discovery["windows"]
    wanted=set(windows) | {name for j in discovery["joins"] for a in j["allocations"]
                           for p in a["phases"] for name in p["bridge_ids"]}
    wanted.update(c["id"] for j in discovery["joins"] for a in j["allocations"] for c in a.get("joint_crossing_proofs",()))
    with TemporaryDirectory(dir=folder) as tmp:
        mates=record_alignment_input(tuple(map(Path,frozen["files"])),Path(tmp),wanted)
        positions={n:(a,b,length) for n,a,b,length in mapped_pairs(panel,mates,4)}
    results=[evaluate(j,windows,positions) for j in discovery["joins"]]
    write_json(folder/"score.json",dict(discovery_sha256=sha(folder/"discovery.json"),panel_sha256=sha(panel),
               primary_seeds=discovery["seed_count"],targets=len(wanted),mapped=len(positions),
               counts=dict(Counter(i["status"] for i in results)),results=results))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("stage","folder","panel"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    score(a.stage,a.folder,a.panel)
