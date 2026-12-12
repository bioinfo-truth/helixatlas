"""Verify cold whole-library reports and compare all fragment-local scientific decisions."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

from scripts.fragment_whole_runstate import digest, fingerprint, read_json, unpack, write_json


def report_at(root):
    report=read_json(root/"report.json")
    batch=read_json(root.parent/"batch-state.json")
    matching=[r for r in batch["complete"] if r["sample"]==report["sample"]]
    if (batch["status"]!="complete" or len(matching)!=1 or matching[0]["report_sha256"]!=digest(root/"report.json")
            or matching[0]["science"]!=report["scientific_sha256"] or
            fingerprint({k:v for k,v in report.items() if k!="scientific_sha256"})!=report["scientific_sha256"]):
        raise ValueError("Report integrity check failed")
    ledger=report["nomination_ledger"]
    if digest(root/ledger["path"])!=ledger["sha256"]:
        raise ValueError("Nomination ledger integrity check failed")
    if "projection" in report:
        field=report["projection"]
        for name,sha in field["files"].items():
            if digest(root/field["artifact"]/name)!=sha:
                raise ValueError(f"Corrupt global projection column {name}")
        if digest(root/field["contexts"])!=field["contexts_sha256"]:
            raise ValueError("Corrupt local projection contexts")
    return report


def load_unit(root, meta):
    path=root/meta["artifact"]
    if not path.resolve().is_relative_to(root.resolve()) or digest(path)!=meta["sha256"]:
        raise ValueError(f"Unbound unit {path}")
    return unpack(path)


def metrics(root):
    attempts=[read_json(f) for f in (root/"run-resources").glob("*.json")]
    resources=read_json(root/"resources.json")
    return dict(active_seconds=sum(a["wall_seconds"] for a in attempts),
                rss_bytes=max(a["sampled_process_tree_peak_rss_bytes"] for a in attempts),
                disk_bytes=max(a["maximum_output_disk_bytes"] for a in attempts),
                stage_worker_seconds={k:v["worker_wall_seconds"] for k,v in resources["stages"].items()},
                local_wall_seconds=(read_json(root/"local-runtime.json")["wall_seconds"]
                                    if (root/"local-runtime.json").exists() else None),
                seed_operations=resources["stages"]["seed"].get("atlas_work",{}),
                join_operations=resources["stages"]["join"].get("atlas_work",{}))


def compare(left, right):
    base,new=report_at(left),report_at(right)
    if any(base[k]!=new[k] for k in ("sample","input_sha256","counts","geometry","calibration_sha256")):
        raise ValueError("Different scientific input")
    pair_by_key=lambda r:{tuple(p["seeds"]):p for p in r["pairs"]}
    a,b=pair_by_key(base),pair_by_key(new)
    if len(a)!=len(base["pairs"]) or len(b)!=len(new["pairs"]):
        raise ValueError("A paired window appears more than once")
    old_settings,new_settings=(dict(r["settings"]) for r in (base,new))
    for settings in (old_settings,new_settings):
        settings.pop("atlas_mode",None)
        settings.pop("origin_model",None)
    if old_settings!=new_settings:
        raise ValueError("Different local solving or enrollment settings")
    changes={}
    windows=sorted(set(base["windows"])&set(new["windows"]))
    first_work,second_work=Counter(),Counter()
    work_changes=0
    for seed in windows:
        t,u=(load_unit(root,rep["windows"][seed]) for root,rep in [(left,base),(right,new)])
        w,z=[r["task"].pop("work",{}) for r in (t,u)]
        work_changes+=int(w!=z)
        for counter,data in [(first_work,w),(second_work,z)]:
            counter.update({k:v for k,v in data.items() if type(v) is int})
        if t!=u:
            changes[seed]=dict(baseline=t["task"]["status"],current=u["task"]["status"],
                               fields=[k for k in sorted(t["task"].keys()|u["task"].keys())
                                       if t["task"].get(k)!=u["task"].get(k)])
    changed_pairs=[]; annotated=0;origin_diffs=[];origin_compared=0
    keys=sorted(a.keys()&b.keys())
    for key in keys:
        x,y=load_unit(left,a[key]),load_unit(right,b[key])
        previous=x.pop("origin_evidence",None)
        current=y.pop("origin_evidence",None)
        annotated+=int(current is not None)
        if previous is not None:
            origin_compared+=1
            if previous!=current:origin_diffs.append(key)
        if x!=y:changed_pairs.append(key)
    projected="projection" in base and "projection" in new
    return dict(compared_projections=projected,projection_equal=(base["projection"]==new["projection"] if projected else None),
             baseline_scientific_sha256=base["scientific_sha256"],current_scientific_sha256=new["scientific_sha256"],
             enrollment_equal=base["enrollment"]==new["enrollment"] and base["nomination_ledger"]==new["nomination_ledger"],
             missing_windows=sorted(base["windows"].keys()-new["windows"].keys()),
             extra_windows=sorted(new["windows"].keys()-base["windows"].keys()),
             compared_windows=len(windows),changes_to_window_evidence=changes,windows_with_changed_work=work_changes,
             baseline_work=dict(first_work),current_work=dict(second_work),
             missing_pairs=sorted(a.keys()-b.keys()),extra_pairs=sorted(b.keys()-a.keys()),
             compared_pairs=len(keys),changed_legacy_pair_records=changed_pairs,annotated_pairs=annotated,
             comparable_origin_annotations=origin_compared,changed_origin_annotations=origin_diffs,
             supported_ids=[base["supported_physical_ids"],new["supported_physical_ids"]],
             baseline_run=metrics(left),current_run=metrics(right))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("baseline",type=Path);p.add_argument("current",type=Path);p.add_argument("output",type=Path)
    args=p.parse_args()
    write_json(args.output,compare(args.baseline,args.current))
