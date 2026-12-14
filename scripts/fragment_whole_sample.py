"""Run auditable fragment-defined inference for a batch of complete paired PE150 libraries.

Use python -m scripts.fragment_whole_sample MANIFEST OUTPUT --cutadapt EXECUTABLE.
The manifest contains a samples array with id, r1, r2, minimum_insert and maximum_insert.
Paths in the manifest are relative to the manifest file. An optional index_dir names a
persisted whole-sample index. Relative seed positions and insert bounds are in bp.
"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from contextlib import redirect_stdout
import json
import gzip
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile
from time import monotonic

from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_whole_runstate import (
    BatchLimit, RunInterrupted, SampleBudget, check_run_budget, checkpoint, digest, encoded, execute, fingerprint, locked, pack, read_json,
    scientific, source_receipt, unpack, write_json,
)

GIB = 1024 ** 3
SCHEMA = 1
SAMPLE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,95}\Z")
DEFAULTS = {"ordinary": 96, "morphology": 96, "morphology_probes": 192,
            "morphology_rows": 10000, "physical_rows": 1000000, "sequence_groups": 1024,
            "window_seconds": 90, "task_seconds": 300, "worker_mib": 4608}


def samples_from(path):
    rows = read_json(path)["samples"]
    if not isinstance(rows, list) or not rows:
        raise ValueError("Expected a nonempty samples array")
    seen = set()
    for row in rows:
        sample = row["id"]
        if not isinstance(sample, str) or not SAMPLE_ID.fullmatch(sample) or sample in seen:
            raise ValueError(f"Invalid or duplicate sample ID {sample!r}")
        seen.add(sample)
        low, high = row["minimum_insert"], row["maximum_insert"]
        if type(low) is not int or type(high) is not int or not 150 <= low <= high:
            raise ValueError(f"Invalid calibrated insert interval for {sample}")
        unknown = row.keys() - {"id","r1","r2","minimum_insert","maximum_insert","index_dir","calibration_source"}
        if unknown:
            raise ValueError(f"Unknown manifest fields: {sorted(unknown)}")
        paths = {k:str((path.parent / row[k]).resolve()) for k in ("r1","r2","index_dir","calibration_source") if k in row}
        if Path(paths["r1"]).samefile(paths["r2"]):
            raise ValueError("R1 and R2 refer to the same file")
        yield row | paths


def geometry(sample):
    return GrowthConfig(overlap=38, minimum_insert=sample["minimum_insert"],
                        maximum_insert=sample["maximum_insert"], minimum_start=-350,
                        maximum_start=400, maximum_hops=12, budget=300000, factor_registered_proofs=True)


def enroll(index, config, settings, staging):
    from scripts.fragment_whole_inference import NominationPlan, iter_seed_tasks
    plan = NominationPlan(max_morphology_groups=settings["morphology_probes"],
                          max_morphology_rows=settings["morphology_rows"])
    # Only the retained winners need memory. Evicted structures can re-enter when a better
    # member is encountered. The complete enrollment stays independently reconstructible.
    best = {kind:{} for kind in ("ordinary","morphology")}
    worst = {}
    counts, eligible, statuses, shapes = 0, 0, Counter(), Counter()
    physical_members = eligible_members = 0
    ledger = staging / "nominations.jsonl.gz"
    with ledger.open("wb") as raw, gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0,compresslevel=1) as out:
        for row in iter_seed_tasks(index, config, plan):
            counts += 1
            physical_members += row["physical_members"]
            eligible_members += row["eligible_members"]
            statuses[row["status"]] += 1
            shapes[row["morphology_status"]] += 1
            out.write(encoded(row) + b"\n")
            if row["status"] != "eligible":
                continue
            eligible += 1
            for kind in row["strata"]:
                if kind not in best or not settings[kind]:
                    continue
                rank = (row[f"{kind}_rank"], row["seed"])
                key = encoded(row["structure_key"])
                bucket = best[kind]
                if key not in bucket and kind in worst and rank >= bucket[worst[kind]][0]:
                    continue
                if key not in bucket or rank < bucket[key][0]:
                    bucket[key] = (rank, row["seed"])
                    if len(bucket) > settings[kind]:
                        del bucket[worst[kind]]
                    if len(bucket) == settings[kind]:
                        worst[kind] = max(bucket, key=lambda k: bucket[k][0])
    selected = {}
    for kind, bucket in best.items():
        for _, name in sorted(bucket.values()):
            selected.setdefault(name, []).append(kind)
    return dict(groups_enumerated=counts, physical_members=physical_members,eligible_members=eligible_members, eligible_groups=eligible, nomination_status=dict(statuses),
                morphology_status=dict(shapes), scheduled=selected, scheduled_seeds=len(selected),
                selected_structures={k:len(b) for k,b in best.items()},
                membership_ledger=ledger.name)


def worker(request_path, staging, *, atlas=None, origin_cache=None):
    from scripts.fragment_whole_index import WholeIndex, build_index, validate_index
    req = read_json(request_path)
    stage, sample = req["stage"], req["sample"]
    dest = Path(req["index_dir"])
    if stage == "index":
        if (dest / "manifest.json").exists():
            result = validate_index(dest, r1=Path(sample["r1"]), r2=Path(sample["r2"]), cutadapt=req["cutadapt"])
        else:
            build_index(Path(sample["r1"]), Path(sample["r2"]), dest, cutadapt=req["cutadapt"])
            result = validate_index(dest, r1=Path(sample["r1"]), r2=Path(sample["r2"]), cutadapt=req["cutadapt"])
    else:
        from scripts.fragment_whole_inference import InferenceLimits, infer_pair, infer_seed, suggest_neighbors
        index = atlas if atlas is not None else WholeIndex(dest)
        before = atlas.snapshot() if atlas is not None else None
        cfg, settings = geometry(sample), req["settings"]
        if stage == "project":
            from scripts.fragment_atlas_projection import build_projection
            result = build_projection(index, staging)
        elif stage == "nominate":
            if "projection_dir" in req:
                from scripts.fragment_atlas_projection import ProjectedIndex
                index = ProjectedIndex(index,Path(req["projection_dir"]))
            result = enroll(index,cfg,settings,staging)
        elif stage == "seed":
            limits = InferenceLimits(max_physical_rows=settings["physical_rows"],
                                     max_sequence_groups=settings["sequence_groups"],
                                     frontier_rounds=4,window_seconds=settings["window_seconds"])
            task = infer_seed(index,req["seed"],cfg,limits)
            timings = task.pop("timings", {})
            write_json(staging/"stage-times.json",timings)
            result = {"task":task,"neighbors":suggest_neighbors(index,task,cfg)}
        else:
            a,b = (unpack(Path(p) / "science.json.gz")["task"] for p in req["dependencies"])
            result = infer_pair(index,a,b,cfg)
            if atlas is not None:
                from scripts.fragment_atlas_origin import annotate_origin
                from scripts.fragment_atlas_origin_options import with_source_phase_options
                begin = monotonic()
                if settings.get("origin_model") == "closure":
                    from scripts.fragment_atlas_origin_closure import annotate_origin_closure as annotate
                elif settings.get("origin_model") == "relay":
                    from scripts.fragment_atlas_origin_relay import annotate_origin_relay as annotate
                else:
                    annotate = annotate_origin
                annotation = annotate(index,a,b,result,cfg,cache=origin_cache)
                result["origin_evidence"] = with_source_phase_options(result,annotation)
                write_json(staging/"stage-times.json",{"origin_seconds":monotonic()-begin})
        if atlas is not None:
            write_json(staging/"atlas-work.json",atlas.delta(before))
    pack(staging / "science.json.gz", scientific(result) if stage != "index" else result)


def serve_resident(index_dir, mode, origin_model="direct"):
    from scripts.fragment_atlas_origin import OriginCache
    from scripts.fragment_shared_atlas import SharedAtlas
    from scripts.fragment_whole_index import WholeIndex
    with WholeIndex(index_dir) as index:
        atlas = SharedAtlas(index,enabled=mode!="resident-control",shape_pruning=mode=="shape-search")
        if origin_model == "closure":
            from scripts.fragment_atlas_origin_closure import ClosureCache
            origin_cache = ClosureCache(atlas)
        elif origin_model == "relay":
            from scripts.fragment_atlas_origin_relay import RelayCache
            origin_cache = RelayCache(atlas)
        else:
            origin_cache = OriginCache(atlas)
        for line in sys.stdin.buffer:
            msg = json.loads(line)
            with redirect_stdout(sys.stderr), atlas.activate():
                worker(Path(msg["request"]),Path(msg["output"]),atlas=atlas,origin_cache=origin_cache)
            sys.stdout.buffer.write(encoded(msg)+b"\n")
            sys.stdout.buffer.flush()


def run_task(root, base, stage, key, payload, *, recheck_index=False,resident=None):
    """Atomically publish biological data together with their integrity binding."""
    check_run_budget()
    path = root / stage / key
    path.parent.mkdir(parents=True, exist_ok=True)
    request = base | payload | {"stage":stage}
    ident = fingerprint(request)
    cached = checkpoint(path, ident)
    if cached and not recheck_index:
        return path, cached
    attempts = root / "attempts" / stage / key
    attempts.mkdir(parents=True, exist_ok=True)
    request_path = attempts / "request.json"
    write_json(request_path,request)
    settings = base["settings"]
    seconds = settings["task_seconds"] if stage in ("seed","join") else 43200
    memory = settings["worker_mib"] * 1024**2 if stage in ("seed","join") else 12*GIB
    if resident is not None:
        attempt,metrics = resident.execute(attempts,request_path,seconds,memory)
    else:
        attempt, metrics = execute(attempts,[sys.executable,"-m","scripts.fragment_whole_sample","_worker",str(request_path)],
                               seconds,memory)
    output = attempt / "science.json.gz"
    if metrics["limit"]:
        if stage not in ("seed","join"):
            raise RuntimeError(f"{stage} stopped at {metrics['limit']}; see {attempt}")
        unresolved = (dict(task={"seed":payload["seed"],"window":None,"reason":metrics["limit"],"molecules":[],"work":{},"status":"operational_unfinished"},neighbors=[])
                      if stage=="seed" else dict(seeds=payload["seeds"], status="operational_unfinished",
                                                 reason=metrics["limit"], frames=[],allocations=[]))
        pack(output,unresolved)
    if cached:
        if digest(output) != cached["artifacts"]["science.json.gz"]:
            raise ValueError("Index manifest changed after it was used to make checkpoints")
        output.unlink()
        return path,cached
    with tempfile.TemporaryDirectory(dir=path.parent,prefix=".commit-") as tmp:
        bundle=Path(tmp)/"result";bundle.mkdir()
        names = ["science.json.gz"]
        if stage == "nominate":
            names.append("nominations.jsonl.gz")
        elif stage == "project":
            names.extend(["ports.u16","planes.u32","landmarks.u16","tile-offsets.u32","tile-members.u32"])
        for name in names:
            os.replace(attempt/name,bundle/name)
        artifacts = {p.name:digest(p) for p in bundle.iterdir()}
        if (attempt/"stage-times.json").is_file():
            metrics["stages"] = read_json(attempt/"stage-times.json")
        if (attempt/"atlas-work.json").exists():
            metrics["atlas"] = read_json(attempt/"atlas-work.json")
        receipt = dict(identity=ident,artifacts=artifacts,execution=metrics,
                       attempt=str(attempt.relative_to(root)))
        write_json(bundle/"receipt.json",receipt)
        os.rename(bundle,path)
    return path,receipt


def artifact_key(value):
    return fingerprint(value)


def result_row(path, root):
    receipt=read_json(path/"receipt.json")
    return {"artifact":str(path.relative_to(root)/"science.json.gz"),
            "sha256":receipt["artifacts"]["science.json.gz"]}


def resource_summary(root):
    totals={}
    categories = ["index","nominate","seed","join"]
    if (root/"project").is_dir():
        categories.append("project")
    for category in categories:
        times = [read_json(p)["execution"] for p in (root/category).glob("*/receipt.json")]
        stage_times=Counter()
        for entry in times:
            stage_times.update(entry.get("stages",{}))
        atlas_work = Counter()
        for entry in times:
            atlas_work.update(entry.get("atlas",{}).get("counters",{}))
        totals[category] = dict(atlas_work=dict(atlas_work),tasks=len(times),scientific_stage_seconds=dict(stage_times),worker_wall_seconds=sum(t["wall_seconds"] for t in times),
                                maximum_sampled_worker_tree_bytes=max((t["sampled_tree_peak_bytes"] for t in times),default=0),
                                limits=dict(Counter(t["limit"] for t in times if t["limit"])))
    return totals


def write_text_atomic(path, text):
    with tempfile.NamedTemporaryFile(mode="w",encoding="utf-8",dir=path.parent,delete=False) as stream:
        try:
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
            os.replace(stream.name,path)
        finally:
            Path(stream.name).unlink(missing_ok=True)


def finish_report(root, sample, index_report, enrollment, seed_paths, neighbor_map, join_paths, binding, *, projection=None):
    from scripts.fragment_whole_inference import merge_memberships
    started = monotonic()
    windows, pairs = {}, []
    window_counts, pair_counts = Counter(), Counter()
    origin_counts, phase_counts, remaining = Counter(), Counter(), Counter()
    membership = []
    supported_across_windows = 0
    for name, path in sorted(seed_paths.items()):
        task = unpack(path/"science.json.gz")["task"]
        window = task.get("window") or {}
        status = task["status"]
        window_counts[status] += 1
        local_members = merge_memberships(task.get("role_memberships", {}).values())
        local_count = sum(a["physical_count"] for a in local_members)
        if local_count != task.get("physical_counts", {}).get("supported", 0):
            raise ValueError(f"Physical evidence denominator differs for {name}")
        supported_across_windows += local_count
        membership.extend(local_members)
        windows[name] = result_row(path,root) | dict(status=status,
            primary_roles=enrollment["scheduled"].get(name,[]),reason=task.get("reason",window.get("resource_stage")),
            minimum_paths=window.get("minimum_paths"), supported_physical_ids=local_count,
            branch_sites=window.get("branch_sites_independent_starts",[]))
    for names,path in sorted(join_paths.items()):
        record=unpack(path/"science.json.gz")
        status=record["status"]
        pair_counts[status]+=1
        if projection is not None and "origin_evidence" in record:
            evidence = record["origin_evidence"]["summary"]
            origin_counts.update(evidence["owner_decisions"])
            remaining.update(evidence["source_phase_remaining"])
            phase_counts.update({k:evidence[k] for k in ("phase_records","phases_with_usable_bridges")})
        pairs.append(result_row(path,root) | dict(seeds=list(names),status=status,
                     nominations=neighbor_map[names],frames=record.get("frames",[]),
                     conditional_frames=record.get("conditional_frames",[])))
    plan = read_json(root/"nominate"/"all"/"receipt.json")
    unique_supported = sum(a["physical_count"] for a in merge_memberships(membership))
    stable = dict(schema=SCHEMA,sample=sample["id"],input_sha256=[x["sha256"] for x in index_report["inputs"]],
                  counts=index_report["counts"],geometry=asdict(geometry(sample)),
                  implementation=binding["implementation"],settings=binding["settings"],
                  calibration_sha256=binding["calibration_sha256"],enrollment=enrollment,
                  nomination_ledger=dict(path="nominate/all/nominations.jsonl.gz",
                                     sha256=plan["artifacts"]["nominations.jsonl.gz"]),
                  supported_physical_ids=unique_supported, supported_summed_over_windows=supported_across_windows,
                  window_status=dict(window_counts),pair_status=dict(pair_counts),windows=windows,pairs=pairs)
    if projection is not None:
        stable.update(projection=projection, origin=dict(owner_role_decisions=dict(origin_counts),
                      source_phase_remaining=dict(remaining), **dict(phase_counts), scope="per allocation; observed track compatibility and conditional phase only; genomic source and strain assignment unresolved"))
    report = stable | {"scientific_sha256":fingerprint(stable)}
    name = root/"report.json"
    if name.exists() and encoded(read_json(name)) != encoded(report):
        raise ValueError("Existing final report differs from verified checkpoints")
    check_run_budget()
    write_json(name, report)
    resources=resource_summary(root)
    c=index_report["counts"]
    lines=[f"# {sample['id']} · PE150 整样本运行报告","",
           f"整份输入 {c['input_pairs']:,} 对，{c['analysis_ready']:,} 对进入全局证据索引。",
           f"枚举 {enrollment['groups_enumerated']:,} 个组，{enrollment['eligible_groups']:,} 个可提名。"
           f"本轮选取 {enrollment['scheduled_seeds']} 枚主 seed，含对侧提名共求解 {len(windows)} 枚，检验 {len(pairs)} 对窗口。","",
           f"各窗口合计支持 {supported_across_windows:,} 次物理分子观测，跨窗口按原始身份去重后为 {unique_supported:,} 个分子。","",
           "| 结果 | 个数 |","| --- | ---: |"]
    lines.extend(f"| 窗口 · {key} | {count} |" for key,count in sorted(window_counts.items()))
    lines.extend(f"| 联结 · {key} | {count} |" for key,count in sorted(pair_counts.items()))
    lines.extend(["","完整提名清单保存每个序列组的可执行性、结构和优先次序。"
                  "未执行的合格组可以用提名清单和已选 seed 表逐项核对；其路径状态为未检验。","",
                  "在机器可读报告的 windows 与 pairs 中，artifact 指向每项的压缩 JSON，包含实际计算的局部解释、"
                  "条件坐标、分子或可回查的等价组及工作计数。跨窗口统计同一物理分子须按原始 ID 合并。","",
                  "[科学结果](report.json) · [提名清单](nominate/all/nominations.jsonl.gz) · [运行资源](resources.json)"])
    if projection is not None:
        lines.extend(["",f"两种有向投影覆盖 {projection['groups']:,} 个序列组。"
            "每个组在两个视图中保留双端身份和连接，共用的像素用于安排邻近窗口的核验。", "",
            "每个联结的 origin_evidence 单列与局部轨迹相容的分子、实测竞争延展，以及证据或资源不足的分子。"
            "phase_bridge_set 保留候选桥与物理身份。相位选项以桥确实来自该局部为条件，来源和菌株归属仍可能有等价解释。"])
    write_text_atomic(root/"report.md","\n".join(lines)+"\n")
    write_json(root/"resources.json",{"index_stages":index_report.get("stages",{}),"stages":resources,
                                      "report_wall_seconds":monotonic()-started})
    return {"sample":sample["id"],"science":report["scientific_sha256"],
            "report_sha256":digest(name),"report":str(name)}


def run_sample(sample, output, args, settings, runtime):
    root = output/sample["id"]
    dest = Path(sample.get("index_dir",root/"index_store")).resolve()
    if not sample.get("index_dir") and not dest.exists():
        dest.parent.mkdir(parents=True,exist_ok=True)
    with locked(root), SampleBudget(root,dest,args.run_hours*3600,250*GIB,12*GIB):
        raw=[digest(Path(sample[k])) for k in ("r1","r2")]
        calibration=digest(Path(sample["calibration_source"])) if "calibration_source" in sample else None
        binding=dict(schema=SCHEMA,implementation=fingerprint(runtime),settings=settings,
                     raw=raw,calibration_sha256=calibration,sample=sample)
        receipt=root/"run.json"
        if receipt.exists() and read_json(receipt)["binding"]!=binding:
            raise ValueError(f"Input, calibration, configuration, or implementation changed; use a new output: {root}")
        if not receipt.exists():
            write_json(receipt,dict(binding=binding,runtime=runtime))
        base=dict(sample=sample,index_dir=str(dest),settings=settings,cutadapt=args.cutadapt,
                  run_identity=fingerprint(binding))
        ip,_=run_task(root,base,"index","all",{},recheck_index=True)
        idx=unpack(ip/"science.json.gz")
        if [item["sha256"] for item in idx["inputs"]] != raw:
            raise ValueError("Index belongs to different input mates")
        counts=idx["counts"]
        if sum(counts.get(k,0) for k in ("unsupported_length","short_pairs","uncallable_after_hash_filter","calibration_hash","analysis_ready"))!=counts["input_pairs"]:
            raise ValueError("Whole-sample raw pair denominator does not balance")
        nomination_input = {}
        if "atlas_mode" in settings:
            pp,_ = run_task(root,base,"project","all",{})
            nomination_input = dict(projection_dir=str(pp),projection_sha256=result_row(pp,root)["sha256"])
        np,_=run_task(root,base,"nominate","all",nomination_input)
        plan=unpack(np/"science.json.gz")
        if plan["groups_enumerated"]!=counts["sequence_groups"] or plan["physical_members"]!=counts["analysis_ready"]:
            raise ValueError("The enrollment did not account for all indexed groups and molecules")
        print(f"{sample['id']}: {counts['input_pairs']} raw pairs, {counts['analysis_ready']} indexed, "
              f"{plan['scheduled_seeds']} primary seeds",flush=True)
        if "" in plan["scheduled"]:
            raise ValueError("Empty seed identifier")
        if "atlas_mode" in settings:
            from scripts.fragment_atlas_schedule import solve_shared
            return solve_shared(root,dest,base,sample,idx,plan,pp,binding,args)
        seed_paths={}
        def infer(name):
            path,_=run_task(root,base,"seed",artifact_key(name),{"seed":name})
            return name,path
        stop_remaining=args.stop_after_new_seeds
        def ensure(names):
            nonlocal stop_remaining
            names=sorted(set(names)-seed_paths.keys())
            if not names:
                return
            check_run_budget()
            stopping=False
            if stop_remaining is not None:
                scheduled=[]
                for name in names:
                    exists=(root/"seed"/artifact_key(name)).exists()
                    if not exists and not stop_remaining:
                        stopping=True
                        break
                    scheduled.append(name)
                    stop_remaining-=int(not exists)
                names=scheduled
            with ThreadPoolExecutor(args.workers) as pool:
                for name,path in pool.map(infer,names):
                    seed_paths[name]=path
            if stopping:
                raise RunInterrupted("requested_checkpoint")
        ensure(plan["scheduled"])
        pairs={}
        secondary=set()
        for name in sorted(plan["scheduled"]):
            data=unpack(seed_paths[name]/"science.json.gz")
            for item in data["neighbors"]:
                partner=item["seed"]
                if partner==name:
                    raise ValueError("Seed nominated itself")
                key=tuple(sorted((name,partner)))
                pairs.setdefault(key,[]).append(item | {"source_seed":name})
                secondary.add(partner)
        ensure(secondary)
        def joint(key):
            paths=[seed_paths[n] for n in key]
            payload=dict(seeds=list(key),dependencies=list(map(str,paths)),
                         dependency_sha256=[result_row(p,root)["sha256"] for p in paths])
            path,_=run_task(root,base,"join",artifact_key(key),payload)
            return key,path
        check_run_budget()
        with ThreadPoolExecutor(args.workers) as pool:
            join_paths=dict(pool.map(joint,sorted(pairs)))
        return finish_report(root,sample,idx,plan,seed_paths,pairs,join_paths,binding)


def main(argv=None):
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("manifest",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--cutadapt",required=True)
    parser.add_argument("--atlas-mode",choices=("shared","shape-search","resident-control"),
                        help="Use whole-library directional projections and persistent local workers")
    parser.add_argument("--origin-model", choices=("direct","relay","closure"),
                        help="Check fragment sources with direct flanks, paired relays, or seed-rooted evidence closure")
    parser.add_argument("--workers",type=int,choices=(1,2),default=2)
    parser.add_argument("--run-hours",type=float,default=12)
    parser.add_argument("--stop-after-new-seeds",type=int,help="Checkpoint a partial run after this many new seed solves")
    for k,v in DEFAULTS.items():
        parser.add_argument("--"+k.replace("_","-"),type=int,default=v)
    args=parser.parse_args(argv)
    settings={k:getattr(args,k) for k in DEFAULTS}
    if any(v<0 for v in settings.values()) or any(settings[k]<1 for k in
            ("physical_rows","sequence_groups","window_seconds","task_seconds","worker_mib")):
        parser.error("Resource bounds must be positive and enrollment limits nonnegative")
    if args.run_hours<=0 or (args.stop_after_new_seeds is not None and args.stop_after_new_seeds<0):
        parser.error("Invalid run duration or stop checkpoint")
    if args.atlas_mode:
        settings["atlas_mode"] = args.atlas_mode
        settings["origin_model"] = args.origin_model or "closure"
    elif args.origin_model:
        parser.error("--origin-model requires --atlas-mode")
    executable=shutil.which(args.cutadapt)
    if not executable:
        parser.error("Cannot locate cutadapt")
    args.cutadapt=str(Path(executable).resolve())
    output=args.output.resolve()
    manifest=args.manifest.resolve()
    samples=list(samples_from(manifest))
    runtime=source_receipt() | {"cutadapt_sha256":digest(Path(args.cutadapt))}
    completed=[]
    with locked(output):
        for s in samples:
            try:
                completed.append(run_sample(s,output,args,settings,runtime))
            except (RunInterrupted,BatchLimit) as exc:
                write_json(output/"batch-state.json",dict(status="interrupted",reason=str(exc),sample=s["id"],complete=completed))
                return 75
            except Exception as exc:
                write_json(output/"batch-state.json",dict(status="failed",sample=s["id"],reason=str(exc),complete=completed))
                raise
        write_json(output/"batch-state.json",dict(status="complete",complete=completed))
    return 0


if __name__=="__main__":
    if sys.argv[1:2]==["_resident"]:
        serve_resident(Path(sys.argv[2]),*sys.argv[3:])
    elif sys.argv[1:2]==["_worker"]:
        worker(Path(sys.argv[2]),Path(sys.argv[3]))
    else:
        raise SystemExit(main())
