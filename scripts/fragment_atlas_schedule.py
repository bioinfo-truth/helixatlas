"""Schedule nearby seed windows without changing their eligible evidence or biological boundaries."""
from collections import defaultdict
from itertools import zip_longest
from time import monotonic

from scripts.fragment_atlas_projection import Navigation
from scripts.fragment_atlas_workers import Lanes
from scripts.fragment_whole_index import WholeIndex
from scripts.fragment_whole_runstate import RunInterrupted, digest, pack, unpack, write_json
from scripts.fragment_whole_sample import artifact_key, finish_report, result_row, run_task


def solve_shared(root, dest, base, sample, idx, plan, projection_path, binding, args):
    started = monotonic()
    with WholeIndex(dest) as index:
        nav = Navigation(index,projection_path)
        return _schedule(nav,root,dest,base,sample,idx,plan,projection_path,binding,args,started)


def _schedule(nav,root,dest,base,sample,idx,plan,projection_path,binding,args,started):
    nworkers = args.workers
    order, links = nav.order(plan["scheduled"])
    step = max(1,(len(order)+nworkers-1)//nworkers)
    sections = [order[i*step:(i+1)*step] for i in range(nworkers)]
    seeds, joined = {}, {}
    nominations = defaultdict(list)
    stop_remaining = args.stop_after_new_seeds
    def seed(name, resident):
        path,_ = run_task(root,base,"seed",artifact_key(name),{"seed":name},resident=resident)
        return name,path
    def joint(key, resident):
        deps=[seeds[n] for n in key]
        payload=dict(seeds=list(key),dependencies=list(map(str,deps)),
                     dependency_sha256=[result_row(p,root)["sha256"] for p in deps])
        path,_ = run_task(root,base,"join",artifact_key(key),payload,resident=resident)
        return key,path
    with Lanes(dest,root,nworkers,base["settings"]["atlas_mode"],base["settings"]["origin_model"]) as lanes:
        def ensure(jobs):
            nonlocal stop_remaining
            pending = {}
            interrupted = False
            for lane,name in jobs:
                if name in seeds or name in pending:
                    continue
                if stop_remaining is not None and not (root/"seed"/artifact_key(name)).exists():
                    if stop_remaining==0:
                        interrupted = True
                        break
                    stop_remaining-=1
                pending[name]=lane
            seeds.update(lanes.dispatch([(lane,n) for n,lane in pending.items()],seed))
            if interrupted:
                raise RunInterrupted("requested_checkpoint")
        for wave in zip_longest(*sections):
            primaries = [(lane,name) for lane,name in enumerate(wave) if name is not None]
            ensure(primaries)
            neighbors, new_pairs = [], {}
            for lane,name in primaries:
                record=unpack(seeds[name]/"science.json.gz")
                for item in record["neighbors"]:
                    partner=item["seed"]
                    if partner==name:
                        raise ValueError("Seed nominated itself")
                    key=tuple(sorted((name,partner)))
                    nominations[key].append(item|{"source_seed":name})
                    neighbors.append((lane,partner))
                    if key not in joined:
                        new_pairs.setdefault(key,lane)
            for _,name in neighbors:
                nav.context(name)
            ensure(neighbors)
            joined.update(lanes.dispatch([(lane,k) for k,lane in new_pairs.items()],joint))
    for items in nominations.values():
        items.sort(key=lambda a:a["source_seed"])
    projection = unpack(projection_path/"science.json.gz")
    projection["artifact"] = str(projection_path.relative_to(root))
    # Numeric keys must serialize canonically in both newly written and reopened reports.
    context = dict(scope="projected alternatives; source and position need raw evidence",
                   windows=nav.windows,tiles={str(k):v for k,v in nav.shapes.items()})
    context_path=root/"projected-contexts.json.gz"
    temporary=root/".projected-contexts.tmp"
    pack(temporary,context)
    if context_path.exists() and digest(context_path)!=digest(temporary):
        raise ValueError("Prior projected contexts differ; refusing to replace them")
    temporary.replace(context_path)
    projection.update(contexts=context_path.name,contexts_sha256=digest(context_path),requested_tiles=len(nav.shapes),
                      windows_with_context=len(nav.windows),tiles_with_projected_branches=sum(
                          t["projected_branch_inputs"]>0 for t in nav.shapes.values()))
    write_json(root/"navigation.json",dict(primary_order=order,adjacent_with_a_shared_pixel=links,
                section_sizes=[len(s) for s in sections],stage="scheduling_only"))
    result = finish_report(root,sample,idx,plan,seeds,nominations,joined,binding,projection=projection)
    write_json(root/"local-runtime.json",dict(wall_seconds=monotonic()-started,
               windows=len(seeds),joins=len(joined),workers=nworkers,mode=base["settings"]["atlas_mode"]))
    return result
