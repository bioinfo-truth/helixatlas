"""Independent reference scoring of sealed whole-library predictions and prior loci."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import groupby
import gzip
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from scripts.fragment_stage4_join import scenarios
from scripts.fragment_stage4_opportunity import calls_from_sam
from scripts.fragment_stage4_score import evaluate, reference_pose
from scripts.fragment_whole_index import WholeIndex
from scripts.fragment_whole_inference import iter_physical_ids
from scripts.fragment_whole_runstate import digest, fingerprint, read_json, unpack, write_json

COMP = str.maketrans("ACGT", "TGCA")
NEAR = 1100


def sealed_report(root):
    """Check a completed batch receipt, scientific content and every bound task before grading."""
    batch = read_json(root.parent/"batch-state.json")
    if batch.get("status") != "complete":
        raise ValueError("A completed, sealed batch is required before reference scoring")
    path = root/"report.json"
    report = read_json(path)
    binding = [r for r in batch["complete"] if r["sample"] == report["sample"]]
    if (len(binding) != 1 or binding[0]["report_sha256"] != digest(path)
            or binding[0]["science"] != report["scientific_sha256"]
            or fingerprint({k:v for k,v in report.items() if k != "scientific_sha256"}) != binding[0]["science"]):
        raise ValueError("Sealed batch and scientific report disagree")
    ledger = report["nomination_ledger"]
    if digest(root/ledger["path"]) != ledger["sha256"]:
        raise ValueError("Changed nomination ledger")

    def task(entry):
        file = (root/entry["artifact"]).resolve()
        if not file.is_relative_to(root.resolve()) or digest(file) != entry["sha256"]:
            raise ValueError(f"Unbound or changed task file: {file}")
        if read_json(file.parent/"receipt.json")["artifacts"][file.name] != entry["sha256"]:
            raise ValueError(f"Task receipt disagrees at {file}")
        return unpack(file)
    windows = {n:task(r)["task"] for n,r in report["windows"].items()}
    pairs = [(row,task(row)) for row in report["pairs"]]
    if any(w["seed"] != n or w["status"] != report["windows"][n]["status"] for n,w in windows.items()):
        raise ValueError("Sealed seed task and report disagree")
    if any(r.get("seeds",meta["seeds"]) != meta["seeds"] or r["status"] != meta["status"] for meta,r in pairs):
        raise ValueError("Sealed join task and report disagree")
    return report, windows, pairs, binding[0]


def strict_pair(entries):
    """The same primary, proper PE150, MAPQ30, unclipped 150M and 150–900 bp filter as Stage 4."""
    rows = [r for r in entries if not int(r[1]) & 0x900]
    if len(rows) != 2:
        return None, ["not_two_primary_records"]
    reasons = []
    if not all(int(r[1]) & 2 for r in rows): reasons.append("not_proper_pair")
    if any(int(r[1]) & 4 for r in rows): reasons.append("unmapped_mate")
    if min(int(r[4]) for r in rows) < 30: reasons.append("mapq_below_30")
    if rows[0][2] != rows[1][2]: reasons.append("mates_on_different_contigs")
    if any(r[5] != "150M" for r in rows): reasons.append("not_two_full_150M")
    length = abs(int(rows[0][8]))
    if not 150 <= length <= 900: reasons.append("insert_outside_150_900")
    if reasons: return None, reasons
    first, second = sorted(rows, key=lambda r:not bool(int(r[1]) & 0x40))
    return (first, second, length), []


def map_physical(index, names, reference, exe, work):
    paths = [work/f"queries-{i}.fastq" for i in (1,2)]
    reasons = {}
    with paths[0].open("w") as one, paths[1].open("w") as two:
        ordered=[]
        for name in names:
            try:
                info=index.disposition(name)
                if info["index"] is None:raise KeyError(name)
            except KeyError:
                reasons[name]=["absent_from_admitted_physical_index"]
            else:
                ordered.append((info["ordinal"],name))
        # The Stage 4 input used archive order and explicit mate suffixes. Minimap2
        # hashes read names in tie handling, so retain the exact mapping identifiers.
        for _,name in sorted(ordered):
            r=index.get(name)
            if not all(len(s)==150 for s in (r.r1,r.r2,r.q1,r.q2)):
                raise ValueError(f"Expected PE150 for {name}")
            for mate,(file,seq,qual) in enumerate(((one,r.r1,r.q1),(two,r.r2,r.q2)),1):
                file.write(f"@{name}/{mate}\n{seq}\n+\n{qual}\n")
    positions = {}
    if len(reasons) < len(names):
        command = [str(exe), "-ax", "sr", "-t", "4", "--secondary=no", str(reference), *map(str,paths)]
        with (work/"mapper.log").open("w") as log, gzip.open(work/"reference.sam.gz","wt",compresslevel=1) as sam:
            with subprocess.Popen(command,stdout=subprocess.PIPE,stderr=log,text=True) as proc:
                def alignment_rows():
                    for line in proc.stdout:
                        sam.write(line)
                        if not line.startswith("@"): yield line.rstrip("\n").split("\t")
                for name,entries in groupby(alignment_rows(), key=lambda r:r[0]):
                    if name in reasons or name in positions or name not in names:
                        raise ValueError("Duplicate or unexpected independent alignment")
                    pose, why = strict_pair(entries)
                    if pose is None: reasons[name]=why
                    else: positions[name]=pose
                if proc.wait(): raise subprocess.CalledProcessError(proc.returncode,command)
    for name in names - positions.keys() - reasons.keys(): reasons[name]=["mapper_emitted_no_record"]
    return positions,reasons


def ref_anchor(position):
    a,b,length=position
    rev=bool(int(a[1])&16)
    return dict(contig=a[2], origin=int(a[3])+149*rev, reverse=rev,
                r1_left=int(a[3]),r2_left=int(b[3]),insert=length)


def absolute_phase(position, phase):
    anchor = ref_anchor(position)
    rev = anchor["reverse"]
    coords = [anchor["origin"]+(-i if rev else i) for i in phase["sites"]]
    order = sorted(range(len(coords)),key=coords.__getitem__)
    paths = sorted(sorted("".join(path[i].translate(COMP) if rev else path[i] for i in order)
                          for path in o["paths"]) for o in phase["options"] if not o["contradicted_by"])
    return anchor["contig"], [coords[i] for i in order], paths


def pose_key(p):
    return tuple(p[0]), bool(p[1])


class Physical:
    """Lift verified equivalence memberships back to their original physical IDs."""
    def __init__(self,index):
        self.index=index
        self.cache={}

    def ids(self, membership):
        key=fingerprint(membership)
        if key not in self.cache:
            self.cache[key]=tuple(iter_physical_ids(self.index,membership))
        return self.cache[key]

    def role(self, role, tasks):
        ids=set()
        for t in tasks:
            m=t.get("role_memberships",{}).get(role)
            if m is not None:ids.update(self.ids(m))
        return ids or {role}

    def expand_join(self, meta, item, tasks):
        seeds=meta["seeds"]
        out=dict(item, seeds=seeds, kind="whole_sample_auto", frames=item.get("frames",[]),
                 local_status=item.get("local_status",[tasks[n]["status"] for n in seeds]), allocations=[])
        relevant=[tasks[n] for n in seeds]
        for a in item.get("allocations",[]):
            owners={}
            for role,pose in a["owners"].items():
                for n in self.role(role,relevant):
                    if n in owners and owners[n]!=pose:raise ValueError("One physical owner received conflicting placements")
                    owners[n]=pose
            promoted=sorted({n for p in a.get("joint_crossing_proofs",[]) for n in self.role(p["id"],relevant)})
            phases=[]
            for phase in a.get("phases",[]):
                ids=sorted({n for name in phase["bridge_ids"] for n in self.role(name,relevant)})
                if "physical_bridges" in phase:
                    certified={n for membership in phase["physical_bridges"] for n in self.ids(membership)}
                    if certified!=set(ids):raise ValueError("Physical phase sources differ from their sealed roles")
                if not set(ids)<=owners.keys():raise ValueError("Phase witness lacks a bound physical placement")
                phases.append(dict(phase,bridge_ids=ids))
            out["allocations"].append(dict(a,owners=owners,phases=phases,joint_crossing_proofs=[{"id":n} for n in promoted]))
        return out


def phase_checks(item, result, positions):
    out=[]; seed=item["seeds"][0]
    for ai, allocation in enumerate(item["allocations"]):
        for pi,phase in enumerate(allocation["phases"]):
            row=dict(allocation=ai,phase=pi,sites=phase["sites"],remaining=phase["remaining"],
                     emitted_bridge_ids=phase["bridge_ids"],witnesses={})
            if seed not in positions:
                out.append(row|dict(status="seed_reference_unresolved")); continue
            contig, sites, paths=absolute_phase(positions[seed],phase)
            rawpaths={p for option in paths for p in option}
            row.update(reference_contig=contig,absolute_sites=sites,normalized_paths=paths)
            correct_frame=(item["seeds"][1] in positions and result.get("reference")==list(allocation["frame"]))
            for n in phase["bridge_ids"]:
                label="unresolved_reference"; bases=None
                if n in positions:
                    expected=reference_pose(positions[seed],positions[n])
                    if expected is None or pose_key(expected)!=pose_key(allocation["owners"][n]):
                        label="physical_placement_disagrees"
                    else:
                        calls=calls_from_sam(*positions[n][:2])
                        if not all(s in calls for s in sites):label="both_q20_bases_unavailable"
                        else:
                            bases="".join(calls[s] for s in sites)
                            label="calls_support_surviving_paths" if bases in rawpaths else "calls_contradict_surviving_paths"
                row["witnesses"][n]=dict(status=label,bases=bases)
            grades={a["status"] for a in row["witnesses"].values()}
            if not correct_frame:status="frame_wrong_or_unresolved"
            elif phase["remaining"]==0:status="no_compatible_phase"
            elif phase["remaining"]>1:status="equivalent_phases_retained"
            elif grades & {"physical_placement_disagrees","calls_contradict_surviving_paths"}:status="contradicted_physical_witness"
            elif grades=={"calls_support_surviving_paths"}:status="all_reported_bridges_reference_supported"
            elif "calls_support_surviving_paths" in grades:status="partially_reference_supported"
            else:status="no_reference_supported_bridge"
            out.append(row|dict(status=status))
    return out


def score_all(pairs,window_tasks,positions,reasons):
    windows={n:(t.get("window") or {}) for n,t in window_tasks.items()}
    scored=[]
    for meta,item in pairs:
        r=evaluate(item,windows,positions)
        seeds=item["seeds"]
        promoted=sorted({p["id"] for a in item["allocations"] for p in a.get("joint_crossing_proofs",[])})
        row=dict(r,automatic_nominations=meta["nominations"],decision=item["status"],allocation_count=len(item["allocations"]),
                 conditional_frames=item.get("conditional_frames",[]), seed_unresolved_reasons={n:reasons[n] for n in seeds if n in reasons},
                 called_insert={n:windows[n].get("seed_insert") for n in seeds},promoted_ids=promoted,
                 physical_phases=phase_checks(item,r,positions))
        if "joint_owner_score" not in row:
            row["joint_owner_score"]={n:"seed_reference_unresolved" for n in promoted}
        row["promoted_unresolved_reasons"]={n:reasons[n] for n in promoted if n in reasons}
        scored.append(row)
    return scored


def near(position, contig, sites):
    if position is None: return False
    ref=ref_anchor(position)
    return ref["contig"]==contig and min(abs(ref["origin"]-s) for s in sites)<=NEAR


def longest_common_interval(a,b):
    length=best=0;previous=None
    for i in sorted(a & b):
        length=length+1 if previous==i-1 else 1
        previous=i
        best=max(best,length)
    return best


def history_summary(prior_cases,prior_remote,report,tasks,scored,physical,positions):
    """Separate an exact old seed, neighborhood, local measured context, and a new joint result."""
    primary=set(report["enrollment"]["scheduled"])
    current_pairs={tuple(sorted(r["seeds"])):r for r in scored}
    local_names={n for n,t in tasks.items() if t["status"]=="bounded_complete" and t.get("window")}

    @lru_cache(None)
    def bases(n):
        return set(calls_from_sam(*positions[n][:2])) if n in positions else set()

    @lru_cache(None)
    def layouts(seed):
        if seed not in positions or seed not in local_names:return ()
        task=tasks[seed]
        scenarios_seen=[]
        for layout in scenarios(task["window"]):
            observed=set()
            for role,pose in layout.items():
                for n in physical.role(role,[task]):
                    if n not in positions:continue
                    truth=reference_pose(positions[seed],positions[n])
                    if truth is not None and pose_key(truth)==pose_key(pose):
                        observed.update(bases(n))
            scenarios_seen.append(frozenset(observed))
        return tuple(scenarios_seen)

    def encounters(ids, pairs):
        return dict(exact_old_primary_seed_ids=sorted(ids & primary),
                    exact_old_seed_ids_with_window=sorted(ids & tasks.keys()),
                    exact_old_seed_ids_with_complete_window=sorted(ids & local_names),
                    exact_old_pairs_nominated=[list(p) for p in sorted(pairs & current_pairs.keys())])

    groups=defaultdict(list)
    for old in prior_cases:
        key=(old["reference_contig"],*sorted(old["absolute_sites_1based"]))
        groups[key].append(old)
    histories=[]
    for (contig,x,y),old in sorted(groups.items()):
        pairs={tuple(sorted(r["seeds"])) for r in old}
        ids={n for p in pairs for n in p}
        close={n for n in tasks if near(positions.get(n),contig,(x,y))}
        # A single feasible local layout must contain high-quality measured bases at both old sites.
        complete=[n for n in sorted(close & local_names) if any({x,y}<=l for l in layouts(n))]
        previous={tuple(tuple(h) for h in r["normalized_restored_haplotypes"]) for r in old}
        at_sites=[]
        all_layouts_concordant=[]
        for r in scored:
            current=[]
            for ph in r["physical_phases"]:
                if ph.get("reference_contig")==contig and ph.get("absolute_sites")==[x,y]:
                    paths=tuple(tuple(h) for h in ph["normalized_paths"])
                    current.append(dict(seeds=r["seeds"],allocation=ph["allocation"],phase=ph["phase"],status=ph["status"],
                                        witness_ids=sorted(ph["witnesses"]),normalized_paths=ph["normalized_paths"],
                                        agrees_with_prior_haplotypes=paths in previous))
            at_sites.extend(current)
            if (r["status"]=="correct" and current and r["local_status"]==["bounded_complete"]*2
                    and {p["allocation"] for p in current}==set(range(r["allocation_count"]))
                    and all(p["status"]=="all_reported_bridges_reference_supported"
                            and p["agrees_with_prior_haplotypes"] for p in current)):
                all_layouts_concordant.append(r["seeds"])
        supported=bool(all_layouts_concordant)
        histories.append(dict(contig=contig,absolute_sites_1based=[x,y],old_replays=len(old),
            old_seed_pairs=[list(p) for p in sorted(pairs)],old_removed_ids=sorted({n for r in old for n in r["removed_ids"]}),
            **encounters(ids,pairs),nearby_primary_seed_ids=sorted(close & primary),nearby_solved_or_attempted_ids=sorted(close),
            complete_windows_with_both_observed_sites=complete,new_joint_claims_at_same_coordinates=at_sites,
            joint_pairs_concordant_in_all_allocations=all_layouts_concordant,
            new_phase_concordant_with_all_reported_physical_witnesses=supported,new_raw_removal_replay_performed=False))

    remote=[]
    for old in prior_remote:
        sides=[];nearby=[];observed=[]
        for old_seed,ref in zip(old["seeds"],(old["first_seed_reference"],old["second_seed_reference"]),strict=True):
            contig=ref["contig"];center=ref["r1_5prime_1based"]
            close={n for n in tasks if near(positions.get(n),contig,(center,))}
            old_ref_ok=old_seed in positions and (ref_anchor(positions[old_seed])["contig"],ref_anchor(positions[old_seed])["origin"])==(contig,center)
            same={n for n in close & local_names if old_ref_ok and
                  any(longest_common_interval(layout,bases(old_seed))>=38 for layout in layouts(n))}
            nearby.append(close);observed.append(same)
            sides.append(dict(old_seed=old_seed,contig=contig,old_r1_5prime_1based=center,old_reference_reproduced=old_ref_ok,
                        nearby_primary_seed_ids=sorted(close & primary),nearby_solved_or_attempted_ids=sorted(close),
                        complete_windows_with_38bp_measured_overlap=sorted(same)))
        same_pair=[];measured=[]
        for r in scored:
            a,b=r["seeds"]
            for left,right in ((a,b),(b,a)):
                if left in nearby[0] and right in nearby[1]:
                    same_pair.append(r["seeds"])
                if left in observed[0] and right in observed[1]:
                    measured.append(dict(seeds=r["seeds"],decision=r["decision"],grade=r["status"],
                        retained_separate=r["status"]=="distant_unjoined" and r["local_status"]==["bounded_complete"]*2))
        p=tuple(sorted(old["seeds"]))
        remote.append(dict(block=old["block"],old_seeds=old["seeds"],historical_relation=old["reference_relation"],
                           **encounters(set(p),{p}),sides=sides,current_join_pairs_near_both_origins=same_pair,
                           current_join_pairs_covering_both_measured_regions=measured,
                           current_jointly_tested_and_kept_distant=any(r["retained_separate"] for r in measured)))
    return dict(coordinate_conventions="1-based reference, seed proximity is R1 five-prime within 1100 bp on same contig; proximity alone is not corroboration",
         local_phase_coverage="Both sites have Q20 bases in reference-correct physical placements in a single feasible bounded-complete window layout",
         remote_region_coverage="At least 38 contiguous common callable reference coordinates between archived seed and a complete layout of reference-placed physical observations; independent windows alone do not test a pair",
         strict_phase_loci=histories,natural_distant_pairs=remote,
         counts=dict(old_phase_loci=len(histories),old_phase_loci_near_primary=sum(bool(r["nearby_primary_seed_ids"]) for r in histories),
                     old_phase_loci_measured_in_complete_window=sum(bool(r["complete_windows_with_both_observed_sites"]) for r in histories),
                     old_phase_loci_with_new_concordant_joint_phase=sum(r["new_phase_concordant_with_all_reported_physical_witnesses"] for r in histories),
                     old_distant_pairs=len(remote),old_distant_exact_pairs_nominated=sum(bool(r["exact_old_pairs_nominated"]) for r in remote),
                     old_distant_pairs_with_both_regions_in_complete_windows=sum(all(s["complete_windows_with_38bp_measured_overlap"] for s in r["sides"]) for r in remote),
                     old_distant_pairs_retested_and_kept_distant=sum(r["current_jointly_tested_and_kept_distant"] for r in remote)))


def grade(sample_dir, stage, reference, prior, output, index_dir=None):
    sample_dir,stage,reference,prior,output=map(lambda p:Path(p).resolve(),(sample_dir,stage,reference,prior,output))
    report,tasks,pair_tasks,binding=sealed_report(sample_dir)
    original=read_json(prior/"blind/grade.json")
    panel_sha=digest(reference)
    if original["reference_panel_sha256"]!=panel_sha:raise ValueError("Different independent reference panel")
    if read_json(prior/"input/panel-plan.json")["run"]!=report["sample"]:
        raise ValueError("Historical cases and current report name different libraries")
    prior_dir=prior/"postgrade-counts"
    phase_file=prior_dir/"strict-cases.json";remote_file=prior_dir/"natural-distant.json"
    old_hashes=read_json(prior_dir/"artifact-hashes.json")
    if any(digest(p)!=old_hashes.get(p.name) for p in (phase_file,remote_file)):
        raise ValueError("Historical locus or distant-case roster changed")
    phase_data=read_json(phase_file);remote_data=read_json(remote_file)
    exe=stage/"tools/minimap2-2.30/minimap2"
    sealed=dict(report_sha256=binding["report_sha256"],scientific_sha256=binding["science"],
                batch_receipt_sha256=digest(sample_dir.parent/"batch-state.json"), reference_sha256=panel_sha,
                strict_cases_sha256=digest(phase_file),natural_distant_sha256=digest(remote_file),
                minimap_sha256=digest(exe),grader_sha256=digest(__file__),
                stage4_evaluate_sha256=digest(Path(__file__).with_name("fragment_stage4_score.py")))
    if output.exists():
        old=read_json(output/"grade.json")
        if old["sealed"]!=sealed or any(digest(output/f)!=v for f,v in old["diagnostic_sha256"].items()):
            raise ValueError("Existing grade belongs to another input or changed diagnostics")
        return old
    output.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(prefix=".whole-reference-",dir=output.parent) as tmp:
        work=Path(tmp)/"result";work.mkdir()
        with WholeIndex(index_dir or sample_dir/"index_store") as index:
            if [i["sha256"] for i in index.manifest["inputs"]]!=report["input_sha256"] or index.manifest["counts"]!=report["counts"]:
                raise ValueError("Evidence index differs from the sealed whole-sample report")
            physical=Physical(index)
            pairs=[(meta,physical.expand_join(meta,item,tasks)) for meta,item in pair_tasks]
            wanted=set(tasks)
            for data in (phase_data,remote_data):
                for old in data:wanted.update(old["seeds"])
            for task in tasks.values():
                if task["status"]!="bounded_complete" or not task.get("window"):continue
                for g in task["window"]["supported"]:
                    for role in g["ids"]:wanted.update(physical.role(role,[task]))
            for _,j in pairs:
                for a in j["allocations"]:
                    wanted.update(p["id"] for p in a["joint_crossing_proofs"])
                    for ph in a["phases"]:wanted.update(ph["bridge_ids"])
            positions,reasons=map_physical(index,wanted,reference,exe,work)
            if set(positions)|set(reasons)!=wanted:raise ValueError("Missing reference query denominator")
            scored=score_all(pairs,tasks,positions,reasons)
            history=history_summary(phase_data,remote_data,report,tasks,scored,physical,positions)

        outcomes=Counter(r["status"] for r in scored)
        assert sum(outcomes.values())==len(report["pairs"])
        known=[];correct_ordinary=[]; complete_distant=[]
        promoted=Counter();phase_grades=Counter();phase_remaining=Counter()
        primary=report["enrollment"]["scheduled"]
        for r in scored:
            ordinary=any("ordinary" in primary.get(n["source_seed"],[]) for n in r["automatic_nominations"])
            complete=r["local_status"]==["bounded_complete"]*2
            if ordinary and complete and r["status"]=="correct":correct_ordinary.append(r["seeds"])
            if complete and r["status"]=="distant_unjoined":complete_distant.append(r["seeds"])
            mistakes=[]
            if r["status"]=="wrong":mistakes.append("seed_frame")
            if "wrong" in r["joint_owner_score"].values():mistakes.append("jointly_promoted_placement")
            if any(r["called_insert"][n] is not None and not agrees
                   for n,agrees in zip(r["seeds"],r.get("seed_insert_agreement",()))):mistakes.append("called_seed_insert")
            if mistakes:known.append(dict(seeds=r["seeds"],issues=mistakes))
            promoted.update(r["joint_owner_score"].values())
            phase_grades.update(p["status"] for p in r["physical_phases"])
            phase_remaining.update(p["remaining"] for p in r["physical_phases"])
        write_json(work/"scored-pairs.json",scored)
        write_json(work/"historical-coverage.json",history)
        write_json(work/"query-status.json",dict(mapped={n:ref_anchor(p) for n,p in positions.items()},unresolved=reasons))
        raw_query_sha={p.name:digest(p) for p in work.glob("queries-*.fastq")}
        for p in work.glob("queries-*.fastq"):p.unlink()
        files={p.name:digest(p) for p in work.iterdir() if p.is_file()}
        summary=dict(sample=report["sample"],sealed=sealed,scope="postgrade diagnostic on the same revealed library; no new raw ablation",
                     input_pairs=report["counts"]["input_pairs"],analysis_ready=report["counts"]["analysis_ready"],
                     total_join_pairs=len(scored),reference_scorable=len(scored)-outcomes["reference_unresolved"],
                     pair_grades=dict(outcomes),known_seed_frame_insert_or_promotion_errors=known,
                     ordinary_correct_complete=correct_ordinary,
                     complete_distant=complete_distant,promoted_placement_counts=dict(promoted),
                     reported_phase_counts=dict(phase_grades),surviving_phase_counts=dict(phase_remaining),
                     historical_coverage=history["counts"],
                     query_physical_ids=len(wanted),strictly_mapped_physical_ids=len(positions),unresolved_physical_ids=len(reasons),
                     unresolved_reasons=dict(Counter(x for v in reasons.values() for x in v)),raw_queries_sha256=raw_query_sha,
                     diagnostic_sha256=files)
        write_json(work/"grade.json",summary)
        os.rename(work,output)
    return summary


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("sample_dir",type=Path)
    for opt in ("stage","reference","prior","output"):
        parser.add_argument("--"+opt,type=Path,required=True)
    parser.add_argument("--index-dir",type=Path)
    args=parser.parse_args()
    print(json.dumps(grade(**vars(args)),indent=2))
