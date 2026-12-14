"""Raw PE150 controls for phase witnesses, strand changes, and structural workload."""
from collections import Counter
from dataclasses import replace
from itertools import combinations
from pathlib import Path
from time import perf_counter
from argparse import ArgumentParser

from scripts.fragment_context_end_to_end_synthetic import cases, SEEDS
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_integrated_local import integrated_window
from scripts.fragment_multi_seed import _swap
from scripts.fragment_stage3_acceptance import write_json
from scripts.fragment_stage4_join import join
from scripts.fragment_trunk_links import trunk_patches


def inference(physical, seeds=("seed", "a_0")):
    t0=perf_counter()
    rows={r.pair_id:r for r in physical}
    loaded=perf_counter()
    first,patches,_=trunk_patches({n:(rows[n].r1,rows[n].r2) for n in seeds},rows.values())
    indexed=perf_counter()
    local=[integrated_window(rows[n],first[n],patches[n],rows,CONFIG) for n in seeds]
    solved=perf_counter()
    match=join(*local,rows)
    report=dict(raw_ids=len(rows), local_status=match["local_status"], frame=match["frames"], status=match["status"],
                physical_index_seconds=loaded-t0, patch_index_seconds=indexed-loaded, local_seconds=solved-indexed,
                join_seconds=perf_counter()-solved, local_operations=[w["fragment_evidence"]["work"].get("paired_proof_operations") for w in local],
                local_states=[w["work"] for w in local], join_operations=match.get("work",{}),
                phase_pairs=sum(len(a["phases"]) for a in match["allocations"]),
                unique_owners=[len(a["owners"]) for a in match["allocations"]])
    return match,report


def exhaustive(bridges):
    # Enumerate all 2-of-4 haplotype subsets, requiring both marginal alleles.
    return {combo for combo in combinations(("AA","AG","GA","GG"),2)
            if all({s[j] for s in combo}=={"A","G"} for j in (0,1)) and set(bridges)<=set(combo)}


def phase_controls(number):
    summary=[]
    for name,seed,obs,*_ in cases(number):
        if name not in ("unknown_phase","witnessed_phase"):
            continue
        for reflected in (False,True):
            raw=tuple(_swap(r) if reflected and r.pair_id=="a_0" else r for r in (seed,*obs))
            j,report=inference(raw)
            expected=[(159,True)] if reflected else [(-60,False)]
            # right seed's R1 zero is absolute coordinate 210+149 when reversed.
            if j["frames"]!=expected:
                raise ValueError((name,reflected,j["frames"]))
            a,=j["allocations"]
            phase,=a["phases"]
            actual={tuple("".join(path) for path in option["paths"])
                    for option in phase["options"] if not option["contradicted_by"]}
            linked=name=="witnessed_phase"
            oracle=exhaustive(["GG"] if linked else [])
            if (actual!=oracle or set(phase["bridge_ids"])!=({"link_1","link_2"} if linked else set())
                    or not phase["marginals_remain_independent"] or len(a["owners"])!=len(raw)):
                raise ValueError((name,actual,oracle,report))
            summary.append(report|dict(case=name,reflected=reflected,oracle=sorted(oracle),phase=phase))
    return summary


def complexity():
    genome,_=sequence_fixture(SEEDS[0])
    summaries=[]
    for sites in ((),(150,),(150,450),(150,154,446,450)):
        altered=list(genome)
        for i in sites:
            altered[i]=next(b for b in "ACGT" if b!=genome[i])
        alt="".join(altered)
        seed=paired(genome,"seed",(200,280))
        obs=[paired(raw,f"{key}_{i}",pose) for key,raw in (("a",genome),("g",alt))
             for i,pose in enumerate(((140,210),(145,225),(270,360),(295,380)))]
        obs+=[paired(alt,"link_1",(139,377)),paired(alt,"link_2",(145,383))]
        _,r=inference([seed,*obs])
        summaries.append(r|dict(sites=sites))
    return summaries


def depth():
    _,seed,obs,*_=next(x for x in cases(SEEDS[0]) if x[0]=="witnessed_phase")
    summaries=[]
    for copies in (1,4,16):
        raw=[seed,*obs]
        raw.extend(replace(r,pair_id=f"{r.pair_id}_copy_{i}") for r in obs for i in range(1,copies))
        _,report=inference(raw)
        summaries.append(report|dict(copies=copies))
    return summaries


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    write_json(args.out,dict(phase_controls={n:phase_controls(n) for n in SEEDS},fixed_depth=complexity(),fixed_structure=depth()))
