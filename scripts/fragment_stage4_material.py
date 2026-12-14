"""Freeze a sample-disjoint PE150 input and select Stage 4 seeds using raw paired reads."""
from argparse import ArgumentParser
from dataclasses import asdict
from itertools import islice
from pathlib import Path
import gzip

from scripts.fragment_adapter_qc import clean_pe150, mate_paths
from scripts.fragment_real_fastq import admissible_seed_quality, fastq_pairs, seed_offset
from scripts.fragment_stage3_acceptance import files, pool_and_geometry, read_json, sha, write_json
from scripts.fragment_stage3_branch_validation import PairedFrontier, PackedTargetPostings, VIEWS, load_ready, seed_screen


def prepare(stage, out, block, name="ERR14788618", pairs=360_000, skip=None):
    folder = out/"blind"/str(block)
    folder.mkdir()
    raw = files(folder,name)
    begin = block*pairs if skip is None else skip
    if pairs < 360_000 or begin < 0:
        raise ValueError("expected at least 360,000 pairs and a nonnegative start")
    positions = {}
    source = stage/"reads/sra_mirror"/name
    with gzip.open(raw[0],"wt",compresslevel=1) as l, gzip.open(raw[1],"wt",compresslevel=1) as r:
        for ordinal,row in enumerate(islice(fastq_pairs(*files(source,name)),begin,begin+pairs),begin+1):
            if len(row.r1)!=len(row.r2) or len(row.r1) not in (150,151):
                raise ValueError("unexpected raw lengths")
            if ordinal > begin+pairs-120_000:
                positions[row.pair_id]=ordinal
            for i,(handle,seq,qual) in enumerate(((l,row.r1,row.q1),(r,row.r2,row.q2)),1):
                handle.write(f"@{row.pair_id}/{i}\n{seq[:150]}\n+\n{qual[:150]}\n")
    if ordinal!=begin+pairs:raise ValueError("incomplete slice")
    clean_pe150(raw,folder/"qc",cutadapt=str(stage/"tools/cutadapt-5.2/bin/cutadapt"))
    _,config=pool_and_geometry(raw,read_json(out/"input/calibration.json"))
    paths=mate_paths(folder/"qc/pe150")
    rows=load_ready(paths)
    samples=[]
    for row in rows:
        if row.pair_id in positions and admissible_seed_quality(row,config.overlap,True):
            offset=seed_offset(row,config.overlap)
            if offset is not None and config.minimum_insert<=150+offset<=config.maximum_insert:
                samples.append((row,offset))
        if len(samples)==96:break
    if len(samples)!=96:raise ValueError("incomplete seed screening")
    graph=PairedFrontier(*samples[0],rows,config)
    postings=PackedTargetPostings(graph,VIEWS)
    screen=[]
    for row,offset in samples:
        repeat,one,two=seed_screen(graph,postings,row,offset)
        screen.append(dict(seed=row.pair_id, ordinal=positions[row.pair_id], repeat=repeat,one_end=one,two_ends=two))
    seeds=[];used=set()
    for field,label,sign in (("repeat","repeat",-1),("one_end","one_end",-1),("two_ends","sparse",1)):
        eligible=sorted((s for s in screen if s["seed"] not in used),key=lambda s:(sign*s[field],s["ordinal"]))
        for s in eligible[:4]:
            used.add(s["seed"]);seeds.append(s|dict(stratum=label))
    write_json(folder/"freeze.json",dict(run=name,block=block,first=begin+1,last=ordinal,
               file_sha256={str(p):sha(p) for p in paths},files=list(map(str,paths)),raw_sha256={str(p):sha(p) for p in raw},
               qc_sha256=sha(folder/"qc/adapter_qc.json"),geometry=asdict(config),screen=screen,seeds=seeds))

if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path);p.add_argument("output",type=Path);p.add_argument("block",type=int)
    p.add_argument("--run",default="ERR14788618")
    p.add_argument("--pairs",type=int,default=360_000);p.add_argument("--skip",type=int)
    a=p.parse_args();prepare(a.stage,a.output,a.block,a.run,a.pairs,a.skip)
