"""Select blinded PE150 challenge seeds with two physically linked variable markers."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import subprocess
from zlib import crc32

from scripts.fragment_real_fastq import fastq_pairs, seed_offset, admissible_seed_quality
from scripts.fragment_stage3_acceptance import sha, read_json, write_json


def load_markers(path):
    by_id = defaultdict(lambda: defaultdict(set))
    with path.open() as src:
        for line in src:
            name, key, allele, mate, at, rev = line.split()
            offset = 149 - int(at) if int(rev) else int(at)
            by_id[name][int(key)].add((int(allele), offset))
    markers = defaultdict(dict)
    pairs = set()
    for name, group in by_id.items():
        accepted = {}
        for key, seen in group.items():
            alleles = {a for a, off in seen}
            if len(alleles) != 1:
                continue
            value = (alleles.pop(), tuple(sorted(off for a, off in seen)))
            markers[key][name] = value
            accepted[key] = value
        pairs.update(combinations(sorted(accepted), 2))
    return markers, pairs


def marginals(group, common):
    offsets = defaultdict(set)
    for name,(allele, signature) in group.items():
        if name not in common:
            offsets[allele].add(signature)
    return offsets


def select(folder, scanner):
    manifest = folder / "freeze.json"
    f = read_json(manifest)
    raw = folder / "eligible-marker-input.tsv"
    hits = folder / "marker-hits.tsv"
    paths = tuple(map(Path,f["files"]))
    with raw.open("x") as out:
        for r in fastq_pairs(*paths):
            if crc32(r.pair_id.encode()) % 8 and len(r.r1)==len(r.r2)==150 and not set(r.r1+r.r2)-set("ACGT"):
                print(r.pair_id,r.r1,r.r2,r.q1,r.q2,sep="\t",file=out)
    with hits.open("x") as out:
        subprocess.run([str(scanner),str(raw)],stdout=out,check=True)
    markers, pairs = load_markers(hits)
    ranked = []
    candidates = set()
    for left, right in sorted(pairs):
        x,y=markers[left],markers[right]
        common=x.keys() & y.keys()
        mx,my=marginals(x,common),marginals(y,common)
        if len(mx)!=2 or len(my)!=2:
            continue
        weakest=min(len(v) for g in (mx,my) for v in g.values())
        if weakest<2:
            continue
        linked={(x[n][0],y[n][0]) for n in common}
        if not all(a in mx and b in my for a,b in linked):
            continue
        if len({a for a,b in linked})!=len(linked) or len({b for a,b in linked})!=len(linked):
            continue
        candidates.update(x.keys()-common)
        candidates.update(y.keys()-common)
        ranked.append((-weakest,-len(common),left,right))
    eligible=set()
    cfg=f["geometry"]
    for r in fastq_pairs(*paths):
        if r.pair_id in candidates and admissible_seed_quality(r,cfg["overlap"],True):
            offset=seed_offset(r,cfg["overlap"])
            if offset is not None and cfg["minimum_insert"]<=150+offset<=cfg["maximum_insert"]:
                eligible.add(r.pair_id)
    chosen=[]
    used=set()
    used_ids=set()
    for weak, count, left, right in sorted(ranked):
        if {left,right} & used:
            continue
        x,y=markers[left],markers[right]
        common=x.keys() & y.keys()
        # Disjoint physical neighborhoods prevent many nearby marker pairs from
        # voting for the same positive control. Report every attempted seed.
        if used_ids.intersection(x.keys() | y.keys()):
            continue
        a=sorted((x.keys()-common) & eligible)
        b=sorted((y.keys()-common) & eligible)
        if not a or not b:
            continue
        chosen.append(dict(seeds=[a[0],b[0]],markers=[left,right],weakest_offsets=-weak,
                           raw_candidates_spanning=-count))
        used.update((left,right))
        used_ids.update(x.keys() | y.keys())
        if len(chosen)==4:
            break
    write_json(folder/"phase-screen.json",dict(freeze_sha=sha(manifest),raw_sha=sha(raw),hits_sha=sha(hits),
               marker_count=len(markers),linked_pairs=len(pairs),eligible_marker_pairs=len(ranked),selected=chosen))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("scanner",type=Path)
    a=p.parse_args()
    select(a.folder,a.scanner)
