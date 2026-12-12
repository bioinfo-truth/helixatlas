"""Replay the two reported 20 bp shifts and compare physical observations in shared coordinates."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import islice
import json
from pathlib import Path

from scripts.dynamic_local_deconvolution import agrees
from scripts.fragment_crossing_context import footprint
from scripts.fragment_real_fastq import fastq_pairs, run
from scripts.fragment_stage3_acceptance import calibrated, files, read_json, write_json


def replay(stage, output, library):
    source = stage / "validation"
    matched = read_json(source / "instrain_matched_windows_1200000.json")
    base = matched["baseline"]
    pairs = {name: {s: r["matched_seed"] for s, r in rows["by_baseline_seed"].items()
                    if r["status"] == "bounded_complete" and r["reference_start_shift"] == 20}
             for name, rows in matched["heldout"].items()}
    wanted = set().union(*(r.keys() for r in pairs.values())) if library == base else set(pairs[library].values())
    old = read_json(source / (f"{base}.sra_geometry_quality_audit.json" if library == base else
                              f"{library}.matched_quality_window_audit_1200000.json"))
    paths = files(stage / "reads/sra_mirror" / library, library)
    fit = run(*paths, max_pairs=old["scanned_pairs"], seeds=len(wanted), seed_ids=wanted,
              audit_quality=True, insert_calibration=calibrated(stage, library))
    ledger = []
    for w in fit["windows"]:
        before = next(r for r in old["windows"] if r["seed"] == w["seed"])
        for key in ("minimum_local_paths", "placement_groups", "placed_quality", "seed_insert"):
            if json.loads(json.dumps(w[key])) != before[key]:
                raise ValueError(f"historical replay differs at {w['seed']} {key}")
        groups = w["placement_groups"]
        names = {n for g in groups for n in g["physical_ids"]} | {w["seed"]}
        raw = {r.pair_id: r for r in islice(fastq_pairs(*paths), old["scanned_pairs"]) if r.pair_id in names}
        seed = footprint(raw[w["seed"]], (0, w["seed_insert"]-150), False)
        positions = defaultdict(lambda: defaultdict(set))
        alternative = []
        for g in groups:
            for n in g["physical_ids"]:
                if len(g["locally_proved_starts"]) != 1:
                    alternative.append(n)
                    continue
                starts = tuple(g["locally_proved_starts"][0])
                for i, (b, q) in footprint(raw[n], starts, n in g["mate_order_swapped_ids"]).items():
                    if q >= 20:
                        positions[i][b].add(starts)
        ledger.append(dict(seed=w["seed"], seed_sequence="".join(seed[i][0] for i in sorted(seed)),
                           count=w["minimum_local_paths"], ambiguous=alternative, allele_support=w["placed_quality"]["allele_support"],
                           calls={i:{b:len(s) for b,s in vals.items()} for i,vals in positions.items()}))
    write_json(output / (library+".json"), ledger)


def compare(output):
    windows = {w["seed"]: w for f in output.glob("SRR*.json") for w in read_json(f)}
    report = []
    for left, right in [("SRR12324251.660","SRR12324252.130734"),("SRR12324251.33","SRR12324253.776083")]:
        a,b = windows[left],windows[right]
        shifts = [s for s in (-20,20) if agrees(a["seed_sequence"], b["seed_sequence"], s, 38)]
        shift, = shifts
        x = {int(i):v for i,v in a["calls"].items()}
        y = {int(i)+shift:v for i,v in b["calls"].items()}
        shared=x.keys() & y.keys()
        variants=[]
        for r in b["allele_support"]:
            site=r["site"]+shift
            variants.append(dict(right_site=r["site"],left_site=site,observed_in_both=site in shared,
                                 left_starts=x.get(site,{}),right_starts=y.get(site,{})))
        report.append(dict(left=left,right=right,shift=shift,shared_observed_sites=len(shared),left_paths=a["count"],
                           right_paths=b["count"],shared_q20_disagreements=sorted(i for i in shared if set(x[i])!=set(y[i])),
                           shared_confirmed_conflicts=sorted(i for i in shared if {b for b,n in x[i].items() if n>=2}
                                                            and {b for b,n in y[i].items() if n>=2} and
                                                            not {b for b,n in x[i].items() if n>=2}.intersection(b for b,n in y[i].items() if n>=2)),
                           alternative_owners=[a["ambiguous"],b["ambiguous"]],variants=variants))
    write_json(output/"comparison.json",report)

if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("library",choices=("SRR12324251","SRR12324252","SRR12324253","compare"))
    a=p.parse_args()
    if a.library=="compare":compare(a.output)
    else:replay(a.stage,a.output,a.library)
