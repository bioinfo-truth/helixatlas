"""Find observed downstream edges and individual read ends reachable through multiple exits."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path

from scripts.fragment_whole_runstate import digest, pack, read_json, unpack, write_json


def meetings(fork):
    arrivals = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    for arm in fork["exits"]:
        for step, positions in enumerate(arm["steps"], start=1):
            for p,q,witness in positions:
                arrivals[p,q][arm["right"]][tuple(witness)].add(step)
    result = []
    for edge, branches in sorted(arrivals.items()):
        if len(branches)<2:
            continue
        origins = defaultdict(set)
        for branch, records in branches.items():
            for witness in records:
                origins[witness].add(branch)
        result.append(dict(edge=edge, arrival_steps={str(b):sorted(set.union(*rows.values()))
                                                    for b,rows in branches.items()},
                           shared_read_ends=[dict(witness=w,exits=sorted(exits))
                                             for w,exits in sorted(origins.items()) if len(exits)>1]))
    return result


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("trace",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    seal=read_json(args.trace/"sealed.json")
    args.output.mkdir(parents=True,exist_ok=False)
    hashes={}
    for name,sha in seal["files"].items():
        src=args.trace/name
        if digest(src)!=sha:
            raise ValueError("Unbound trace")
        d=unpack(src)
        views=[]
        for forks in d["views"]:
            views.append([dict(incoming=f["incoming"],centre=f["centre"],meetings=meetings(f)) for f in forks])
        dest=args.output/name
        pack(dest,dict(seed=d["seed_group"],views=views))
        hashes[name]=digest(dest)
    write_json(args.output/"sealed.json",dict(files=hashes,source=digest(Path(__file__)),trace=digest(args.trace/"sealed.json")))


if __name__=="__main__":
    main()
