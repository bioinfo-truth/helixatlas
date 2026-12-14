"""Trace both sides of every projected fork with an independent view or mate at each relay."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path

import numpy as np

from scripts.fragment_blind_projected_walks import HOPS
from scripts.fragment_whole_runstate import digest, pack, read_json, unpack, write_json


def oriented(ports, group, view, mate, rev):
    trip = tuple(map(int, ports[group,view,mate]))
    return tuple(v ^ 1 for v in reversed(trip)) if rev else trip


def corroborated(ports, view, previous, following):
    g,m,rev = previous
    h,n,flip = following
    if g == h:
        return False
    a = oriented(ports,g,1-view,m,rev)
    b = oriented(ports,h,1-view,n,flip)
    if a[1:] == b[:2]:
        return True
    a = oriented(ports,g,1-view,1-m,rev)
    b = oriented(ports,h,1-view,1-n,flip)
    return bool({a[:2],a[1:]} & {b[:2],b[1:]})


def trace(ports, view, local):
    outgoing = defaultdict(list)
    for p,q,r,obs in local["triples"]:
        outgoing[p,q].extend((r,tuple(row)) for row in obs)
    traced = []
    for fork in local["forks"]:
        arms = []
        for arm in fork["exits"]:
            q,r = fork["centre"],arm["right"]
            states = {(q,r,tuple(row)) for row in arm["observations"]}
            layers = []
            for _ in range(HOPS):
                next_states = {(b,c,obs) for a,b,prev in states for c,obs in outgoing[a,b]
                               if corroborated(ports,view,prev,obs)}
                if not next_states:
                    break
                layers.append(sorted(next_states))
                states = next_states
            arms.append(dict(right=r,steps=layers))
        traced.append(dict(incoming=fork["incoming"],centre=fork["centre"],exits=arms))
    return traced


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("ports",type=Path)
    p.add_argument("blind",type=Path)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    seal = read_json(args.blind/"sealed.json")
    if digest(args.ports) != seal["ports_sha256"]:
        raise ValueError("Projection differs from discovery")
    ports = np.memmap(args.ports,dtype=np.uint16,mode="r").reshape(-1,2,2,3)
    args.output.mkdir(parents=True,exist_ok=False)
    files = {}
    for item in seal["records"]:
        src = args.blind/item["file"]
        if digest(src) != item["sha256"]:
            raise ValueError("Discovery file differs from seal")
        data = unpack(src)
        target = args.output/src.name
        pack(target,dict(seed_group=data["seed_group"],views=[trace(ports,i,v) for i,v in enumerate(data["views"])]))
        files[src.name] = digest(target)
    write_json(args.output/"sealed.json",dict(files=files, discovery=digest(args.blind/"sealed.json"),
                                              code=digest(Path(__file__))))
if __name__ == "__main__":
    main()
