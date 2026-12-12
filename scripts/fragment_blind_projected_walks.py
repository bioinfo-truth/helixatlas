"""Discover seed-local continuations using only anonymous projected paired-read paths."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import perf_counter

import numpy as np

from scripts.fragment_whole_runstate import digest, pack, read_json, write_json

WIDTH = 1024
HOPS = 4
GROUP_LIMIT = 4096


def reverse_edges(edges):
    return ((edges % WIDTH) ^ 1) * WIDTH + ((edges // WIDTH) ^ 1)


def edges(ports):
    return ports[..., :-1].astype(np.int32) * WIDTH + ports[..., 1:]


class ProjectedLibrary:
    def __init__(self, ports):
        self.ports = ports
        # Index the four steps of view zero per group. The second view and the
        # paired orientation are checked before a group may join a neighbourhood.
        first = edges(ports[:, 0]).reshape(-1)
        keys = np.minimum(first, reverse_edges(first))
        self.order = np.argsort(keys, kind="stable").astype(np.uint32)
        self.offsets = np.r_[0, np.cumsum(np.bincount(keys, minlength=WIDTH**2))]
        self.by_group = {}

    def neighbours(self, group):
        if group in self.by_group:
            return self.by_group[group]
        target = edges(self.ports[group])
        keys = np.unique(np.minimum(target[0], reverse_edges(target[0])))
        blocks = [self.order[self.offsets[k]:self.offsets[k+1]] // 4 for k in keys]
        ids = np.unique(np.concatenate(blocks))
        ids = ids[ids != group]
        observed = edges(self.ports[ids])
        same_arm = np.zeros(len(ids), dtype=bool)
        linked = same_arm.copy()
        for proposed in (target, reverse_edges(target)):
            for aligned in (proposed, proposed[:, ::-1]):
                # shape = group, view, mate. A position along the read may shift.
                matched = (observed[..., None] == aligned[..., None, :]).any(axis=(-2, -1))
                same_arm |= matched.all(axis=1).any(axis=1)
                linked |= matched.any(axis=2).all(axis=1)
        result = [(int(g), bool(one)) for g, one in zip(ids[linked], same_arm[linked])]
        self.by_group[group] = result
        return result

    def local(self, seed, limit=GROUP_LIMIT, hops=HOPS):
        if not 0 <= seed < len(self.ports):
            raise ValueError("Seed outside projected library")
        levels = {seed: 0}
        wave = {seed}
        links = {}
        stopped = None
        for depth in range(1, hops+1):
            new = set()
            for group in sorted(wave):
                for other, single in self.neighbours(group):
                    key = tuple(sorted((group, other)))
                    links[key] = single
                    if other not in levels:
                        new.add(other)
                if len(levels)+len(new) > limit:
                    stopped = dict(hop=depth, observed_group_lower_bound=len(levels)+len(new))
                    break
            if stopped or not new:
                break
            levels.update({g: depth for g in new})
            wave = new
        return dict(groups=sorted(levels.items()), resource_unresolved=stopped,
                    links=[[a,b,"same_arm" if val else "needs_pair"]
                           for (a,b),val in sorted(links.items()) if a in levels and b in levels])


def directed_triples(ports, groups, view):
    support = defaultdict(set)
    for group in groups:
        for mate, values in enumerate(ports[group, view]):
            fwd = tuple(map(int, values))
            rev = tuple(v ^ 1 for v in reversed(fwd))
            for reverse, triple in enumerate((fwd, rev)):
                support[triple].add((group, mate, reverse))
    return support


def continuations(support):
    exits = defaultdict(set)
    for left, centre, right in support:
        exits[left, centre].add(right)
    forks = []
    for (left, centre), choices in sorted(exits.items()):
        if len(choices) < 2:
            continue
        arms = []
        for right in sorted(choices):
            tip = {(centre,right)}
            shells = []
            for _ in range(HOPS):
                tip = {(q,s) for p,q in tip for s in exits.get((p,q), ())}
                if not tip:
                    break
                shells.append(sorted(tip))
            arms.append(dict(right=right, observations=sorted(support[left,centre,right]),
                             downstream_edges=shells))
        forks.append(dict(incoming=left, centre=centre, exits=arms))
    return forks


def predict(library, seed):
    local = library.local(seed)
    groups = [g for g,_ in local["groups"]]
    views = []
    for view in (0,1):
        support = directed_triples(library.ports, groups, view)
        # Preserve witnesses for every further step and distinguish both read orientations.
        views.append(dict(triples=[[*trip,sorted(w)] for trip,w in sorted(support.items())],
                          forks=continuations(support)))
    return dict(seed_group=seed, **local, views=views)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("ports", type=Path)
    parser.add_argument("seeds", type=Path, help="JSON array of anonymous group numbers")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.ports.stat().st_size % 24:
        parser.error("Invalid paired projection length")
    seeds = read_json(args.seeds)
    args.out.mkdir(parents=True, exist_ok=False)
    start = perf_counter()
    ports = np.memmap(args.ports, dtype=np.uint16, mode="r").reshape(-1,2,2,3)
    library = ProjectedLibrary(ports)
    records = []
    index_seconds = perf_counter()-start
    for seed in seeds:
        start = perf_counter()
        data = predict(library, seed)
        p = args.out/f"{seed}.json.gz"
        pack(p,data)
        records.append(dict(seed=seed, groups=len(data["groups"]), forks=[len(v["forks"]) for v in data["views"]],
                            stopped=data["resource_unresolved"], seconds=perf_counter()-start, file=p.name, sha256=digest(p)))
    write_json(args.out/"sealed.json",dict(ports_sha256=digest(args.ports),code_sha256=digest(Path(__file__)),
               seed_list_sha256=digest(args.seeds), library_groups=len(ports), index_seconds=index_seconds,
               maximum_hops=HOPS, maximum_groups=GROUP_LIMIT, records=records))


if __name__ == "__main__":
    main()
