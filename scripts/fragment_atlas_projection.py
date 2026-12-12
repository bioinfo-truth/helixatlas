"""Two ordered projections of each PE150 group, retaining its exact index identity."""
from collections import defaultdict
from pathlib import Path
import os
import subprocess

import numpy as np

from scripts.fragment_whole_runstate import digest
from pilot import reverse_complement

WIDTH = 1024
SOURCE = Path(__file__).with_name("fragment_whole_projection.cpp")


def build_projection(index, directory):
    """Stage into the caller's uncommitted directory; bind all columns to their inputs."""
    executable = directory / "paint"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", str(SOURCE),
                    "-o", str(executable)], check=True)
    ports, planes, landmarks = directory/"ports.u16", directory/"planes.u32", directory/"landmarks.u16"
    offsets, members = directory/"tile-offsets.u32", directory/"tile-members.u32"
    subprocess.run([str(executable), str(index.root/"sequences.bin"), str(index.root/"member-offsets.u32"),
                    str(ports), str(planes),str(landmarks),str(offsets),str(members)], check=True)
    executable.unlink()
    count = index.manifest["counts"]["sequence_groups"]
    if (ports.stat().st_size != 24*count or planes.stat().st_size != 4*WIDTH**2*8
            or landmarks.stat().st_size != 2*count or members.stat().st_size != 8*count
            or offsets.stat().st_size != 4*(WIDTH**2+1)):
        raise ValueError("Incomplete projected fields")
    data = np.memmap(planes, mode="r", dtype=np.uint32, shape=(2,2,WIDTH**2,2))
    layers = {}
    for view in range(2):
        for channel, kind in enumerate(("trajectory","paired")):
            values = data[view,channel]
            layers[f"{view}/{kind}"] = dict(occupied=int(np.count_nonzero(values[:,0])),
                group_pixel_incidence=int(values[:,0].sum()), fragment_pixel_incidence=int(values[:,1].sum()))
    return dict(groups=count, physical_fragments=index.manifest["counts"]["analysis_ready"], width=WIDTH,
                layers=layers, mate_addresses=2*count,
                files={p.name:digest(p) for p in (ports,planes,landmarks,offsets,members)}, painter_sha256=digest(SOURCE))


class ProjectedIndex:
    """Read the exact M4 scheduling 38-mer directly from the prepainted address."""
    def __init__(self, index, directory):
        self.index = index
        n = index.manifest["counts"]["sequence_groups"]
        self.landmarks = np.memmap(directory/"landmarks.u16",dtype=np.uint16,mode="r",shape=(n,)) if n else ()

    def __getattr__(self, name):
        return getattr(self.index,name)

    def scheduling_structure(self, group, pair):
        side,at = divmod(int(self.landmarks[group]),150)
        word = pair[side//2][at:at+38]
        return "observed38:" + (reverse_complement(word) if side%2 else word)


class Navigation:
    """Plan work locality from the joint directional fields; every task remains eligible."""
    def __init__(self, index, directory):
        self.index = index
        n = index.manifest["counts"]["sequence_groups"]
        self.ports = np.memmap(directory/"ports.u16", dtype=np.uint16, mode="r", shape=(n,2,2,3)) if n else ()
        self.grid = np.memmap(directory/"planes.u32", dtype=np.uint32, mode="r", shape=(2,2,WIDTH**2,2))
        self.offsets = np.memmap(directory/"tile-offsets.u32", dtype=np.uint32, mode="r",shape=(WIDTH**2+1,))
        self.members = np.memmap(directory/"tile-members.u32",dtype=np.uint32,mode="r",shape=(2*n,)) if n else ()
        self.shapes = {}
        self.windows = {}

    def context(self, name):
        """Identify observed alternatives on either side of the same projected core.

        Tiles retain a disk address for every physical group and mate. Counts are
        deduplicated per group within each route; alternative routes may share IDs.
        """
        if name in self.windows:
            return self.windows[name]
        group = self.index.group_for_id(name)
        tiles=[]
        for mate in (0,1):
            a,b = map(int,self.ports[group,:,mate,1])
            key = min(WIDTH*a+b,(WIDTH*a+b)^(WIDTH+1))
            tiles.append(key)
            if key in self.shapes:
                continue
            start,end=map(int,self.offsets[key:key+2])
            routes={}
            previous=None
            for address in self.members[start:end]:
                g,m=divmod(int(address),2)
                arms=self.ports[g].tolist()
                reverse=WIDTH*arms[0][m][1]+arms[1][m][1]!=key
                track=tuple((v[m][2]^1,v[m][0]^1,v[1-m][1])
                            if reverse else (v[m][0],v[m][2],v[1-m][1]^1) for v in arms)
                if g!=previous:
                    seen=set()
                    previous=g
                    weight=self.index.group_size(g)
                if track not in seen:
                    seen.add(track)
                    counts=routes.setdefault(track,[0,0])
                    counts[0]+=1
                    counts[1]+=weight
            outgoing=defaultdict(set)
            for first,second in routes:
                outgoing[(first[0],second[0])].add((first[1],second[1]))
            self.shapes[key]=dict(address_range=[start,end],observed_arms=end-start,
                projected_branch_inputs=sum(len(c)>1 for c in outgoing.values()),
                routes=[dict(views=route,sequence_groups=count[0],physical_members=count[1])
                        for route,count in sorted(routes.items())])
        self.windows[name]=tiles
        return tiles

    def cells(self, name):
        group = self.index.group_for_id(name)
        result = set()
        for v, arms in enumerate(self.ports[group].tolist()):
            for a,b,c in arms:
                for x,y in ((a,b),(b,c),(c^1,b^1),(b^1,a^1)):
                    result.add((v,0,WIDTH*x+y))
            left,right = arms[0][1],arms[1][1]
            for x,y in ((left,right^1),(right,left^1)):
                result.add((v,1,WIDTH*x+y))
        return result

    def order(self, names):
        """Visit seeds sharing rare observed projected transitions consecutively."""
        cells = {n:self.cells(n) for n in sorted(names)}
        tiles = {n:self.context(n) for n in cells}
        postings = defaultdict(set)
        for n, pixels in cells.items():
            for p in pixels:
                postings[p].add(n)
        remaining = set(cells)
        ordered = []
        linked = 0
        current = None
        while remaining:
            if current not in remaining:
                current = min(remaining)
            ordered.append(current)
            remaining.remove(current)
            scores = defaultdict(float)
            for pixel in sorted(cells[current]):
                support = int(self.grid[pixel][0])
                if not support:
                    raise ValueError("A path is missing from its directional projection")
                for other in postings[pixel] & remaining:
                    scores[other] += 1/support
            for other in remaining:
                for key in set(tiles[current]).intersection(tiles[other]):
                    scores[other] += 2/self.shapes[key]["observed_arms"]
            current = min(scores,key=lambda n:(-scores[n],n)) if scores else None
            linked += int(current is not None)
        return ordered, linked
