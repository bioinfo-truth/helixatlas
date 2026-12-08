"""Independent walks, reverse strands, member counts and nomination keys."""
import random
import struct
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from pilot import reverse_complement
from scripts.fragment_atlas_projection import Navigation, ProjectedIndex, WIDTH, build_projection
from scripts.fragment_whole_inference import _structure


def pack_arm(arm):
    codes = ["ACGT".index(x) for x in arm]+[0,0]
    return bytes(sum(codes[i+j]<<(6-2*j) for j in range(4)) for i in range(0,len(codes),4))


def mix(word):
    word = ((word^(word>>16))*0x7feb352d)&0xffffffff
    word = ((word^(word>>15))*0x846ca68b)&0xffffffff
    return word^(word>>16)


def reference_ports(arm, view):
    rev = reverse_complement(arm)
    norm = min(arm,rev)
    values = []
    for pos in (0,50,100):
        ranks = []
        for start in range(pos,pos+36):
            word = norm[start:start+15]
            rc = reverse_complement(word)
            code = int("".join(str("ACGT".index(x)) for x in min(word,rc)),4)
            ranks.append((mix(code ^ (0x9e3779b9 if view else 0)),start,word>rc))
        rank,_,flipped = min(ranks)
        values.append((rank&511)*2+flipped)
    return values if norm==arm else [x^1 for x in reversed(values)]


class ProjectionTests(unittest.TestCase):
    def test_all_views_and_physical_memberships(self):
        rng=random.Random(1531)
        a,b=["".join(rng.choices("ACGT",k=150)) for _ in range(2)]
        pairs=[(a,b),(b,a),(reverse_complement(a),reverse_complement(b)),("AC"*75,"GT"*75)]
        weights=[4,1,3,2]
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            (root/"sequences.bin").write_bytes(b"".join(pack_arm(s) for p in pairs for s in p))
            counts=[0,*np.cumsum(weights)]
            (root/"member-offsets.u32").write_bytes(struct.pack("=5I",*counts))
            idx=SimpleNamespace(root=root,manifest={"counts":{"sequence_groups":len(pairs),
                "analysis_ready":sum(weights)}},group_for_id=int,group_size=lambda g:weights[g])
            result=build_projection(idx,root)
            self.assertEqual(result["groups"],len(pairs))
            nav=Navigation(idx,root); provider=ProjectedIndex(idx,root)
            expected={}
            for i,pair in enumerate(pairs):
                self.assertEqual(provider.scheduling_structure(i,pair),_structure(pair))
                keys=set()
                for view in (0,1):
                    arms=[reference_ports(s,view) for s in pair]
                    self.assertEqual(arms,nav.ports[i,view].tolist())
                    for x,y,z in arms:
                        keys.update((view,0,h*WIDTH+t) for h,t in [(x,y),(y,z),(z^1,y^1),(y^1,x^1)])
                    c,d=[s[1] for s in arms]
                    keys.update((view,1,h*WIDTH+t) for h,t in [(c,d^1),(d,c^1)])
                self.assertEqual(keys,nav.cells(str(i)))
                for k in keys:
                    g,n=expected.get(k,(0,0))
                    expected[k]=(g+1,n+weights[i])
            for k,value in expected.items():
                self.assertEqual(list(value),nav.grid[k].tolist())
            self.assertEqual(np.count_nonzero(nav.grid[:,:,:,0]),len(expected))
            for i in range(len(pairs)):
                for tile in nav.context(str(i)):
                    shape=nav.shapes[tile]
                    self.assertEqual(shape["observed_arms"],sum(
                        min(x,y)==tile for p in nav.ports.tolist() for m in range(2)
                        for x in [WIDTH*p[0][m][1]+p[1][m][1]] for y in [x^(WIDTH+1)]))
                    self.assertTrue(all(r["physical_members"]>=r["sequence_groups"] for r in shape["routes"]))
            order,_=nav.order(list(map(str,range(4))))
            self.assertEqual(nav.order(reversed(order))[0],order)
            self.assertEqual(sorted(order),["0","1","2","3"])
