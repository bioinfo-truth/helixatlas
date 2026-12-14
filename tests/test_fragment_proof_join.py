from collections import defaultdict
from itertools import product
from random import Random
import unittest

from scripts.fragment_growth_engine import Anchor, Layout, Proof
from scripts.fragment_proof_family import indexed_parent_sources
from scripts.fragment_proof_join import join_proofs, layer_sources


def exhaustive(child, depth, ambiguous, left, right, proofs):
    accepted = {}
    for a, b in product(left, right):
        pools = [proofs[w.parent].values() if w.parent is not None else (None,) for w in (a, b)]
        for p, q in product(*pools):
            parents = [v for v in (p, q) if v is not None]
            if max((v.depth for v in parents), default=0) + 1 != depth:
                continue
            members = {z for v in parents for z in v.layout_choices}
            owners = {z.molecule for z in members}
            if child.molecule in owners or len(members) != len(owners):
                continue
            choices = tuple(sorted(members | {child}))
            key = frozenset(z for z in choices if z.molecule in ambiguous)
            if any(k <= key for k in proofs.get(child, ())):
                continue
            if not any(k <= key for k in accepted):
                accepted = {k: v for k, v in accepted.items() if not key < k}
                sources = {(w.parent, v.layout_choices) for w, v in ((a,p), (b,q)) if v is not None}
                accepted[key] = Proof(depth, choices, (a,b), tuple(sorted(sources)))
    return accepted


def anchor(parent, mate):
    return Anchor(parent, mate, 0, (0, 4))


class ProofJoinTests(unittest.TestCase):
    def check(self, child, depth, ambiguous, left, right, proofs):
        expected = exhaustive(child, depth, ambiguous, left, right, proofs)
        recent = {parent: {k:v for k,v in choices.items() if v.depth == depth-1}
                  for parent, choices in proofs.items()}
        recent = {parent: choices for parent, choices in recent.items() if choices}
        if depth == 1:
            recent[None] = {}
        spend = lambda: None
        for factored in (False, True):
            sources = layer_sources(proofs, recent, spend)
            parent_index = indexed_parent_sources(proofs, recent, sources, spend) if factored else None
            result = join_proofs(child, depth, ambiguous, left, right, proofs.get(child, ()),
                                 recent, sources, spend, factor_families=factored, parent_index=parent_index)
            self.assertEqual(list(result.items()), list(expected.items()))
        return result

    def test_random_families_keep_exact_witness_and_order(self):
        rng = Random(713917)
        child = Layout('child', (1,4))
        parents = [Layout(f'w{i}', (i, i+3)) for i in range(6)]
        owners = ['A','B','C','D']
        anchors = [anchor(p, m) for p in parents for m in (0,1)] + [anchor(None,0)]
        for _ in range(400):
            depth = rng.randrange(1,5)
            amb = set(owners) | set(rng.sample([p.molecule for p in parents]+['child'],3))
            proofs = {parent: {} for parent in parents}
            for parent in parents:
                for _ in range(7):
                    choices = {parent}
                    for owner in rng.sample(owners,rng.randrange(4)):
                        pos=rng.randrange(2)
                        choices.add(Layout(owner,(pos,pos+3)))
                    if rng.randrange(5)==0:
                        choices.add(child)
                    key = frozenset(z for z in choices if z.molecule in amb)
                    if depth>1:
                        proofs[parent][key] = Proof(rng.randrange(1,depth),tuple(sorted(choices)),(),())
            left,right=[rng.sample(anchors,rng.randrange(1,7)) for _ in (0,1)]
            self.check(child,depth,amb,left,right,proofs)
            if depth > 1:
                prior = exhaustive(child, depth, amb, left, right, proofs)
                proofs[child] = dict(list(prior.items())[::2])
                self.check(child,depth,amb,left,right,proofs)

    def test_conflicts_cycles_stable_ancestry_and_incomparable_explanations(self):
        child = Layout('child',(0,4))
        a,b = [Layout(name,(1,5)) for name in ('left','right')]
        x,y = [Layout('repeat',(i,i+4)) for i in (2,3)]
        amb = {'repeat'}
        proofs = defaultdict(dict)
        for parent in (a,b):
            for position in (x,y):
                proofs[parent][frozenset((position,))] = Proof(1,(parent,position),(),())
        left,right=[anchor(a,0),anchor(a,1)],[anchor(b,0)]
        self.assertEqual(len(self.check(child,2,amb,left,right,proofs)),2)
        proofs[a][frozenset((x,))] = Proof(1,(a,x,child),(),())
        self.assertEqual(set(self.check(child,2,amb,left,right,proofs)),{frozenset((y,))})
        proofs[child][frozenset((y,))] = Proof(1,(child,y),(),())
        self.assertFalse(self.check(child,2,amb,left,right,proofs))


    def test_families_filter_many_upstream_proofs_before_join(self):
        child = Layout("child", (0, 4))
        a, b = (Layout(owner, (1, 5)) for owner in ("left", "right"))
        options = [Layout(f"w{i}", (0, 3)) for i in range(25)]
        ambiguous = {x.molecule for x in (child, *options)}
        proofs = defaultdict(dict)
        for i, x in enumerate(options):
            for parent in (a, b):
                choices = (parent, x, child) if i == 24 else (parent, x)
                proofs[parent][frozenset((x,))] = Proof(1, choices, (), ())
            if i % 2 == 0:
                proofs[child][frozenset((child, x))] = Proof(1, (child, x), (), ())
        result = self.check(child, 2, ambiguous, [anchor(a,0)], [anchor(b,1)], proofs)
        self.assertEqual(len(result), 12)
