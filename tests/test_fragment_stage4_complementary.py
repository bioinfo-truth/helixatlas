"""Exercise the join boundary when each certified window resolves only one branch."""
import unittest

from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_stage4_join import join


class ComplementaryPhaseTests(unittest.TestCase):
    def test_two_windows_each_contribute_a_confirmed_branch(self):
        source,_=sequence_fixture(58711)
        original=source[:150]+"A"+source[151:450]+"A"+source[451:]
        other=original[:150]+"G"+original[151:450]+"G"+original[451:]
        poses={"center_1":(200,280),"center_2":(202,271),"bridge":(139,377)}
        ids_left={"center_1","center_2","bridge"}
        ids_right={"center_1","center_2"}
        for allele in ("a","g"):
            for i,p in enumerate(((140,210),(145,225),(270,360),(295,380))):
                n=f"{allele}{i}"
                poses[n]=p
                (ids_left if i<2 else ids_right).add(n)
        rows={n:paired(other if n.startswith("g") or n=="bridge" else original,n,p) for n,p in poses.items()}

        def window(seed,ids):
            origin=poses[seed][0]
            local={n:tuple(i-origin for i in poses[n]) for n in ids}
            return dict(seed=seed,seed_insert=150+local[seed][1],status="bounded_complete",
                        explanations=[dict(placements=sorted(local.items()))],
                        supported=[dict(ids=[n],options=[dict(starts=p,reversed=False)]) for n,p in local.items() if n!=seed])

        left=window("a0",ids_left)
        right=window("a2",ids_right)
        for w in (left,right):
            self.assertEqual(join(w,w,rows)["allocations"][0]["phases"],[])
        phase,=join(left,right,rows)["allocations"][0]["phases"]
        self.assertEqual(phase["remaining"],1)
        self.assertEqual(phase["bridge_ids"],["bridge"])
        hidden=window("a0",ids_left-{"bridge"})
        phase,=join(hidden,right,rows)["allocations"][0]["phases"]
        self.assertEqual(phase["remaining"],2)
