import unittest
from itertools import product

from scripts.fragment_context_morphology_synthetic import paired
from scripts.fragment_stage4_join import join, proposed_frame, transform
from scripts.fragment_stage4_score import reference_frame, reference_pose


class WindowRegistrationTests(unittest.TestCase):
    def setUp(self):
        self.rows={n:paired("A"*600,n,(0,50)) for n in ("left","right","shared_1","shared_2")}

    def window(self, seed, alternatives):
        names=["shared_1","shared_2"]
        supported=[]
        for i,n in enumerate(names):
            starts={pair[i] for pair in alternatives}
            supported.append(dict(ids=[n],options=[dict(starts=[x,x+50],reversed=False) for x in sorted(starts)]))
        explanations=[]
        for choice in alternatives:
            placements=[(seed,(0,50))]+[(n,(x,x+50)) for n,x in zip(names,choice)]
            explanations.append(dict(placements=placements))
        return dict(seed=seed,seed_insert=200,supported=supported,explanations=explanations,status="bounded_complete")

    def test_repeat_keeps_both_possible_frames(self):
        left=self.window("left",[(10,35),(110,135)])
        right=self.window("right",[(5,30)])
        result=join(left,right,self.rows)
        self.assertEqual(result["frames"],[(5,False),(105,False)])
        self.assertTrue(all(len(c["owners"])==4 for c in result["allocations"]))
        self.assertEqual(join(left,right,self.rows,scenario_budget=1)["status"],"resource_unresolved")

    def test_inconsistent_or_single_start(self):
        left=self.window("left",[(10,35)])
        self.assertFalse(join(left,self.window("right",[(0,26)]),self.rows)["frames"])
        self.assertFalse(join(self.window("left",[(20,20)]),self.window("right",[(5,5)]),self.rows)["frames"])

    def test_mapped_reference_orientations(self):
        def record(pos,neg):
            return (["id","16" if neg else "0","contig",str(pos)],None,230)
        for a,b in product((False,True),repeat=2):
            anchor,child=record(1000,a),record(1020,b)
            frame=reference_frame(anchor,child)
            actual=transform(((0,80),False),frame)
            self.assertEqual(reference_pose(anchor,child),[list(actual[0]),actual[1]])
            self.assertEqual(list(proposed_frame(actual,((0,80),False))),frame)
