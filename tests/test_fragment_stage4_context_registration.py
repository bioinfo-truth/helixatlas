import unittest
from scripts.fragment_context_morphology_synthetic import paired
from scripts.fragment_stage4_join import join
from scripts.fragment_stage4_join import start_evidence, phase_evidence
from scripts.fragment_seed_link_context import matching_seed_interval, unlinked_seed_branches

def local(name, poses):
    return dict(seed=name,seed_insert=200,status="bounded_complete",
        supported=[dict(ids=[n],options=[dict(starts=starts,reversed=False)]) for n,starts in poses.items() if n!=name],
        explanations=[dict(placements=list(poses.items()))])

class ConflictingWindowTests(unittest.TestCase):
    def setUp(self):
        self.a="A"*650
        self.g=self.a[:70]+"G"+self.a[71:]
        self.shared={"s1":(250,300),"s2":(271,321)}
        self.left={"left":(0,50),"left2":(1,51),**self.shared}
        self.right={"right":(0,50),"right2":(1,51),**self.shared}
        self.rows={n:paired(self.a,n,pos) for n,pos in self.left.items()}
        self.rows.update({n:paired(self.g,n,pos) for n,pos in self.right.items() if n not in self.shared})
    def compare(self):
        return join(local("left",self.left),local("right",self.right),self.rows,require_context_agreement=True)
    def test_real_difference_stays_conditional(self):
        old=join(local("left",self.left),local("right",self.right),self.rows)
        self.assertEqual(old["frames"],[(0,False)])
        r=self.compare()
        self.assertFalse(r["frames"])
        self.assertFalse(r["allocations"])
        self.assertEqual(r["conditional_frames"],[(0,False)])
        self.assertEqual(r["possible_relations"],["shared_locus","distinct_occurrences"])
        reg,=r["conditional_registrations"]
        self.assertEqual(reg["shared_ids"],["s1","s2"])
        self.assertEqual(set(reg["left_owners"]),set(self.left))
        self.assertEqual(set(reg["right_owners"]),set(self.right))
        conflict,=reg["conflicts"]
        self.assertEqual(conflict["site"],70)
        self.assertEqual(conflict["left_starts"],{"A":[(0,50),(1,51)]})
        self.assertEqual(conflict["right_starts"],{"G":[(0,50),(1,51)]})
    def test_independent_starts_can_reconcile(self):
        for n,pos in [("g1",(2,52)),("g2",(3,53))]:
            self.left[n]=pos
            self.rows[n]=paired(self.g,n,pos)
        self.assertEqual(self.compare()["frames"],[(0,False)])
    def test_duplicate_start_does_not_confirm_a_conflict(self):
        self.right["right2"]=(0,50)
        self.rows["right2"]=paired(self.g,"right2",(0,50))
        self.assertEqual(self.compare()["frames"],[(0,False)])
    def test_conflict_alongside_matching_alternative_keeps_both(self):
        right=local("right",self.right)
        for support in right["supported"]:
            if support["ids"]==["right2"]:
                support["options"].append(dict(starts=(200,250),reversed=False))
        right["explanations"].append(dict(placements=list((self.right|{"right2":(200,250)}).items())))
        r=join(local("left",self.left),right,self.rows,require_context_agreement=True)
        self.assertFalse(r["frames"])
        self.assertEqual(len(r["compatible_allocations"]),1)
        self.assertEqual(len(r["conditional_registrations"]),1)

class ReciprocalSeedPlacementTests(unittest.TestCase):
    def test_symmetric_certificate_survives_extra_depth_and_preserves_alternatives(self):
        shared = {"u":(10,60), "v":(20,70)}
        left = {"a":(0,50), **shared}
        right = {"b":(0,50), **shared}
        rows = {n:paired("A"*650, n, pos) for n,pos in (left|right).items()}
        def compare():
            return join(local("a",left),local("b",right),rows,require_reciprocal_seed_placements=True)
        for i in range(8):
            name = f"repeat{i}"
            left[name] = right[name] = shared["u"]
            rows[name] = paired("A"*650,name,left[name])
        first = compare()
        reg, = first["conditional_registrations"]
        self.assertEqual(reg["seeds_missing_from_opposite_window"], ["a","b"])
        self.assertEqual(reg["distinct_paired_starts"], 2)
        self.assertEqual(len(reg["shared_ids"]), 10)
        self.assertEqual(first["possible_relations"], ["shared_locus","distinct_occurrences"])
        self.assertFalse(first["frames"])
        right["a"] = left["a"]
        reg, = compare()["conditional_registrations"]
        self.assertEqual(reg["seeds_missing_from_opposite_window"], ["b"])
        left["b"] = right["b"]
        result = compare()
        self.assertEqual(result["frames"], [(0,False)])
        self.assertEqual(set(result["allocations"][0]["owners"]), set(rows))


class SeedBranchLinkageTests(unittest.TestCase):
    def setUp(self):
        self.template = "A" * 700
        self.alternative = self.template[:140] + "C" + self.template[141:]
        starts = {"left": (0, 20), "left2": (1, 11), "right": (220, 255),
                  "alt1": (0, 230), "alt2": (2, 232)}
        self.poses = {name:(value, False) for name, value in starts.items()}
        self.rows = {name:paired(self.alternative if name.startswith("alt") else self.template, name, value)
                     for name, value in starts.items()}

    def check_links(self, seeds=("left", "right")):
        counts, _ = start_evidence(self.poses, self.rows)
        return unlinked_seed_branches(seeds, self.poses, self.rows, counts,
                                      phase_evidence(self.poses, self.rows), 38)

    def test_preserves_all_linked_alternative_witnesses(self):
        self.poses["duplicate"] = self.poses["alt1"]
        self.rows["duplicate"] = paired(self.alternative, "duplicate", self.poses["alt1"][0])
        report, = self.check_links()
        self.assertEqual((report["site"], report["source_seed"], report["seed_base"]), (140, "left", "A"))
        self.assertEqual(report["local_paired_starts"]["C"], [(0, 230), (2, 232)])
        links = report["alternative_bridges"]["C"]
        self.assertEqual({n for row in links for n in row["ids"]}, {"alt1", "alt2", "duplicate"})
        self.assertTrue(all(y-x == 38 and x >= 220 for x,y in (row["target_interval"] for row in links)))
        self.assertEqual(self.check_links(("right", "left")), [report])

    def test_one_observed_source_bridge_reopens_the_frame(self):
        self.poses["link"] = ((3, 235), False)
        self.rows["link"] = paired(self.template, "link", (3, 235))
        self.assertEqual(self.check_links(), [])

    def test_missing_or_duplicate_start_cannot_implicate_an_alternative(self):
        self.poses["alt2"] = self.poses["alt1"]
        self.rows["alt2"] = paired(self.alternative, "alt2", self.poses["alt1"][0])
        self.assertEqual(self.check_links(), [])

    def test_low_quality_and_unsequenced_gaps_break_opposite_seed_witness(self):
        seed = {i:"A" for i in range(40)}
        calls = {i:("A", 30) for i in seed}
        calls[20] = ("A", 10)
        self.assertIsNone(matching_seed_interval(calls, seed, 38))
        del calls[20]
        self.assertIsNone(matching_seed_interval(calls, seed, 38))
        calls[20] = ("A", 20)
        self.assertEqual(matching_seed_interval(calls, seed, 38), (0, 38))


if __name__=="__main__":unittest.main()
