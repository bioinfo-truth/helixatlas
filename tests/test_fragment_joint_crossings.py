import unittest
from dataclasses import replace

from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_joint_crossings import close_crossings


class JointCrossingTests(unittest.TestCase):
    def setUp(self):
        raw,_ = sequence_fixture(58711)
        alternate = list(raw)
        for i in (200,225):
            alternate[i] = next(b for b in "ACGT" if b != raw[i])
        alternate = "".join(alternate)
        poses={"left":(170,215),"right":(140,197),"query":(174,320),"main":(130,182)}
        self.rows={name:paired(alternate if name in ("right","query") else raw,name,pos) for name,pos in poses.items()}
        self.known={name:((a-170,b-170),False) for name,(a,b) in poses.items() if name!="query"}
        self.option=dict(starts=(4,150),reversed=False)
        self.group=dict(ids=["query"],options=[self.option])
        self.left=dict(seed="left",supported=[dict(ids=["main"])],candidates=[self.group],fragment_evidence=dict(
            open_crossings=[dict(id="query",conflicts=[self.option])],
            pre_context_proofs=[dict(ids=["query"],**self.option,
                                     proofs=[dict(required=[("main",(-40,12)),("query",(4,150))])])]))
        self.right=dict(seed="right",supported=[],candidates=[self.group])

    def close(self):
        return close_crossings(self.left,self.right,self.known,self.rows,lambda x:x,38)[0]

    def test_two_observed_flanks_and_rooted_dependencies(self):
        self.assertIn("query",self.close())
        self.known.pop("main")
        self.assertNotIn("query",self.close())

    def test_distinct_placement_remains_conditional(self):
        self.right["candidates"]=[dict(ids=["query"],options=[self.option,dict(starts=(34,180),reversed=False)])]
        self.assertNotIn("query",self.close())

    def test_one_flank_is_insufficient(self):
        r=self.rows["right"]
        self.rows["right"]=replace(r,r1=("T" if r.r1[59]!="T" else "A").join((r.r1[:59],r.r1[60:])))
        self.assertNotIn("query",self.close())

    def test_quality_inside_divergent_run(self):
        q=self.rows["query"]; at=36
        changed=q.r1[:at]+("A" if q.r1[at]!="A" else "G")+q.r1[at+1:]
        self.rows["query"]=replace(q,r1=changed)
        self.assertNotIn("query",self.close())
        self.rows["query"]=replace(q,r1=changed,q1=q.q1[:at]+"!"+q.q1[at+1:])
        self.assertIn("query",self.close())
