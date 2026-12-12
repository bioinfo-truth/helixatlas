import tempfile
import unittest
from pathlib import Path

from scripts.fragment_whole_grade import Physical, absolute_phase, longest_common_interval, map_physical, phase_checks, sealed_report, strict_pair
from helixatlas_path.solver import PairObservation
from scripts.fragment_whole_runstate import write_json


def rows(origin, length=192, reverse=False):
    first=origin-149 if reverse else origin
    second=first-(length-150) if reverse else first+(length-150)
    def sam(flag,pos,tlen,mate):
        return ["physical",str(flag),"member|2",str(pos),"60","150M","=",str(mate),str(tlen),"A"*150,"I"*150]
    return [sam(83 if reverse else 99,first,-length if reverse else length,second),
            sam(163 if reverse else 147,second,length if reverse else -length,first)]


class WholeGradeTests(unittest.TestCase):
    def test_strict_mapper_reasons_and_reversed_phase_coordinates(self):
        sam=rows(1000,reverse=True)
        pose,issues=strict_pair(sam)
        self.assertEqual(issues,[])
        phase=dict(sites=[-3,15],options=[dict(paths=[["A","C"],["G","T"]],contradicted_by=[])])
        self.assertEqual(absolute_phase(pose,phase),("member|2",[985,1003],[["AC","GT"]]))
        sam[0][4]="0";sam[1][5]="148M2S"
        self.assertEqual(strict_pair(sam),(None,["mapq_below_30","not_two_full_150M"]))

    def test_joint_witness_requires_matching_physical_placement_and_both_alleles(self):
        pos={name:strict_pair(rows(100))[0] for name in ("left","right","bridge")}
        ph=dict(sites=[0,50],remaining=1,bridge_ids=["bridge"],options=[
            dict(paths=[["A","A"],["G","G"]],contradicted_by=[]),
            dict(paths=[["A","G"],["G","A"]],contradicted_by=["bridge"])])
        a=dict(frame=[0,False],owners={"bridge":[[0,42],False]},phases=[ph])
        item=dict(seeds=["left","right"],allocations=[a])
        self.assertEqual(phase_checks(item,dict(reference=[0,False]),pos)[0]["status"],"all_reported_bridges_reference_supported")
        a["owners"]["bridge"]=[[1,43],False]
        self.assertEqual(phase_checks(item,dict(reference=[0,False]),pos)[0]["status"],"contradicted_physical_witness")
        self.assertEqual(phase_checks(item,dict(reference=None),pos)[0]["status"],"frame_wrong_or_unresolved")

    def test_shared_molecule_roles_expand_once_per_physical_id(self):
        class Aliases(Physical):
            def ids(self,membership):return tuple(membership["ids"])
        physical=Aliases(None)
        membership={"ids":["r1","r2"]}
        tasks={n:{"status":"bounded_complete","role_memberships":{"role":membership}} for n in ("a","b")}
        phase={"bridge_ids":["role"],"physical_bridges":[membership]}
        item={"frames":[[0,False]],"allocations":[{"owners":{"role":[[0,42],False]},
            "joint_crossing_proofs":[{"id":"role"}],"phases":[phase]}]}
        out=physical.expand_join({"seeds":["a","b"]},item,tasks)
        allocation=out["allocations"][0]
        self.assertEqual(set(allocation["owners"]),{"r1","r2"})
        self.assertEqual(allocation["phases"][0]["bridge_ids"],["r1","r2"])
        self.assertEqual(allocation["joint_crossing_proofs"],[{"id":"r1"},{"id":"r2"}])

    def test_no_surviving_phase_and_multiple_surviving_phases_are_distinct(self):
        pos={name:strict_pair(rows(100))[0] for name in ("left","right")}
        phase=dict(sites=[0,50],remaining=0,bridge_ids=[],options=[])
        other=dict(phase,remaining=2,options=[
            dict(paths=[["A","A"],["G","G"]],contradicted_by=[]),
            dict(paths=[["A","G"],["G","A"]],contradicted_by=[])])
        item=dict(seeds=["left","right"],allocations=[dict(frame=[0,False],owners={},phases=[phase,other])])
        scores=phase_checks(item,dict(reference=[0,False]),pos)
        self.assertEqual([p["status"] for p in scores],["no_compatible_phase","equivalent_phases_retained"])

    def test_nearby_disjoint_calls_do_not_create_contiguous_measured_region(self):
        self.assertEqual(longest_common_interval(set(range(100)),set(range(0,100,2))),1)
        self.assertEqual(longest_common_interval(set(range(100)),set(range(17,55))),38)

    def test_mapping_input_uses_archive_order_and_original_stage4_mate_suffixes(self):
        class Index:
            def disposition(self,name):return dict(index=1,ordinal={"z":1,"a":2}[name])
            def get(self,name):return PairObservation(name,"A"*150,"T"*150,"I"*150,"I"*150)
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            positions,reasons=map_physical(Index(),{"z","a"},root/"unused-reference",Path("/usr/bin/true"),root)
            self.assertFalse(positions)
            self.assertEqual(set(reasons),{"z","a"})
            for mate in (1,2):
                text=(root/f"queries-{mate}.fastq").read_text().splitlines()
                self.assertEqual(text[::4],[f"@z/{mate}",f"@a/{mate}"])

    def test_incomplete_or_missing_batch_refuses_grading(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)
            write_json(p/"batch-state.json",dict(status="interrupted",complete=[]))
            with self.assertRaisesRegex(ValueError,"completed, sealed"):
                sealed_report(p/"sample")
