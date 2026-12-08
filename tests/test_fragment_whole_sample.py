import gzip
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from scripts.fragment_whole_runstate import checkpoint, digest, locked, pack, scientific, write_json
from scripts.fragment_whole_sample import DEFAULTS, enroll, finish_report, samples_from


class WholeSampleCheckpointTests(unittest.TestCase):
    def test_refuses_changed_or_misbound_unit(self):
        with tempfile.TemporaryDirectory() as store:
            folder=Path(store)
            payload=folder/"science.json.gz"
            payload.write_bytes(b"saved")
            (folder/"receipt.json").write_text(json.dumps({"identity":"sample:A",
                "artifacts":{payload.name:digest(payload)}}))
            self.assertIsNotNone(checkpoint(folder,"sample:A"))
            with self.assertRaisesRegex(ValueError,"different inputs"):
                checkpoint(folder,"sample:B")
            payload.write_bytes(b"other")
            with self.assertRaisesRegex(ValueError,"Corrupt"):
                checkpoint(folder,"sample:A")

    def test_duplicate_sample_and_conflicting_writer(self):
        with tempfile.TemporaryDirectory() as store:
            f=Path(store)
            for n in ("r1","r2"):
                (f/n).touch()
            s={"id":"s","r1":"r1","r2":"r2","minimum_insert":150,"maximum_insert":301}
            p=f/"batch.json"
            p.write_text(json.dumps({"samples":[s,s]}))
            with self.assertRaisesRegex(ValueError,"duplicate"):
                list(samples_from(p))
            with locked(f):
                with self.assertRaisesRegex(RuntimeError,"owns"):
                    with locked(f):
                        self.fail("concurrent writer acquired exclusive lock")

    def test_science_retains_status_work_and_evidence(self):
        x={"work":{"search_seconds":1.2,"placements":4},"status":"resource_unresolved","ids":["q"]}
        self.assertEqual(scientific(x),{"work":{"placements":4},"status":"resource_unresolved","ids":["q"]})

    def test_completed_report_with_unordered_pair_reopens_identically(self):
        with tempfile.TemporaryDirectory() as store:
            root = Path(store)
            execution = {"wall_seconds": 1, "sampled_tree_peak_bytes": 2, "limit": None}
            def bundle(stage, key, result):
                folder = root / stage / key
                folder.mkdir(parents=True)
                science = folder / "science.json.gz"
                pack(science, result)
                write_json(folder/"receipt.json", {
                    "execution": execution, "artifacts": {science.name: digest(science)}})
                return folder
            nomination = bundle("nominate", "all", {})
            write_json(nomination/"receipt.json", {"execution": execution,
                       "artifacts": {"nominations.jsonl.gz": "test-ledger"}})
            names = ("seed-a", "seed-b")
            seeds = {n:bundle("seed", n, {"task": {"status":"resource_unresolved", "window":None}})
                     for n in names}
            pair = bundle("join", "pair", {"status": "local_incomplete", "frames":[]})
            args = (root, {"id":"s", "minimum_insert":150, "maximum_insert":301},
                    {"counts":{"input_pairs":2,"analysis_ready":2}, "inputs":[{"sha256":"raw"}]},
                    {"scheduled":{}, "scheduled_seeds":0, "groups_enumerated":2, "eligible_groups":2},
                    seeds, {names:[]}, {names:pair},
                    {"implementation":"test", "settings":{}, "calibration_sha256":None})
            first = finish_report(*args)
            self.assertEqual(finish_report(*args), first)

    def test_streaming_selector_can_readmit_evicted_structure(self):
        rows=[]
        for i,(key,rank) in enumerate([("a",10),("b",9),("c",8),("a",1),("d",15)]):
            rows.append(dict(task_id=str(i),seed=f"s{i}",structure_key=key,ordinary_rank=rank,
                             status="eligible",physical_members=1,eligible_members=1,
                             strata=["ordinary"],morphology_status="not_examined"))
        for stream in (rows, list(reversed(rows))):
            with tempfile.TemporaryDirectory() as store, patch(
                    "scripts.fragment_whole_inference.iter_seed_tasks",return_value=iter(stream)):
                f=Path(store)
                result=enroll(None,None,DEFAULTS | {"ordinary":2},f)
                self.assertEqual(set(result["scheduled"]),{"s2","s3"})
                self.assertEqual(result["groups_enumerated"],5)
                self.assertEqual(result["physical_members"],5)
                with gzip.open(f/"nominations.jsonl.gz","rt") as ledger:
                    self.assertEqual([json.loads(x) for x in ledger],stream)
