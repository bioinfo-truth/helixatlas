from __future__ import annotations

from collections import Counter
import json
import shutil
from pathlib import Path
import sys
import tempfile
import unittest

from Bio.Seq import reverse_complement

from helixatlas_sphere.local_path_shape import _assign_distinct, predict
from scripts.local_path_shape_reference import score_panel

FIXTURE = Path(__file__).parent / "fixtures/local_path_shape"
PANEL = FIXTURE / "anonymous/panel.json"
GENERATION = FIXTURE / "scoring/generation.json"


class LocalPathShapeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = {case: {arm: predict(PANEL, case, arm == "D") for arm in ("C", "D")}
                       for case in ("q17", "q29", "q43")}

    def test_independent_legal_set_and_hidden_byte_replays(self):
        report = score_panel(PANEL, GENERATION, self.results)
        self.assertFalse(report["stop_promotion"])
        self.assertEqual(report["counts_by_arm"], {
            "C": {"correct": 1, "evidence_unresolved": 2},
            "D": {"correct": 2, "evidence_unresolved": 1},
        })
        labels = report["cases"]["q29"]["hidden_replays"]
        self.assertEqual(len(labels), 2)
        self.assertNotEqual(labels[0]["hidden_structure"], labels[1]["hidden_structure"])
        self.assertEqual(labels[0]["reconstructed_fastq_sha256"], labels[1]["reconstructed_fastq_sha256"])
        self.assertTrue(report["cases"]["q29"]["equal_quality_and_coverage"])
        self.assertTrue(report["cases"]["q43"]["equal_quality_and_coverage"])
        self.assertFalse(report["cases"]["q17"]["equal_quality_and_coverage"])

    def test_shared_geometry_and_actual_cross_region_exclusion(self):
        c, d = (self.results["q17"][arm] for arm in ("C", "D"))
        shared, = set(c["retained"]) - set(d["retained"])
        excluded = next(row for row in d["candidates"] if row["id"] == shared)
        self.assertEqual(excluded["exclusions"], ["cross_region_trace_capacity"])
        self.assertEqual(excluded["base"]["exclusions"], [])
        deficiency = excluded["shape"]["deficiency"]
        self.assertEqual(len(deficiency["fragment_ids"]), 2)
        self.assertEqual(len(deficiency["slots"]), 1)
        self.assertEqual(deficiency["slots"][0][2:], (125, 335))
        self.assertEqual(len(d["input_ordinals"]), 12)
        self.assertEqual(sum(map(len, d["input_ordinals"].values())), 13)
        for evidence in excluded["shape"]["support"]:
            self.assertEqual(evidence["molecule_count"], len({row["fragment_id"] for row in evidence["sources"]}))
            for row in evidence["sources"]:
                for allele, source in zip(evidence["ordered_alleles"], row["sources"], strict=True):
                    read = d["raw_reads"][source["read_index"]]
                    self.assertEqual(read["fragment_id"], row["fragment_id"])
                    start, end = source["original_interval"]
                    literal = read["sequence"][start:end]
                    self.assertEqual(allele, literal if source["strand"] == "+" else reverse_complement(literal))
        chosen = next(row for row in d["candidates"] if row["id"] in d["retained"])
        self.assertTrue(any(row["unobserved_edge_offsets"] for row in chosen["paths"]))
        windows = chosen["base"]["window"]["initial_windows"]
        self.assertTrue(windows)
        self.assertTrue(all(alt["reachable_path_interval"] == [35, 560]
                            for window in windows for alt in window["alternatives"]))

    def test_155_regression_uses_full_fragment_span_without_shape(self):
        c, d = (self.results["q43"][arm] for arm in ("C", "D"))
        self.assertEqual(c["retained"], d["retained"])
        self.assertEqual(c["candidates"], d["candidates"])
        self.assertEqual(d["work"]["candidates_expanded"], 6)
        row, = [row for row in d["candidates"] if not row["exclusions"]]
        self.assertEqual(row["structure"], {"turns": 2, "exit": "A"})
        self.assertEqual(sorted(pair["implied_span_bp"] for f in row["base"]["fragments"]
                                for pair in f["placement_pairs"] if not pair["exclusions"]), [192, 869])

    def test_anonymous_only_entry_is_invariant_to_case_name_and_panel_order(self):
        with tempfile.TemporaryDirectory(dir=Path.cwd() / "results") as directory:
            isolated = Path(directory) / "anonymous"
            shutil.copytree(PANEL.parent, isolated)
            panel = isolated / PANEL.name
            config = json.loads(panel.read_text()) | {"cases": ["q43", "q17", "z29"]}
            panel.write_text(json.dumps(config))
            (isolated / "q29.json").rename(isolated / "z29.json")
            report = predict(panel, "z29", True)
            self.assertEqual(report, self.results["q29"]["D"] | {"case": "z29"})

    def test_candidate_limit_does_not_return_partial_unique_call(self):
        with tempfile.TemporaryDirectory(dir=Path.cwd() / "results") as directory:
            copy = Path(directory)
            config = json.loads(PANEL.read_text()) | {"max_candidates": 3}
            (copy / "panel.json").write_text(json.dumps(config))
            (copy / "q17.json").write_bytes(PANEL.with_name("q17.json").read_bytes())
            result = predict(copy / "panel.json", "q17", True)
        self.assertEqual(result["status"], "resource_unresolved")
        self.assertEqual(result["registered_candidates"], 4)
        self.assertEqual(result["work"]["candidates_expanded"], 0)

    def test_distinct_molecule_assignment_retains_slot_alternatives(self):
        report = _assign_distinct({"a": {1, 2}, "b": {1}}, Counter(), "checks")
        self.assertEqual(report["witness"], {"a": 2, "b": 1})
        report = _assign_distinct({"a": {1, 2}, "b": {1}, "c": {2}}, Counter(), "checks")
        self.assertEqual(report["deficiency"], {"fragment_ids": ["a", "b", "c"], "slots": [1, 2]})

    @unittest.skipUnless(sys.platform == "linux", "resource runner uses Linux wait4 and affinity")
    def test_guard_classifies_wall_and_virtual_memory_limits(self):
        import os
        import resource

        from scripts.measure_local_path_shape import _measure

        with tempfile.TemporaryDirectory(dir=Path.cwd() / "results") as directory:
            path = Path(directory)
            cpu = min(os.sched_getaffinity(0))
            clock = _measure([sys.executable, "-c", "import time; time.sleep(5)"],
                             path / "clk.out", path / "clk.err", cpu, wall_limit=0.15)
            limit = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss + 64 * 1024
            memory = _measure([sys.executable, "-c", f"bytearray({2 * limit * 1024})"],
                              path / "mem.out", path / "mem.err", cpu, rss_limit=limit)
        self.assertEqual(clock["limit"], "wall_clock")
        self.assertEqual(memory["limit"], "address_space")


if __name__ == "__main__":
    unittest.main()
