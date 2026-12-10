from __future__ import annotations

from collections import Counter
import gzip
from hashlib import sha256
import json
import unittest

from scripts.check_local_path_shape_capacity import FIXTURE, GENERATION, PANEL, compare_capacities
from scripts.local_path_shape_reference import score_panel


class LocalPathShapeCapacityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with gzip.open(FIXTURE.parents[2] / "results/issue-157-predictions.json.gz", "rt") as stream:
            cls.archive = json.load(stream)

    def _check_case(self, case_id, expected, structure_key):
        results = compare_capacities(case_id)
        strict = results["one-per-slot"]
        relaxed = results["unlimited"]
        for result, target in zip((strict, relaxed), expected, strict=True):
            scoring = result["reference"]
            self.assertFalse(scoring["stop_promotion"])
            checked = scoring["cases"][case_id]
            for arm, key, retained in zip(("C", "D"), ("base_compatible", "legal"), target, strict=True):
                prediction = result["predictions"][arm]
                structures = {row["id"]: structure_key(row["structure"])
                              for row in prediction["candidates"]}
                self.assertEqual(set(prediction["retained"]), set(checked[key]))
                self.assertEqual({structures[candidate] for candidate in checked[key]}, retained)
                self.assertEqual(checked["input_ordinals"], prediction["input_ordinals"])
            c, d = (result["predictions"][arm] for arm in ("C", "D"))
            self.assertEqual(c["work"]["shape_placement_checks"], 0)
            self.assertTrue(all(row["shape"] is None for row in c["candidates"]))
            self.assertEqual(d["work"]["shape_placement_checks"] > 0, case_id != "q43")
        self.assertEqual(strict["reference"]["panel_sha256"], relaxed["reference"]["panel_sha256"])
        self.assertEqual(strict["reference"]["cases"][case_id]["anonymous_sha256"],
                         relaxed["reference"]["cases"][case_id]["anonymous_sha256"])
        for arm in ("C", "D"):
            before, after = (result["predictions"][arm] for result in (strict, relaxed))
            legacy = {key: value for key, value in before.items() if key != "sampling_capacity"}
            digests = [sha256(json.dumps(row, sort_keys=True).encode()).hexdigest()
                       for row in (legacy, self.archive[case_id][arm])]
            self.assertEqual(*digests)
            for key in ("seed", "regions", "flow", "raw_reads", "input_ordinals", "registered_candidates"):
                self.assertEqual(before[key], after[key])
            for a, b in zip(before["candidates"], after["candidates"], strict=True):
                for key in ("id", "paths", "structure"):
                    self.assertEqual(a[key], b[key])
                for key in ("fragments", "window"):
                    self.assertEqual(a["base"][key], b["base"][key])
                self.assertEqual([row["slot_options"] for row in a["base"]["local_flow"]],
                                 [row["slot_options"] for row in b["base"]["local_flow"]])
                if a["shape"] is not None:
                    for key in ("slot_options", "support"):
                        self.assertEqual(a["shape"][key], b["shape"][key])
        return strict, relaxed

    def test_q17_capacity_and_physical_molecule_replay(self):
        strict, relaxed = self._check_case(
            "q17", (({1, 2}, {2}), ({1, 2}, {1, 2})), lambda s: s["phase_copies"][0][0],
        )
        for mode, result in (("one-per-slot", strict), ("unlimited", relaxed)):
            d = result["predictions"]["D"]
            replayed, = [fragment for fragment, ordinals in d["input_ordinals"].items() if len(ordinals) > 1]
            self.assertEqual(d["input_ordinals"][replayed], [1, 12])
            self.assertEqual(len(d["raw_reads"]), 24)
            self.assertEqual(Counter(row["fragment_id"] for row in d["raw_reads"])[replayed], 2)
            candidate = next(row for row in d["candidates"] if row["structure"]["phase_copies"][0][0] == 1)
            trace = candidate["shape"]
            checked = result["reference"]["cases"]["q17"]["candidates"][candidate["id"]]
            self.assertEqual(len(trace["slot_options"]), 10)
            self.assertNotIn(replayed, trace["slot_options"])
            for flow in candidate["base"]["local_flow"]:
                self.assertEqual(flow["witness"].keys(), d["input_ordinals"].keys())
            for support in trace["support"]:
                self.assertEqual(support["molecule_count"],
                                 sum(len(row["fragment_ids"]) for row in support["start_distribution"]))
                self.assertEqual(support["distinct_start_count"], len(support["start_distribution"]))
            if mode == "one-per-slot":
                self.assertEqual(candidate["exclusions"], ["cross_region_trace_capacity"])
                for conflict in (trace["deficiency"], checked["joint_conflict"]):
                    self.assertEqual(len(conflict["fragment_ids"]), 2)
                    slot, = conflict["slots"]
                    self.assertEqual(slot[2:], (125, 335))
                    self.assertTrue(all(trace["slot_options"][f] == [slot] for f in conflict["fragment_ids"]))
            else:
                self.assertEqual(candidate["exclusions"], [])
                self.assertTrue(all(len(set(flow["witness"].values())) < len(flow["witness"])
                                    for flow in candidate["base"]["local_flow"]))
                self.assertLess(len(set(trace["witness"].values())), len(trace["witness"]))
        mismatched = score_panel(PANEL, GENERATION, {"q17": strict["predictions"]},
                                 sampling_capacity="unlimited", case_id="q17")
        self.assertTrue(mismatched["stop_promotion"])
        self.assertIn({"arm": "C", "reason": "sampling_capacity_mismatch"},
                      mismatched["cases"]["q17"]["counterexamples"])

    def test_q29_equivalent_explanations(self):
        results = self._check_case("q29", (({1, 2}, {1, 2}),) * 2, lambda s: s["phase_copies"][0][0])
        for result in results:
            one, two = result["reference"]["cases"]["q29"]["hidden_replays"]
            self.assertNotEqual(one["hidden_structure"], two["hidden_structure"])
            self.assertEqual(one["reconstructed_fastq_sha256"], two["reconstructed_fastq_sha256"])

    def test_q43_preserves_full_pair_geometry(self):
        results = self._check_case("q43", (({(2, "A")}, {(2, "A")}),) * 2,
                                   lambda s: (s["turns"], s["exit"]))
        for result in results:
            checked = result["reference"]["cases"]["q43"]["candidates"]
            for arm in ("C", "D"):
                for row in result["predictions"][arm]["candidates"]:
                    if row["exclusions"]:
                        rejected, = checked[row["id"]]["rejected_pair_placements"].values()
                        pair, = rejected
                        turns, exit_id = row["structure"]["turns"], row["structure"]["exit"]
                        self.assertEqual(pair["span_bp"], {1: 640, 2: 869, 3: 1098}[turns])
                        reasons = {"library_orientation"} if exit_id == "B" else set()
                        if turns != 2:
                            reasons.add("observed_span_bp")
                        self.assertEqual(set(pair["exclusions"]), reasons)


if __name__ == "__main__":
    unittest.main()
