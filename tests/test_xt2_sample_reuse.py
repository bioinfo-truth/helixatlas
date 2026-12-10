"""Regression fixtures for the #145 guarded coordinate lift."""

from copy import deepcopy
import json
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from helixatlas_path import xt2_sample as xt2
from scripts import xt2_sample_reuse_audit as audit
from scripts import xt2_sample_reuse_timing as timing
from scripts.xt2_sample_contract import GAP, INSERT, MAX_PLACEMENTS, READ, SCHEMA, digest, encoded
from scripts.xt2_sample_reference import placement_scan
from scripts.xt2_sample_run import METRICS


def dna(seed, size):
    return "".join(random.Random(seed).choices("ACGT", k=size))


def rc(sequence):
    return sequence[::-1].translate(str.maketrans("ACGT", "TGCA"))


def molecule(span, identity):
    return dict(fragment_id=f"{identity:032x}", r1=span[:READ], r2=rc(span[-READ:]), q1="I" * READ, q2="I" * READ)


def ledger(limit, *, reuse):
    return xt2.CheckLedger(dict(checks=[], expansions=[], structure_checks=[], skipped=[]), limit,
                           reuse_open_witness=reuse)


class WitnessReuse(unittest.TestCase):
    def setUp(self):
        self.span = dna(145, INSERT)
        self.group, = xt2.skeletons([xt2.Fragment(**molecule(self.span, index)) for index in (1, 2)])
        self.gap = "N" * GAP
        self.own = dna(146, 13) + self.span + dna(147, 11)
        self.other = dna(148, 320)

    def check_witness(self, *, own=None, other=None, first_gap=None, missing=False, fallback=None, overflow=False):
        own = self.own if own is None else own
        other = self.other if other is None else other
        first_gap = self.gap if first_gap is None else first_gap
        tracks = {"own": own, "other": other}
        witness = {"sequence": own + first_gap + other + self.gap + own, "origin": 0}
        offsets = xt2.witness_offsets(tracks, witness)
        scanned = ledger(10, reuse=False)
        lifted = ledger(10, reuse=True)
        if not missing:
            lifted.compare(self.group, {"sequence": own, "origin": 0}, "own",
                           prototype=True, purpose="island_coordinates")
        comparison = ("one_with_repeat",)
        with patch.object(xt2, "verify_placements", wraps=xt2.verify_placements) as verifier:
            for evidence, kwargs in ((scanned, {}), (lifted, {
                "witness_source": ("own", own, other, offsets.get("own"))
            })):
                if overflow:
                    with self.assertRaisesRegex(xt2.Boundary, "placements_limit"):
                        evidence.compare(self.group, witness, *comparison, prototype=True, **kwargs)
                else:
                    evidence.compare(self.group, witness, *comparison, prototype=True, **kwargs)
            self.assertEqual(verifier.call_count, 1 + int(fallback is not None))
        expected = list(placement_scan(witness["sequence"], *self.group.pair))
        row = lifted.report["checks"][-1]
        self.assertEqual(row["placements"], expected[:MAX_PLACEMENTS])
        self.assertEqual(row["overflow"], overflow)
        self.assertEqual(row["witness_molecules"], ["0" * 31 + "1", "0" * 31 + "2"])
        plain = deepcopy(row)
        proof = plain.pop("coordinate_reuse")
        self.assertEqual(proof.get("fallback"), fallback)
        plain["method"] = "prototype"
        self.assertEqual(plain, scanned.report["checks"][-1])
        return expected

    def test_all_own_copies_and_only_forward_direction(self):
        own = self.own + self.gap + self.own
        other = rc(self.span)
        placements = self.check_witness(own=own, other=other)
        self.assertEqual(len(placements), 4)

    def test_other_island_hit_and_anchor_only_hit_fall_back(self):
        self.assertEqual(len(self.check_witness(other=self.span, fallback="other_island_anchor")), 3)
        self.assertEqual(len(self.check_witness(other=self.span[:31] + self.other,
                                                fallback="other_island_anchor")), 2)

    def test_non_n_boundary_falls_back_and_preserves_cross_boundary_hit(self):
        own = self.own + self.span[:100]
        other = self.span[100 + GAP:] + self.other
        placements = self.check_witness(own=own, other=other, first_gap=self.span[100:100 + GAP],
                                        fallback="witness_layout")
        self.assertIn([len(own) - 100, len(own) - 100 + INSERT - READ, INSERT], placements)

    def test_missing_island_scan_falls_back(self):
        self.assertEqual(len(self.check_witness(missing=True, fallback="island_scan_unavailable")), 2)

    def test_changed_geometry_requires_original_scan(self):
        original = xt2.CONFIG
        with patch.object(xt2, "CONFIG", xt2.PrototypeConfig(
                insert_center=original.insert_center, insertion_tolerance=1)):
            self.check_witness(fallback="pair_geometry")

    def test_placement_limit_keeps_same_ordered_prefix_and_overflow(self):
        own = self.gap.join([self.span] * 33)
        self.assertEqual(len(self.check_witness(own=own, overflow=True)), 66)

    def test_budget_conflicts_and_replay_through_predict(self):
        carriers = [dna(seed, 320) for seed in (145, 147)]
        rows = [molecule(carrier[start:start + INSERT], 10 * i + start)
                for i, carrier in enumerate(carriers) for start in (0, 5, 9)]
        payload = dict(schema=SCHEMA, fragments=rows)
        all_checks, _ = xt2.predict(payload, "C", reuse_open_witness=True)
        self.assertEqual(all_checks["reason"], "both_compositions_feasible")
        self.assertEqual(all_checks["work"]["coordinate_derivations"], len(rows))
        stop = all_checks["work"]["budget_used"]
        for arm in "CD":
            stable, _ = xt2.predict(payload, arm, reuse_open_witness=True)
            replay, _ = xt2.predict(dict(payload, fragments=rows[::-1] + rows[:1]), arm, reuse_open_witness=True)
            self.assertEqual(stable, replay)
            for limit in (0, 1, stop - 5, stop - 1, stop):
                scan, _ = xt2.predict(payload, arm, max_checks=limit)
                reuse, _ = xt2.predict(payload, arm, max_checks=limit, reuse_open_witness=True)
                for key in ("status", "reason", "domains", "possible_label_changing_unprocessed", "source_ledger",
                            "hypotheses", "paths"):
                    self.assertEqual(scan[key], reuse[key], (arm, limit, key))
                self.assertEqual(scan["work"]["budget_used"], reuse["work"]["budget_used"])
            for faulty, message in ((rows + [dict(rows[0], r2="A" * READ)], "conflicting fragment replay"),
                                    ([dict(rows[0], r2="A" * READ)], "paired overlap conflict")):
                for reuse in (False, True):
                    with self.assertRaisesRegex(ValueError, message):
                        xt2.predict(dict(payload, fragments=faulty), arm, reuse_open_witness=reuse)


class PublicReuseAcceptance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan = timing.load_plan()
        cls.report = audit.correct(cls.plan)
        if not cls.report.get("passed"):
            raise AssertionError(cls.report)
        cls.predictions = {}
        for sample in cls.plan["samples"]:
            payload = audit.read_case(sample)
            for arm in "CD":
                for mode in ("scan", "reuse"):
                    prediction, _ = xt2.predict(payload, arm, reuse_open_witness=mode == "reuse")
                    cls.predictions[sample["number"], arm, mode] = prediction
        cls.payload = audit.read_case(cls.plan["samples"][0])

    def test_correctness_gate_rejects_incomplete_or_unbound_evidence_before_start(self):
        with TemporaryDirectory() as directory:
            evidence = Path(directory, "evidence.json")
            output = Path(directory, "batch")
            with (patch.object(timing, "EVIDENCE", evidence), patch.object(timing, "OUTPUT", output),
                  patch.object(timing.subprocess, "check_output", side_effect=lambda command, **_:
                               "head" if command[-1] == "HEAD" else b""),
                  patch.object(timing.subprocess, "run"),
                  patch.object(timing, "runtime_versions", side_effect=AssertionError("started timing setup")),
                  patch.object(timing, "run_case") as worker):
                evidence.write_bytes(encoded(self.report))
                self.assertEqual(timing.check_correctness(self.plan), digest(evidence.read_bytes()))
                for mutation, field in (
                    ("bare_cells", "input_sha256"), ("wrong_input", "input_sha256"),
                    ("missing", "molecules"), ("empty", "molecules"), ("short", "molecules"),
                    ("duplicate", "molecules"), ("changed_proof", "derivations"),
                    ("offset_bool", "derivations"), ("geometry_float", "geometry"),
                    ("limit_float", "placement_limit"), ("scope_float", "sample"), ("passed_int", "passed"),
                    ("wrong_plan", "plan_sha256"), ("wrong_method", "method_sha256"),
                ):
                    with self.subTest(mutation=mutation):
                        report = deepcopy(self.report)
                        case = report["cases"][0]
                        if mutation == "bare_cells":
                            report["cases"] = [{key: row[key] for key in ("sample", "arm")} for row in report["cases"]]
                        elif mutation == "wrong_input":
                            case["input_sha256"] = report["cases"][2]["input_sha256"]
                        elif mutation == "missing":
                            del case["molecules"]
                        elif mutation == "empty":
                            case["molecules"] = []
                        elif mutation == "short":
                            case["molecules"].pop()
                        elif mutation == "duplicate":
                            case["molecules"][-1] = case["molecules"][0]
                        elif mutation == "changed_proof":
                            case["derivations"][0]["coordinate_reuse"]["offsets"][0] += 1
                        elif mutation == "offset_bool":
                            case["derivations"][0]["coordinate_reuse"]["offsets"][0] = False
                        elif mutation == "geometry_float":
                            case["geometry"]["insert_bp"] = float(case["geometry"]["insert_bp"])
                        elif mutation == "limit_float":
                            case["placement_limit"] = float(case["placement_limit"])
                        elif mutation == "scope_float":
                            case["sample"] = 7.0
                        elif mutation == "passed_int":
                            report["passed"] = 1
                        else:
                            report[field] = "0" * 64
                        evidence.write_bytes(encoded(report))
                        with self.assertRaises(audit.Difference) as raised:
                            timing.run(self.plan)
                        self.assertEqual(raised.exception.record["field"], field)
                        self.assertFalse(output.exists())

                sample = self.plan["samples"][0]
                panel = Path(directory, "panel")
                source = Path("input", sample["id"] + ".json")
                (panel / source).parent.mkdir(parents=True)
                (panel / source).write_bytes((audit.PANEL / source).read_bytes() + b"\n")
                evidence.write_bytes(encoded(self.report))
                with patch.object(audit, "PANEL", panel), self.assertRaises(audit.Difference) as raised:
                    timing.run(self.plan)
                self.assertEqual(raised.exception.record["actual"]["field"], "input_sha256")
                self.assertFalse(output.exists())
                worker.assert_not_called()

    def test_original_witness_discrepancies_name_the_molecule_path_and_placements(self):
        reused = self.predictions[7, "C", "reuse"]
        for mutation, field in (
            ("placement", "original_placements"), ("removed_row", "original_check_rows"),
            ("duplicated_row", "original_check_rows"), ("missing_id", "original_witness_molecules"),
            ("duplicate_id", "original_witness_molecules"),
        ):
            with self.subTest(mutation=mutation):
                scanned = deepcopy(self.predictions[7, "C", "scan"])
                witness = next(row for row in scanned["checks"] if row["path"] == "one_with_repeat")
                molecule_id, = witness["witness_molecules"]
                positions = deepcopy(witness["placements"])
                self.assertEqual(positions[0], [0, 130, 280])
                if mutation == "placement":
                    witness["placements"][0][0] = 1
                elif mutation == "removed_row":
                    scanned["checks"].remove(witness)
                elif mutation == "duplicated_row":
                    scanned["checks"].append(deepcopy(witness))
                elif mutation == "missing_id":
                    witness["witness_molecules"].clear()
                else:
                    witness["witness_molecules"].append(molecule_id)
                with self.assertRaises(audit.Difference) as raised:
                    audit.audit_case(self.payload, scanned, reused)
                detail = raised.exception.record
                self.assertEqual((detail["field"], detail["molecule"], detail["path"]),
                                 (field, molecule_id, "one_with_repeat"))
                if mutation == "placement":
                    self.assertEqual(detail["expected"], {"orientation": "FR", "placements": positions})
                    self.assertEqual(detail["actual"], {"orientation": "FR", "placements": witness["placements"]})
                elif mutation.endswith("_row"):
                    self.assertEqual(len(detail["expected"]), 1)
                    self.assertEqual(len(detail["actual"]), 0 if mutation == "removed_row" else 2)
                else:
                    self.assertEqual(detail["expected"], [molecule_id])
                    self.assertEqual(detail["actual"], witness["witness_molecules"])

        scanned = deepcopy(self.predictions[7, "C", "scan"])
        scanned["sphere"]["branch_vertices"] += 1
        with self.assertRaisesRegex(audit.Difference, "^original_certificate$"):
            audit.audit_case(self.payload, scanned, reused)

    def test_scientific_audit_distinguishes_boolean_integer_and_float_evidence(self):
        for keys, alias, field in (
            (("placements", 0, 0), 0.0, "reused_placements"),
            (("placements", 0, 2), 280.0, "reused_placements"),
            (("coordinate_reuse", "anchor_probes"), True, "proof"),
            (("overflow",), 0, "overflow"),
        ):
            with self.subTest(keys=keys):
                scanned = self.predictions[7, "C", "scan"]
                reused = deepcopy(self.predictions[7, "C", "reuse"])
                witness = next(row for row in reused["checks"] if row["path"] == "one_with_repeat")
                parent = witness
                for key in keys[:-1]:
                    parent = parent[key]
                parent[keys[-1]] = alias
                with self.assertRaises(audit.Difference) as raised:
                    audit.audit_case(self.payload, scanned, reused)
                self.assertEqual(raised.exception.record["field"], field)
                self.assertEqual(raised.exception.record["molecule"], witness["witness_molecules"][0])
                if field != "overflow":
                    self.assertEqual(raised.exception.record["path"], "one_with_repeat")

        scanned = deepcopy(self.predictions[7, "C", "scan"])
        reused = deepcopy(self.predictions[7, "C", "reuse"])
        reused["work"]["advanced_pair_checks"] = float(reused["work"]["advanced_pair_checks"])
        with self.assertRaisesRegex(audit.Difference, "^work$"):
            audit.audit_case(self.payload, scanned, reused)

        reused = deepcopy(self.predictions[7, "C", "reuse"])
        for prediction in (scanned, reused):
            prediction["sphere"]["observed_segments"][0]["id"] = False
        with self.assertRaisesRegex(audit.Difference, "^original_sphere\\.segment_ids$"):
            audit.audit_case(self.payload, scanned, reused)

    def test_one_mismatch_keeps_eleven_passed_pairs_and_blocks_both_arm_summaries(self):
        self.check_simulated_placement_mismatch("scan", 1, "original_placements")

    def test_reused_false_start_keeps_eleven_passed_pairs_and_blocks_both_arm_summaries(self):
        self.check_simulated_placement_mismatch("reuse", False, "reused_placements")

    def check_simulated_placement_mismatch(self, mutant_mode, mutant_start, field):
        molecule = "abbe3f5391ecb8c6b86fcb3152800d38"

        def simulated_case(_input, output, arm, _cpu, _sha, *, worker_args, **_options):
            sample, repeat, _, mode = output.name.split("-")
            self.assertEqual(bool(worker_args), mode == "reuse")
            prediction = self.predictions[int(sample), arm, mode]
            if (sample, arm, repeat, mode) == ("7", "C", "0", mutant_mode):
                prediction = deepcopy(prediction)
                witness = next(row for row in prediction["checks"] if
                               row["path"] == "one_with_repeat" and row["witness_molecules"] == [molecule])
                witness["placements"][0][0] = mutant_start
            data = encoded(dict(prediction=prediction, worker_metrics=dict.fromkeys(METRICS, 1)))
            output.with_suffix(".json").write_bytes(data)
            return dict(attempted=True, failure=None, prediction_sha256=digest(data), wall_s=1, tree_peak_rss_kib=1)

        with TemporaryDirectory() as directory:
            output = Path(directory, "simulated")
            with (patch.object(timing, "OUTPUT", output), patch.object(timing.os, "sched_setaffinity"),
                  patch.object(timing, "check_correctness", return_value="checked"),
                  patch.object(timing, "runtime_versions", return_value={}),
                  patch.object(timing.subprocess, "check_output", side_effect=[b"", "head"]),
                  patch.object(timing.subprocess, "run"), patch.object(timing, "run_case", side_effect=simulated_case)):
                self.assertFalse(timing.run(self.plan))
            summary = json.loads((output / "summary.json").read_bytes())
        self.assertEqual(len(summary["rows"]), 24)
        self.assertEqual(summary["efficiency_evidence"], "scientific_mismatch")
        difference = summary["first_difference"]
        self.assertEqual((difference["sample"], difference["arm"], difference["repeat"]), (7, "C", 0))
        detail = difference["detail"]
        self.assertEqual((detail["field"], detail["molecule"], detail["path"]), (field, molecule, "one_with_repeat"))
        self.assertEqual(detail["expected"], {"orientation": "FR", "placements": [[0, 130, 280], [772, 902, 280]]})
        self.assertEqual(encoded(detail["actual"]), encoded({
            "orientation": "FR", "placements": [[mutant_start, 130, 280], [772, 902, 280]],
        }))
        for arm, passed in (("C", 5), ("D", 6)):
            result = summary["arms"][arm]
            self.assertEqual(result["valid"], passed)
            self.assertEqual(result["efficiency_evidence"], "scientific_mismatch")
            self.assertNotIn("reuse_minus_scan", result)
            self.assertNotIn("wall_ratio_reuse_over_scan", result)
            self.assertNotIn("rss_ratio_reuse_over_scan", result)
            for pair in result["pairs"]:
                mismatch = (arm, pair["sample"], pair["repeat"]) == ("C", 7, 0)
                self.assertEqual(pair["status"], "scientific_mismatch" if mismatch else "passed")
                if mismatch:
                    self.assertEqual(pair["detail"], difference["detail"])

    def test_unattempted_failed_and_passed_pairs_have_distinct_states(self):
        rows = [dict(row, **dict.fromkeys(timing.MEASURES, 1), attempted=True, failure=None)
                for row in self.plan["order"]]
        science = {(row["sample"], row["arm"], row["repeat"]): {"status": "passed"} for row in rows}
        self.assertIn("reuse_minus_scan", timing.reduce_pairs(rows, science)["C"])
        rows[0].update(attempted=False, failure="total_wall_limit")
        rows[2].update(failure="case_cpu_limit")
        del science[7, "C", 0], science[7, "D", 0]
        result = timing.reduce_pairs(rows, science)
        for arm, status, failure in (
            ("C", "not_measured", "total_wall_limit"), ("D", "failed", "case_cpu_limit"),
        ):
            first = result[arm]["pairs"][0]
            self.assertEqual(first["status"], status)
            self.assertEqual(first["attempt_failures"], {"scan": failure})
            self.assertEqual(result[arm]["valid"], 5)
            self.assertEqual(result[arm]["efficiency_evidence"], "incomplete")


if __name__ == "__main__":
    unittest.main()
