"""Regression checks on independently seeded #172 development data."""

from contextlib import ExitStack
from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from helixatlas_sphere import local_path_shape, repeat_loop
from helixatlas_sphere.cross_region_joint import predict
from scripts.m1_4_joint_panel.audit import audit_controls, audit_rates
from scripts.m1_4_joint_panel.generation import generate
from scripts.m1_4_joint_panel.ledger import summarize
from scripts.m1_4_joint_panel.protocol import CONDITIONS, FAMILIES
from scripts.m1_4_joint_panel.scoring import score_case
from scripts.m1_4_joint_panel import __main__ as panel_run
from scripts.m1_4_joint_panel.__main__ import _empty_arms, _stage_claim
from scripts.m1_4_small_batch.protocol import digest, read_json, tree, utc, write_json


class JointPanelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        cls.root = Path(directory.name)
        cls.families = generate(cls.root, domain="issue-172/development/regression-v1", key=bytes(range(32)))

    def inputs(self, family, condition):
        case = family["cases"][condition]
        return (self.root / "anonymous" / case, case, self.root / "private/controls" / family["family"],
                self.root / "private/cases" / f"{case}.json", self.root / "calibration" / f"{case}.json",
                self.root / "private/rates.json")

    def predictions(self, family, condition, *, limit=4096):
        directory, case, _, _, calibration, _ = self.inputs(family, condition)
        return {arm: ({"status": "completed"}, json.loads(json.dumps(
            predict(directory / "panel.json", case, calibration, joint=arm == "D", max_window_assignments=limit)
        ))) for arm in ("C", "D")}

    def test_materialization_counts_and_control_coverage(self):
        self.assertEqual(len(self.families), 6)
        self.assertEqual(len(read_json(self.root / "anonymous/dispatch.json")), 30)
        self.assertEqual(audit_rates(self.root / "private/rates.json"), {"narrow": Fraction(3, 2), "wide": 16})
        for family in self.families:
            with self.subTest(family=family["family"]):
                self.assertEqual(family["status"], "materialized")
                self.assertEqual(len(family["attempts"]), family["accepted_attempt"])
                plus, case, controls, truth, _, _ = self.inputs(family, "S+")
                biased, _, _, _, _, _ = self.inputs(family, "B")
                for name in ("1.fq", "2.fq"):
                    self.assertEqual((plus / name).read_bytes(), (biased / name).read_bytes())
                self.assertEqual([sum(row["counts"]) for row in read_json(truth)["sampled"].values()], [24, 24])
                spec = read_json(plus / f"{case}.json")
                geometry, audited = audit_controls(controls, spec)
                self.assertEqual(len(audited), 2)
                self.assertTrue(all(set(row["molecules_by_start"]) == set(geometry["named_grid"])
                                    for row in audited))

    def test_equivalence_and_shared_geometry_on_all_grammars(self):
        for family in self.families[::2]:
            for condition, expected in (("B", "evidence_unresolved"), ("E", "evidence_unresolved"),
                                        ("G", "correct")):
                with self.subTest(family=family["family"], condition=condition):
                    jobs = self.predictions(family, condition)
                    result = score_case(*self.inputs(family, condition), jobs)
                    self.assertEqual(result["transition"], [expected, expected], result["arms"])
                    self.assertEqual(len(result["independent_replays"]), 1 if condition == "G" else 2)

    def test_hard_exclusion_and_resource_pending(self):
        family = self.families[0]
        jobs = self.predictions(family, "S+")
        clean = score_case(*self.inputs(family, "S+"), jobs)
        self.assertTrue(all(not row["failures"] for row in clean["arms"].values()), clean["arms"])
        corrupt = deepcopy(jobs)
        corrupt["D"][1]["hard_legal"].pop()
        result = score_case(*self.inputs(family, "S+"), corrupt)
        self.assertIn("hard_legal_set_mismatch", result["arms"]["D"]["failures"])
        limited = score_case(*self.inputs(family, "S+"), self.predictions(family, "S+", limit=0))
        self.assertEqual(limited["transition"], ["resource_unresolved"] * 2)
        self.assertTrue(all(len(row["hard_unassessed"]) == 4 for row in limited["arms"].values()))

    def test_compact_replay_preserves_full_hard_receipt(self):
        directory, case, _, _, calibration, _ = self.inputs(self.families[2], "G")
        compact = predict(directory / "panel.json", case, calibration, joint=True)
        with patch.object(local_path_shape, "_read_views",
                          side_effect=lambda pairs, k, **_: repeat_loop._read_views(pairs, k)):
            expanded = predict(directory / "panel.json", case, calibration, joint=True)
        self.assertEqual(compact, expanded)

    def test_rate_tamper_and_shortfall_denominator(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "rates.json"
            rates = read_json(self.root / "private/rates.json")
            rates[0]["cell_rates"][0] = "1"
            write_json(path, rates)
            with self.assertRaisesRegex(ValueError, "incorrect deterministic"):
                audit_rates(path)
        rows = [dict(case=None, family=f"{grammar}-{replicate}", condition=condition,
                     arms=_empty_arms(None, "not_executed", "family_shortfall"),
                     transition=["not_executed"]*2)
                for grammar, replicate in FAMILIES for condition in CONDITIONS]
        report = summarize(rows, [], 0, 0, {"reason": "family_shortfall"})
        self.assertEqual(report["planned_cases"], 30)
        self.assertEqual(report["s_denominator"], 12)
        self.assertEqual(report["transitions"], {"not_executed→not_executed": 30})
        self.assertEqual(report["conclusion"], "not_run")

    def test_stage_claim_is_host_scoped(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            metadata = root / "metadata"
            metadata.mkdir()
            for name in ("a", "b"):
                (root / name).mkdir()
                write_json(root / name / "freeze.json", {"same": True})
            with patch("scripts.m1_4_joint_panel.__main__.git", return_value=str(metadata).encode()):
                claim = _stage_claim(root / "a", "predict", {})
                self.assertTrue(claim.is_file())
                with self.assertRaises(FileExistsError):
                    _stage_claim(root / "b", "predict", {})


class JointPanelScheduleTests(unittest.TestCase):
    """Development-only filesystem fixtures exercising the real schedule and score gates."""

    def setUp(self):
        self.fixture = self.enterContext(ExitStack())
        self.reset_fixture()

    def reset_fixture(self):
        self.fixture.close()
        self.root = Path(self.fixture.enter_context(tempfile.TemporaryDirectory()))
        self.output = self.root / "predictions"
        self.dispatch = [f"a{index:024x}" for index in range(30)]
        self.calls = []
        self.missing_on_repeat = set()
        self.first_resource_limit = False
        self.utc = utc()
        write_json(self.root / "freeze.json", {"fixture": "development"})
        self.admission = self.receipt("freeze")
        self.fixture.enter_context(patch.object(panel_run, "frozen", return_value=(
            {"utc": self.utc, "inventory": {}, "supervision": {}}, self.dispatch)))
        self.fixture.enter_context(patch.object(panel_run, "_predict_bindings", return_value=({}, {})))
        self.fixture.enter_context(patch.object(panel_run, "_probe", side_effect=self.probe))
        self.fixture.enter_context(patch.object(panel_run, "_stage_claim", return_value=self.admission))
        self.fixture.enter_context(patch.object(panel_run, "measure", side_effect=self.worker))

    def receipt(self, stage):
        path = self.root / f"{stage}-admission.json"
        write_json(path, {"stage": stage, "subject_sha256": digest(self.root / f"{stage}.json"),
                          "utc": utc(), "reviewer": "fixture reviewer",
                          "native_result_ref": "development fixture", "admitted": True})
        return path

    def probe(self, _batch, _manifest, out):
        out.mkdir()
        return self.root

    def worker(self, job, _runtime, _app, _bindings, _environment, _parent, mode, case, arm,
               _seconds, _expected):
        self.assertEqual(mode, "predict", "no score worker should start")
        round_number = int(job.parts[-3])
        self.calls.append((round_number, case, arm))
        legal = ["a"] if (round_number, case) in self.missing_on_repeat else ["a", "b"]
        job.mkdir()
        write_json(job / "start.json", {"fixture": True})
        limited = self.first_resource_limit and self.calls == [(1, self.dispatch[0], "C")]
        if limited:
            (job / "stdout").touch()
        else:
            write_json(job / "stdout", {
                "case": case, "arm": arm, "alpha": .05, "calibration": {},
                "sources": {"common_receipt_sha256": "".join(legal)},
                "decision": {"status": "evidence_unresolved", "candidate": None},
                "hard_legal": legal, "hard_unassessed": [], "soft_unassessed": [],
                "soft_support": {}, "association": {}, "common": {"retained": legal},
            })
        (job / "stderr").touch()
        row = {"mode": mode, "case": case, "arm": arm, "wall_ns": 1, "memory_peak_bytes": 1,
               "status": "resource_unresolved" if limited else "completed",
               "raw_sha256": {name: digest(job / name) for name in panel_run.RAW_STREAMS}}
        write_json(job / "resource.json", row)
        return row, row["raw_sha256"] | {"resource.json": digest(job / "resource.json")}

    def planned_truth(self):
        private = self.root / "private"
        (private / "cases").mkdir(parents=True)
        families = []
        for index, (grammar, replicate) in enumerate(FAMILIES):
            cases = dict(zip(CONDITIONS, self.dispatch[index*5:(index+1)*5]))
            families.append({"family": f"{grammar}-{replicate}", "cases": cases})
            for case in cases.values():
                write_json(private / "cases" / f"{case}.json", {"catalog": {"a": {}, "b": {}}})
        write_json(private / "generation.json", {"families": families})

    def test_both_repeat_arms_would_drop_same_hard_candidate(self):
        case = self.dispatch[0]
        self.missing_on_repeat.add((2, case))
        panel_run.predict(self.root, self.admission)
        _, _, seal = panel_run.sealed(self.root)
        self.assertEqual(len(self.calls), 61)
        self.assertEqual(self.calls[60:], [(2, case, "D")])
        failure = read_json(self.output / "first-counterexample.json")
        self.assertEqual(failure, seal["stop"])
        self.assertEqual(failure["reason"], "repeat_functional_receipt_diverged")
        self.assertEqual(failure["differences"]["hard_legal"], {"first": ["a", "b"], "repeat": ["a"]})
        self.assertEqual(failure["first_job"], f"1/{case}/D")
        self.assertEqual(failure["repeat_job"], f"2/{case}/D")

        self.planned_truth()
        panel_run.score(self.root, self.receipt("seal"))
        report = read_json(self.root / "scores/ledger.json")
        self.assertFalse((self.root / "preflight-score").exists())
        self.assertEqual(len(self.calls), 61)
        self.assertEqual(report["score_jobs"], 0)
        self.assertEqual(report["conclusion"], "evidence_insufficient")
        self.assertEqual(report["planned_cases"], 30)
        self.assertEqual(report["s_denominator"], 12)
        self.assertEqual(report["transitions"], {"not_executed→not_executed": 30})
        self.assertTrue(all(arm["hard_unassessed"] == ["a", "b"]
                            for row in report["cases"] for arm in row["arms"].values()))

    def test_limit_without_first_functional_receipt_does_not_create_matched_pair(self):
        self.first_resource_limit = True
        panel_run.predict(self.root, self.admission)
        _, _, seal = panel_run.sealed(self.root)
        self.assertIsNone(seal["stop"])
        self.assertEqual(seal["prediction_jobs"], 180)
        schedule = read_json(self.output / "schedule.json")
        self.assertFalse(any(row["matched_functional_receipts"] for row in schedule["resource_pairs"]
                             if row["case"] == self.dispatch[0]))

    def damage(self, name, action):
        path = self.output / "1" / self.dispatch[0] / "C" / name
        if action == "changed":
            path.write_bytes(path.read_bytes() + b" ")
        else:
            path.unlink()

    def assert_score_rejected(self, admission):
        with self.assertRaises((ValueError, OSError)):
            panel_run.score(self.root, admission)
        self.assertFalse((self.root / "scores").exists())
        ledger = read_json(self.root / "seal-mismatch-ledger.json")
        self.assertEqual(ledger["conclusion"], "evidence_insufficient")
        self.assertEqual(len(ledger["cases"]), 30)
        self.assertEqual(ledger["score_jobs"], 0)

    def test_changed_or_missing_job_artifact_before_seal(self):
        for name in panel_run.JOB_FILES:
            for action in ("changed", "missing"):
                with self.subTest(name=name, action=action):
                    self.reset_fixture()
                    self.dispatch[:] = self.dispatch[:1]

                    def mutate_before_inventory(output):
                        self.damage(name, action)
                        return tree(output)

                    with patch.object(panel_run, "tree", side_effect=mutate_before_inventory):
                        with self.assertRaisesRegex(ValueError, r"(completion digest|job file inventory) mismatch"):
                            panel_run.predict(self.root, self.admission)
                    self.assertEqual(
                        read_json(self.output / "first-counterexample.json")["reason"], "seal_mismatch")
                    self.assertFalse((self.root / "seal.json").exists())
                    self.assert_score_rejected(self.admission)

    def test_changed_or_missing_job_artifact_after_seal(self):
        self.dispatch[:] = self.dispatch[:1]
        panel_run.predict(self.root, self.admission)
        _, _, seal = panel_run.sealed(self.root)
        self.assertEqual(seal["prediction_jobs"], 6)
        admission = self.receipt("seal")
        for name in panel_run.JOB_FILES:
            path = self.output / "1" / self.dispatch[0] / "C" / name
            original = path.read_bytes()
            for action in ("changed", "missing"):
                with self.subTest(name=name, action=action):
                    self.damage(name, action)
                    with self.assertRaisesRegex(ValueError, r"(completion digest|job file inventory) mismatch"):
                        panel_run.sealed(self.root)
                    self.assert_score_rejected(admission)
                    path.write_bytes(original)
        panel_run.sealed(self.root)

    def test_completion_detects_alteration_and_cross_checks_worker_stream_hashes(self):
        case = self.dispatch[0]
        job = self.output / "1" / case / "C"
        job.parent.mkdir(parents=True)
        _, hashes = self.worker(job, None, None, {}, {}, None, "predict", case, "C", 8, {})
        for name in panel_run.JOB_FILES:
            with self.subTest(name=name):
                old_bytes = (job / name).read_bytes()
                self.damage(name, "changed")
                with self.assertRaisesRegex(ValueError, "completion digest mismatch"):
                    panel_run._finish_job(job, hashes)
                (job / name).write_bytes(old_bytes)
        self.damage("stderr", "changed")
        hashes["stderr"] = digest(job / "stderr")
        with self.assertRaisesRegex(ValueError, "stream receipt mismatch"):
            panel_run._finish_job(job, hashes)


if __name__ == "__main__":
    unittest.main()
