"""Regression checks on independently seeded #172 development data."""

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
from scripts.m1_4_joint_panel.__main__ import _empty_arms, _stage_claim, sealed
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

    def test_prediction_seal_rejects_altered_worker_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            output = root / "predictions"
            output.mkdir()
            write_json(root / "freeze.json", {"fixture": "development"})
            frozen_digest = digest(root / "freeze.json")
            admitted = utc()
            write_json(output / "admission.json", {
                "stage": "freeze", "subject_sha256": frozen_digest, "utc": admitted,
                "reviewer": "fixture reviewer", "native_result_ref": "development fixture", "admitted": True,
            })
            write_json(root / "seal.json", {
                "schema": "helixatlas-172-seal-v1", "freeze_sha256": frozen_digest,
                "prediction_inventory": tree(output), "prediction_jobs": 0,
            })
            with patch("scripts.m1_4_joint_panel.__main__.frozen", return_value=({"utc": admitted}, [])):
                self.assertEqual(sealed(root)[2]["prediction_jobs"], 0)
                write_json(output / "tampered.json", {"extra": True})
                with self.assertRaisesRegex(ValueError, "seal mismatch"):
                    sealed(root)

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


if __name__ == "__main__":
    unittest.main()
