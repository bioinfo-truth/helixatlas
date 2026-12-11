"""Public development regressions for #169."""

from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from helixatlas_sphere.cross_region_joint import _support, _tables, predict
from scripts.m1_4_joint_development import materialize, score
from scripts.m1_4_small_batch.protocol import read_json, write_json


def serialized(result):
    return json.loads(json.dumps(result))


class CrossRegionJointTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temporary = TemporaryDirectory()
        cls.addClassCleanup(temporary.cleanup)
        cls.root = Path(temporary.name) / "fixtures"
        cls.cases = materialize(cls.root)

    def _inputs(self, label):
        case = self.cases[label]
        return (self.root / "anonymous" / case / "panel.json", case,
                self.root / "calibration" / f"{case}.json")

    def test_public_cases_share_full_hard_evidence_and_are_independently_scored(self):
        expected = {
            "positive-a": ([1, 2], "evidence_unresolved", "statistical_preference", "correct"),
            "positive-b": ([1, 2], "evidence_unresolved", "statistical_preference", "correct"),
            "interaction": ([1, 2], "evidence_unresolved", "evidence_unresolved", "evidence_unresolved"),
            "sparse": ([1, 2], "evidence_unresolved", "evidence_unresolved", "evidence_unresolved"),
            "geometry": ([1], "hard_resolved", "hard_resolved", "correct"),
            "equivalent": ([0, 1], "evidence_unresolved", "evidence_unresolved", "evidence_unresolved"),
        }
        for label, (legal, c_status, d_status, d_outcome) in expected.items():
            with self.subTest(label=label):
                c, d = [serialized(predict(*self._inputs(label), joint=joint)) for joint in (False, True)]
                for field in ("common", "hard_legal", "hard_unassessed", "sources", "calibration"):
                    self.assertEqual(c[field], d[field])
                self.assertEqual(c["association"]["strata"], d["association"]["strata"])
                self.assertEqual(c["decision"]["status"], c_status)
                self.assertEqual(d["decision"]["status"], d_status)
                self.assertFalse(c["soft_support"])
                c_score, d_score = (score(self.root, label, row) for row in (c, d))
                self.assertEqual(c_score["outcome"], "correct" if c_status == "hard_resolved" else c_status)
                self.assertEqual(d_score["outcome"], d_outcome)
                self.assertEqual(d_score["legal_phase_parameters"], legal)
                self.assertEqual(d_score["independent_fastq_replays"],
                                 2 if label in {"interaction", "equivalent"} else 1)

    def test_replay_counts_only_one_molecule_and_weak_support_is_not_hard_exclusion(self):
        result = predict(*self._inputs("positive-a"), joint=True)
        self.assertEqual(result["common"]["input_ordinals"]["f000"], [0, 24])
        self.assertEqual(sorted(row["counts"] for row in result["association"]["strata"]), [[4, 2, 2, 4]] * 2)
        self.assertEqual(len(result["hard_legal"]), 2)
        self.assertEqual(result["soft_support"][result["decision"]["candidate"]]["compatibility_p_upper_bound"], 1.0)
        weakest = min(result["soft_support"].values(), key=lambda row: row["compatibility_p_upper_bound"])
        self.assertAlmostEqual(weakest["compatibility_p_upper_bound"], 0.013067366678447, places=13)

    def test_bad_scope_missing_control_and_boundary_overlap_keep_both_candidates(self):
        panel, case, calibration = self._inputs("positive-a")
        registered = read_json(calibration)
        for mode, reason in (("scope", "calibration_not_applicable"),
                             ("coverage", "calibration_not_applicable"), ("touch", "calibrated_odds_overlap")):
            with self.subTest(mode=mode), TemporaryDirectory() as directory:
                edited = deepcopy(registered)
                if mode == "scope":
                    edited["scope_sha256"] = "0" * 64
                elif mode == "coverage":
                    edited["start_bounds"].pop()
                else:
                    for entry in edited["start_bounds"]:
                        entry["max_interaction_odds_factor"] = 4
                path = Path(directory) / "calibration.json"
                write_json(path, edited)
                result = predict(panel, case, path, joint=True)
                self.assertEqual(len(result["hard_legal"]), 2)
                self.assertEqual(result["decision"]["reason"], reason)
                self.assertEqual(result["decision"]["status"], "evidence_unresolved")

    def test_nonbinary_odds_intervals_touch_exactly(self):
        candidates = [
            {"id": str(x), "structure": {"phase_copies": [[x, 11 - x], [11 - x, x]]}}
            for x in (5, 6)
        ]
        support, overlaps = _support([{"starts": (1, 20), "counts": [2, 1, 1, 2]}],
                                     candidates, {(1, 20): 1.44})
        self.assertEqual(overlaps, [["5", "6"]])
        self.assertEqual(support["5"]["odds_intervals"][0][1], 1)
        self.assertEqual(support["6"]["odds_intervals"][0][0], 1)

    def test_resource_exhaustion_reports_partial_and_pending_catalog(self):
        panel, case, calibration = self._inputs("positive-a")
        complete = predict(panel, case, calibration, joint=True)
        partial = serialized(predict(panel, case, calibration, joint=True, max_window_assignments=1))
        self.assertEqual(partial["decision"]["status"], "resource_unresolved")
        self.assertEqual(partial["decision"]["reason"], "window_assignment_budget")
        self.assertEqual(len(partial["hard_legal"]), 1)
        finished = {row["id"] for row in partial["common"]["candidates"]}
        self.assertEqual(set(partial["hard_unassessed"]), {row["id"] for row in complete["common"]["candidates"]} - finished)
        self.assertEqual(score(self.root, "positive-a", partial)["outcome"], "resource_unresolved")
        incomplete = deepcopy(partial)
        omitted = next(key for key in incomplete["hard_unassessed"] if key not in complete["hard_legal"])
        incomplete["hard_unassessed"].remove(omitted)
        incomplete["common"]["unassessed"].remove(omitted)
        self.assertIn("invalid_resource_receipt", score(self.root, "positive-a", incomplete)["failures"])
        self.assertIn("invalid_resource_receipt",
                      score(self.root, "positive-a", partial | {"common": None})["failures"])

        with TemporaryDirectory() as directory:
            panel_copy = Path(directory) / "panel.json"
            panel_copy.with_name(f"{case}.json").write_text(panel.with_name(f"{case}.json").read_text())
            write_json(panel_copy, read_json(panel) | {"max_candidates": 2})
            result = predict(panel_copy, case, calibration, joint=True)
            self.assertEqual(result["hard_legal"], [])
            self.assertEqual(result["hard_unassessed"], {"phase_parameter_x_inclusive": [0, 3]})
            self.assertEqual(result["decision"]["reason"], "candidate_budget")

    def test_scorer_rejects_wrong_preference_and_false_hard_exclusion(self):
        result = serialized(predict(*self._inputs("positive-a"), joint=True))
        winner = result["decision"]["candidate"]
        result["decision"]["candidate"] = next(key for key in result["hard_legal"] if key != winner)
        self.assertEqual(score(self.root, "positive-a", result)["outcome"], "incorrect")
        result["decision"]["candidate"] = winner
        result["hard_legal"].remove(next(key for key in result["hard_legal"] if key != winner))
        self.assertIn("hard_legal_set_mismatch", score(self.root, "positive-a", result)["failures"])

    def test_scorer_uses_independent_start_inventory_and_development_alpha(self):
        result = serialized(predict(*self._inputs("sparse"), joint=True, alpha=0.30))
        self.assertEqual(result["decision"]["status"], "statistical_preference")
        self.assertIn("development_alpha_mismatch", score(self.root, "sparse", result)["failures"])

        result["alpha"] = 0.05
        strata = result["association"]["strata"]
        strata.extend(deepcopy(strata))
        legal = [candidate for candidate in result["common"]["candidates"] if not candidate["exclusions"]]
        limits = {tuple(row["starts"]): row["max_interaction_odds_factor"]
                  for row in result["calibration"]["start_bounds"]}
        result["soft_support"], _ = _support(strata, legal, limits)
        self.assertLess(min(row["compatibility_p_upper_bound"] for row in result["soft_support"].values()), 0.025)
        check = score(self.root, "sparse", result)
        self.assertEqual(check["outcome"], "incorrect")
        self.assertIn("cross_region_count_mismatch", check["failures"])
        self.assertIn("conditional_support_mismatch", check["failures"])

    def test_multiple_placements_are_collapsed_only_if_they_imply_one_observation(self):
        def candidate(starts, *, compulsory=True):
            traces = [{"fragment_id": "f", "starts": row} for row in starts]
            return {"base": {"fragments": [{"fragment_id": "f"}]},
                    "shape": {"support": [{"ordered_alleles": ["A", "X"], "sources": traces}],
                              "slot_options": {"f": []} if compulsory else {}}}

        alleles = [["A", "B"], ["X", "Y"]]
        first = candidate([(1, 20), (1, 20)])
        tables, ambiguous, _ = _tables([first, candidate([(1, 20)])], alleles)
        self.assertEqual(tables[0]["counts"], [1, 0, 0, 0])
        self.assertFalse(ambiguous)
        for alternative in (candidate([(2, 21)]), candidate([(1, 20)], compulsory=False)):
            tables, ambiguous, _ = _tables([first, alternative], alleles)
            self.assertEqual(tables, [])
            self.assertIn("f", ambiguous)
