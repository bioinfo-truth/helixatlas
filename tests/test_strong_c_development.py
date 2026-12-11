"""Boundary checks for the frozen #178 decision functions; no fixture prediction."""
from fractions import Fraction as F
from itertools import product
import unittest

from helixatlas_sphere import strong_c_development as predictor
from scripts.m1_4_strong_c_reference import exact_marginal, margins, normalize
from scripts.m1_4_small_batch.joint_reference import _exact_support


def candidate(left, right, status):
    return {"left": {"status": left}, "right": {"status": right}, "status": status}


class StrongCDevelopmentTests(unittest.TestCase):
    def test_inclusive_exact_discrete_tails_with_unequal_strata(self):
        # One Bernoulli(1/4) and two Bernoulli(2/3) votes, including the observation.
        qs = [F(1, 4), F(2, 3)]
        rows = [{"counts": [0, 0, 1, 0], "row_margins": [0, 1]},
                {"counts": [0, 0, 0, 2], "row_margins": [0, 2]}]
        for first, second in product(range(2), range(3)):
            rows[0]["row_margins"] = [first, 1-first]
            rows[1]["row_margins"] = [second, 2-second]
            expected = exact_marginal([1, 2], qs, first + second)
            self.assertEqual(predictor.binomial_sum(rows, qs, 0), expected)
        self.assertEqual(exact_marginal([1, 2], qs, 0), F(1, 6))

    def test_conditioning_and_envelope_with_unequal_start_bounds(self):
        tables = [[2, 0, 1, 2], [0, 3, 2, 1]]
        starts = [(1, 4), (2, 5)]
        factors = [F(3, 2), F(2)]
        rates = [(F(1),) * 4, (F(3, 2), F(1), F(1), F(1))]
        strata = []
        for start, counts in zip(starts, tables, strict=True):
            a, b, c, d = counts
            strata.append(dict(starts=start, counts=counts, row_margins=[a+b, c+d],
                               column_margins=[a+c, b+d]))
        result = predictor.association_d(
            [{"id": "h", "structure": {"phase_copies": [[2, 1], [1, 2]]}}],
            strata,
            rates, dict(zip(starts, factors)), F(1, 80))["h"]
        _, lower, upper, bound = _exact_support(tables, F(4), factors)
        self.assertEqual((result["lower_tail_upper_bound"], result["upper_tail_upper_bound"],
                          result["p_upper"]), (lower, upper, bound))
        self.assertEqual(result["p_lower"], max(_exact_support(tables, theta, [F(1), F(1)])[-1]
                                                for theta in (F(4), F(6))))

    def test_historical_design_examples(self):
        plus, minus = (2, 1, 1, 2), (1, 2, 2, 1)
        self.assertEqual(margins(plus), margins(minus))
        self.assertEqual(normalize(plus, [1]*4), normalize(minus, [4, 1, 1, 4]))
        weights = [r*c for r, c in product([F(2,3), F(3,2)], [F(1), F(2,3)])]
        down = weights.copy()
        down[0] *= F(2,3)
        self.assertEqual(margins(normalize(plus, weights))[0], F(32,95))
        self.assertEqual(margins(normalize(minus, down))[0], F(1,4))

    def test_exact_threshold_witness_and_coarse_upper_bound(self):
        k = F(1, 80)
        for lo, hi, status in [(0, k/2, "rejected"), (0, k, "critical"),
                               (k, 1, "critical"), (0, 2*k, "not_rejected"),
                               (k+F(1,10**15), 1, "compatible")]:
            self.assertEqual(predictor.classification(lo, hi, k), status)

    def test_side_conflict_and_uncertified_states_block_d(self):
        rejected = candidate("rejected", "rejected", "rejected")
        accepted = candidate("compatible", "compatible", "compatible")
        cases = [
            ({"a": candidate("compatible", "rejected", "rejected"),
              "b": candidate("rejected", "compatible", "rejected")}, "side_conflict"),
            ({"a": rejected, "b": rejected}, "zero_certified_compatible_candidates"),
            ({"a": accepted, "b": candidate("critical", "rejected", "rejected")}, "threshold_boundary"),
            ({"a": accepted, "b": candidate("not_rejected", "compatible", "not_rejected")},
             "not_rejected_without_witness"),
            ({"a": accepted, "b": candidate("compatible", "compatible", "joint_witness_missing")},
             "no_joint_calibration_witness"),
        ]
        for rows, reason in cases:
            with self.subTest(reason=reason):
                decision, reasons, trigger = predictor.decide_c(rows)
                self.assertIsNone(decision["candidate"])
                self.assertIn(reason, reasons)
                self.assertFalse(trigger)

    def test_unique_c_and_full_set_d_cross_stage_conflict(self):
        good = candidate("compatible", "compatible", "compatible")
        bad = candidate("rejected", "rejected", "rejected")
        self.assertEqual(predictor.decide_c({"a": good, "b": bad})[0]["candidate"], "a")
        rows = {"a": good, "b": good, "c": bad}
        self.assertTrue(predictor.decide_c(rows)[2])
        conditional = {k: {"status": "compatible" if k == "c" else "rejected"} for k in rows}
        decision, reasons = predictor.decide_d(conditional, rows)
        self.assertIsNone(decision["candidate"])
        self.assertIn("cross_stage_conflict", reasons)
        conditional["c"]["status"] = "not_rejected"
        self.assertIn("not_rejected_without_witness", predictor.decide_d(conditional, rows)[1])

    def test_missing_rejected_candidate_in_d_receipt_is_invalid(self):
        keys = ["h1", "h2", "h3"]
        c = {key: {"status": "compatible" if key != "h3" else "rejected"} for key in keys}
        unresolved = predictor.decision("evidence_unresolved", "multiple_compatible_marginal_models")
        result = {"common": None, "sources": {}, "hard_legal": keys,
                  "C": predictor.stage(unresolved, support=c, evaluated=True),
                  "D": predictor.stage(unresolved, support={"h1": {}, "h2": {}}, evaluated=True)}
        with self.assertRaisesRegex(ValueError, "changed hard inventory"):
            predictor.finish(result)
