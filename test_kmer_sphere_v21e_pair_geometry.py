from __future__ import annotations

import json
import unittest

from helixatlas_path import PairObservation
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21e_pair_geometry import CONTRACT, CONTRACT_SHA256, DEVELOPMENT, _broken_links


class V21ePairGeometryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(CONTRACT.read_text())
        cls.result = json.loads(DEVELOPMENT.read_text())

    def test_contract_and_sources_are_frozen(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        for raw_path, expected in self.contract["source_artifacts"].items():
            self.assertEqual(sha256(CONTRACT.parent.parent / raw_path), expected)

    def test_broken_link_preserves_both_read_multisets_and_qualities(self) -> None:
        pairs = [
            PairObservation(f"p{i}", f"R1-{i}", f"R2-{i}", f"Q1-{i}", f"Q2-{i}") for i in range(6)
        ]
        broken = _broken_links(pairs)
        self.assertEqual(sorted((row.r1, row.q1) for row in pairs), sorted((row.r1, row.q1) for row in broken))
        self.assertEqual(sorted((row.r2, row.q2) for row in pairs), sorted((row.r2, row.q2) for row in broken))
        self.assertTrue(all(left.r2 != right.r2 for left, right in zip(pairs, broken, strict=True)))

    def test_true_pairing_has_a_strict_positive_gain(self) -> None:
        selected = self.result["selected"]
        self.assertEqual(selected["config_id"], "pair_w0.1_m1_z2.0")
        self.assertEqual(selected["correct"]["complete_exact_rate"], 40 / 54)
        self.assertEqual(selected["broken"]["complete_exact_rate"], 31 / 54)
        self.assertAlmostEqual(selected["pairing_exact_gain"], 9 / 54)
        self.assertEqual(selected["correct"]["no_target_false_alternate_rate"], 0.0)

    def test_soft_candidate_is_nonregressing(self) -> None:
        soft = next(row for row in self.result["comparisons"] if row["config_id"] == "pair_w0.1_m0_z2.0")
        self.assertEqual(soft["correct"]["complete_exact_rate"], 42 / 54)
        self.assertEqual(soft["broken"]["complete_exact_rate"], 40 / 54)
        self.assertEqual(soft["correct"]["nonrepeat_exact_rate"], 1.0)

    def test_all_preregistered_gates_pass_without_opening_heldout(self) -> None:
        self.assertTrue(self.result["passed"])
        self.assertTrue(all(self.result["gates"].values()))
        self.assertTrue(self.result["development_only"])
        self.assertFalse(self.result["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
