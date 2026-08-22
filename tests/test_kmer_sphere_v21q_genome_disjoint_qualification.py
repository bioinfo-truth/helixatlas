from __future__ import annotations

import json
import unittest

import kmer_sphere_v21q_genome_disjoint_qualification as v21q


class V21qGenomeDisjointQualificationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(v21q.RESULT.read_text())

    def test_frozen_decision_is_preserved(self) -> None:
        self.assertEqual(self.payload["contract_sha256"], v21q.sha256(v21q.CONTRACT))
        self.assertEqual(len(self.payload["rows"]), 144)
        self.assertFalse(self.payload["prior_heldout_reused"])
        self.assertFalse(self.payload["threshold_repair_performed"])

    def test_selection_and_safety(self) -> None:
        checks = self.payload["checks"]
        self.assertTrue(checks["selection_audit_passed"])
        self.assertTrue(checks["qualification_accessions_exact"])
        self.assertTrue(checks["no_target_safety"])
        self.assertTrue(checks["chimera_safety"])
        self.assertTrue(checks["no_paths_materialized"])

    def test_every_failed_gate_is_published(self) -> None:
        self.assertEqual(
            self.payload["passed"], all(self.payload["checks"].values())
        )


if __name__ == "__main__":
    unittest.main()
