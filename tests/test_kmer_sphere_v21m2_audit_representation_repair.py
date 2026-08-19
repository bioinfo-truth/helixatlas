from __future__ import annotations

import json
import unittest
from pathlib import Path


class V21M2AuditRepresentationRepairTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.v21m = json.loads(
            Path("results/kmer_sphere_v21m_real_e0_bubble_extraction.json").read_text()
        )
        cls.payload = json.loads(
            Path("results/kmer_sphere_v21m2_audit_representation_repair.json").read_text()
        )

    def test_audit_only_re_evaluation_passes(self) -> None:
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))
        self.assertEqual(
            self.payload["decision"], "authorize_full_development_replay_issue"
        )

    def test_original_v21m_failure_remains_immutable(self) -> None:
        self.assertFalse(self.v21m["passed"])
        failed = {key for key, value in self.v21m["checks"].items() if not value}
        self.assertEqual(failed, {"exact_false_source_provenance", "rss"})
        self.assertTrue(self.payload["checks"]["immutable_rows_exact"])

    def test_provenance_and_corrected_rss(self) -> None:
        provenance = self.payload["provenance"]
        self.assertEqual(
            provenance["canonical_observed"], provenance["canonical_expected"]
        )
        corrected = [
            row["corrected_peak_rss_gib"]
            for row in self.payload["corrected_rss_rows"]
        ]
        self.assertLess(max(corrected), 1.0)
        self.assertGreater(min(corrected), 0.0)


if __name__ == "__main__":
    unittest.main()
