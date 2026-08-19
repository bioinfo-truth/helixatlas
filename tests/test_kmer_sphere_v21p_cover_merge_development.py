from __future__ import annotations

import json
import unittest

import kmer_sphere_v21p_cover_merge_development as v21p


class V21pCoverMergeDevelopmentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.payload = json.loads(v21p.RESULT.read_text())

    def test_frozen_full_development_pass(self) -> None:
        self.assertEqual(self.payload["contract_sha256"], v21p.sha256(v21p.CONTRACT))
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))

    def test_v21j5_path_and_recovery_are_preserved(self) -> None:
        summary = self.payload["summary"]
        self.assertEqual(summary["lost_baseline_recovered_arm_ids"], [])
        self.assertEqual(summary["new_recovered_arm_ids"], [])
        self.assertEqual(summary["compatible_factor_extraction_abstentions"], 0)
        self.assertTrue(self.payload["checks"]["path_decision_equivalence"])

    def test_neutral_is_exercised_but_never_creates_state(self) -> None:
        summary = self.payload["summary"]
        self.assertGreater(summary["neutral_multiexplanation_factor_count"], 0)
        self.assertEqual(summary["neutral_abstention_overlap_count"], 0)
        self.assertEqual(summary["plugin_created_presence_count"], 0)
        self.assertTrue(self.payload["checks"]["all_presence_outputs_are_subsets"])
        self.assertTrue(self.payload["checks"]["no_paths_materialized"])

    def test_safety_and_resource_envelope(self) -> None:
        checks = self.payload["checks"]
        for name in (
            "no_target_safety",
            "chimera_safety",
            "no_resource_unresolved",
            "filter_state_bound",
            "runtime",
            "rss",
            "v21m_error_controls_unresolved_without_presence",
        ):
            self.assertTrue(checks[name], name)


if __name__ == "__main__":
    unittest.main()
