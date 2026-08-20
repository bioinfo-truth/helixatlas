from __future__ import annotations

import json
import unittest

import kmer_sphere_v21s_local_equivalence_merger as v21s


class V21SLocalEquivalenceMergerAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(v21s.CONTRACT.read_text())
        cls.payload = json.loads(v21s.RESULT.read_text())

    def test_frozen_sources_and_all_architecture_checks_pass(self) -> None:
        self.assertEqual(
            self.payload["contract_sha256"], v21s.sha256(v21s.CONTRACT)
        )
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))

    def test_scope_does_not_overclaim_biological_recovery(self) -> None:
        self.assertFalse(self.payload["production_caller_changed"])
        self.assertFalse(self.payload["biological_qualification_claimed"])
        self.assertFalse(self.contract["scope"]["biological_recovery_claimed"])
        self.assertFalse(
            self.contract["scope"]["candidate_discovery_from_raw_reads_evaluated"]
        )

    def test_every_downstream_shadow_case_preserves_the_local_factor(self) -> None:
        rows = (
            self.payload["paired_neutral_shadows"]
            + self.payload["extraction_unresolved_shadows"]
            + self.payload["compound_unresolved_shadows"]
        )
        self.assertEqual(len(rows), self.payload["summary"]["shadow_cases"])
        self.assertTrue(all(row["local_factor_retained"] for row in rows))
        self.assertTrue(all(
            not row["audit"]["biological_hard_thresholds_used"] for row in rows
        ))
        self.assertTrue(all(
            not row["audit"]["global_cartesian_product_materialized"]
            for row in rows
        ))

    def test_upstream_losses_are_preserved_as_an_explicit_boundary(self) -> None:
        rows = self.payload["upstream_information_loss_rows"]
        self.assertEqual(len(rows), 273)
        self.assertTrue(all(not row["biological_recovery_claimed"] for row in rows))
        self.assertEqual(
            self.payload["summary"]["v21r_absence_reason_counts"][
                "no_replicated_specific_factor"
            ],
            249,
        )

    def test_compound_state_is_ambiguous_not_auto_biological(self) -> None:
        rows = self.payload["compound_unresolved_shadows"]
        self.assertEqual(len(rows), 42)
        self.assertTrue(all(not row["biological_state_selected"] for row in rows))
        self.assertTrue(all(len(row["state_posterior"]) == 6 for row in rows))


if __name__ == "__main__":
    unittest.main()
