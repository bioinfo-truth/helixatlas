from __future__ import annotations

import unittest

from helixatlas_path.local_complexity_audit import audit_raw_read_local_complexity
from helixatlas_path.raw_read_soft_factors import (
    RawReadSoftFactorConfig,
    extract_raw_read_soft_factor_graph,
)
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement


class LocalComplexityAuditTests(unittest.TestCase):
    @staticmethod
    def _pair(pair_id: str, inward: str) -> PairObservation:
        quality = "I" * len(inward)
        return PairObservation(
            pair_id,
            inward,
            reverse_complement(inward),
            quality,
            quality[::-1],
        )

    def test_prior_alarm_case_is_audited_without_joint_enumeration(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        graph = extract_raw_read_soft_factor_graph(
            [
                self._pair("fragment-1", "AAAACCTCGGGG"),
                self._pair("fragment-2", "CCCCGGGGTTTT"),
            ],
            major,
            RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major)),
        )
        audit = audit_raw_read_local_complexity(graph)

        self.assertEqual(audit["read_placement_variable_count"], 4)
        self.assertEqual(audit["path_event_variable_count"], 7)
        self.assertEqual(audit["active_inconsistency_cause_variable_count"], 0)
        self.assertEqual(audit["inactive_inconsistency_cause_variable_count"], 7)
        self.assertFalse(audit["joint_assignments_materialized"])
        self.assertFalse(audit["biological_hard_thresholds_used"])
        self.assertLess(audit["maximum_kbest_separator_entries_upper_bound"], 10_000)


if __name__ == "__main__":
    unittest.main()
