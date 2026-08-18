from __future__ import annotations

import unittest

from helixatlas_path.evidence_closure import (
    _trace_language_summary,
    audit_completed_evidence_closure,
    certify_evidence_languages,
)


class EvidenceClosureAuditTests(unittest.TestCase):
    def setUp(self) -> None:
        self.a = ("AAA", "AAT")
        self.b = ("AAT", "ATT")
        self.evidence = {
            "classes": [
                {"class_id": "edge-a", "edges": [self.a]},
                {"class_id": "link-ab", "edges": [self.a, self.b]},
            ],
            "class_limit_exceeded": False,
        }

    def test_all_classes_require_a_completed_covering_path(self) -> None:
        result = audit_completed_evidence_closure([
            {"sequence": "AAATT", "edges": [self.a, self.b]}
        ], self.evidence)
        self.assertTrue(result["evidence_closed"])
        self.assertEqual(result["covered_class_count"], 2)

    def test_partial_event_coverage_is_search_incomplete(self) -> None:
        result = audit_completed_evidence_closure([
            {"sequence": "AAAT", "edges": [self.a]}
        ], self.evidence)
        self.assertFalse(result["evidence_closed"])
        self.assertEqual(result["uncovered_class_ids"], ["link-ab"])

    def test_class_limit_prevents_closure(self) -> None:
        evidence = {**self.evidence, "class_limit_exceeded": True}
        result = audit_completed_evidence_closure([
            {"sequence": "AAATT", "edges": [self.a, self.b]}
        ], evidence)
        self.assertFalse(result["evidence_closed"])

    def test_product_automaton_reports_multiple_paths_without_ranking(self) -> None:
        graph = {
            "AA": {"AC": object(), "AT": object()},
            "AC": {"CC": object()},
            "AT": {"TT": object()},
            "CC": {"CG": object()},
            "TT": {"TG": object()},
            "CG": {"GG": object()},
            "TG": {"GG": object()},
        }
        result = _trace_language_summary(
            graph, "AA", "GG", 4, ((("AA", "AC"),),)
        )
        self.assertEqual(result["compatible_path_count_capped"], 1)
        self.assertTrue(result["unique_identity"])
        self.assertFalse(result["rank_pruning_used"])

        unconstrained = _trace_language_summary(graph, "AA", "GG", 4, ())
        self.assertEqual(unconstrained["compatible_path_count_capped"], 2)
        self.assertFalse(unconstrained["unique_identity"])

    def test_empty_evidence_is_not_vacuously_called_closed(self) -> None:
        result = certify_evidence_languages({
            "classes": [], "class_limit_exceeded": False
        })
        self.assertEqual(result["status"], "no_replicated_event_evidence")
        self.assertFalse(result["evidence_closed"])


if __name__ == "__main__":
    unittest.main()
