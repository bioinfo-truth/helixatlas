import gzip
import hashlib
import json
import unittest
from pathlib import Path

import numpy as np

from kmer_sphere_v7_neighborhood_audit import (
    MIN_BOUNDARY_GAP,
    _popcount,
    _quality_class,
    evaluate_target,
    marker_copy_counts,
    select_adaptive_neighborhood,
)


class NeighborhoodAuditTests(unittest.TestCase):
    def test_quality_rule_uses_completeness_and_allows_missing_contamination(self):
        self.assertEqual(
            _quality_class({"completeness": 99.0, "contamination": None}),
            "core_reference_quality",
        )
        self.assertEqual(
            _quality_class({"completeness": 99.0, "contamination": 5.1}),
            "presence_only_quality",
        )
        self.assertEqual(
            _quality_class({"completeness": 94.9, "contamination": 0.0}),
            "presence_only_quality",
        )

    def test_adaptive_neighborhood_selects_largest_admissible_nonself_gap(self):
        names = ["T", "A", "B", "C", "D"]
        distances = np.asarray(
            [
                [0.0, 0.20, 0.25, 0.60, 0.85],
                [0.20, 0.0, 0.10, 0.50, 0.80],
                [0.25, 0.10, 0.0, 0.45, 0.75],
                [0.60, 0.50, 0.45, 0.0, 0.30],
                [0.85, 0.80, 0.75, 0.30, 0.0],
            ],
            dtype=np.float32,
        )
        result = select_adaptive_neighborhood(names, distances, "T")
        self.assertEqual(result["members"], ["A", "B", "T"])
        self.assertAlmostEqual(result["boundary"]["gap"], 0.35, places=6)
        self.assertGreaterEqual(result["boundary"]["gap"], MIN_BOUNDARY_GAP)

    def test_marker_copy_counts_distinguishes_single_and_repeated_candidates(self):
        candidates = np.asarray([0, 1], dtype=np.uint64)
        # Canonical A*31 is code 0 and occurs four times in A*34; code 1 is absent.
        counts = marker_copy_counts(candidates, ["A" * 34])
        self.assertEqual(int(counts[0]), 4)
        self.assertEqual(int(counts[1]), 0)

    def test_submitter_bit_popcount_is_vectorized(self):
        values = np.asarray([0, 1, 3, 7, 15], dtype=np.uint64)
        np.testing.assert_array_equal(_popcount(values), [0, 1, 2, 3, 4])

    def test_target_gate_uses_anchor_units_and_symmetric_survival_rules(self):
        selected = [
            {
                "challenge_survives": True,
                "challenge_island_count": 2,
                "challenge_minimum_island_marker_count": 3,
                "challenge_marker_span": 70,
                "prior_overlap": False,
                "scope_rule_violation": False,
            }
            for _ in range(12)
        ]
        self.assertTrue(evaluate_target(selected, 0.2)["all_pass"])
        selected[0]["challenge_survives"] = False
        self.assertFalse(evaluate_target(selected, 0.2)["all_pass"])

    def test_frozen_panel_has_all_quality_aware_neighborhood_units(self):
        root = Path(__file__).parent
        panel_path = root / "results/kmer_sphere_v7_neighborhood_panel.json"
        if not panel_path.exists():
            self.skipTest("frozen v7 panel is absent")
        panel = json.loads(panel_path.read_text())
        self.assertEqual(panel["status"], "frozen_distance_design_before_edge_marker_scan")
        self.assertEqual(panel["counts"]["assemblies"], 292)
        self.assertEqual(panel["counts"]["core_reference_quality"], 287)
        self.assertEqual(panel["counts"]["presence_only_quality"], 5)
        self.assertEqual(len(panel["neighborhoods"]["HDE06"]["members"]), 5)
        self.assertEqual(len(panel["neighborhoods"]["HDE04"]["members"]), 46)
        self.assertGreaterEqual(
            panel["neighborhoods"]["HDE06"]["boundary"]["gap"], MIN_BOUNDARY_GAP
        )
        self.assertGreaterEqual(
            panel["neighborhoods"]["HDE04"]["boundary"]["gap"], MIN_BOUNDARY_GAP
        )

    def test_completed_artifacts_are_locked(self):
        root = Path(__file__).parent
        audit_path = root / "results/kmer_sphere_v7_neighborhood_audit.json"
        if not audit_path.exists():
            self.skipTest("formal v7 artifacts are absent")
        audit = json.loads(audit_path.read_text())
        panel_path = root / "results/kmer_sphere_v7_neighborhood_panel.json"
        table_path = root / "results/kmer_sphere_v7_neighborhood_tables.json.gz"
        graph_path = root / "results/kmer_sphere_v7_neighborhood_graph.graphml"

        def sha256(path: Path) -> str:
            digest = hashlib.sha256()
            with path.open("rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    digest.update(chunk)
            return digest.hexdigest()

        self.assertEqual(audit["panel"]["panel_sha256"], sha256(panel_path))
        self.assertEqual(audit["panel"]["tables_sha256"], sha256(table_path))
        self.assertEqual(audit["panel"]["graph_sha256"], sha256(graph_path))
        self.assertTrue(audit["all_pass"])
        self.assertTrue(audit["advance_to_neighborhood_read_validation"])
        self.assertEqual(
            audit["targets"]["HDE06"]["gate_summary"][
                "presence_only_surviving_anchors"
            ],
            141,
        )
        self.assertEqual(
            audit["targets"]["HDE04"]["gate_summary"][
                "presence_only_surviving_anchors"
            ],
            108,
        )
        self.assertEqual(
            audit["targets"]["HDE06"]["marker_metrics"][
                "minimum_core_member_support"
            ],
            4,
        )
        self.assertEqual(
            audit["targets"]["HDE04"]["marker_metrics"][
                "minimum_core_member_support"
            ],
            37,
        )
        with gzip.open(table_path, "rt") as handle:
            tables = json.load(handle)
        self.assertEqual(set(tables), {"HDE04", "HDE06"})
        for target in tables.values():
            for anchor in target["selected_anchors"]:
                self.assertFalse(anchor["prior_overlap"])
                self.assertFalse(anchor["scope_rule_violation"])


if __name__ == "__main__":
    unittest.main()
