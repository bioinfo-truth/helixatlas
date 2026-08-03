import hashlib
import json
import unittest
from pathlib import Path

import numpy as np

from kmer_sphere_v8b_aggregation import (
    candidate_calls,
    candidate_grid,
    evidence_metrics,
    select_candidate,
)


class SparseCrossAnchorAggregationTests(unittest.TestCase):
    def test_candidate_grid_is_complete_and_unique(self):
        candidates = candidate_grid()
        self.assertEqual(len(candidates), 28)
        self.assertEqual(len({row["candidate_id"] for row in candidates}), 28)
        sparse = [row for row in candidates if row["mode"] == "sparse_cross_anchor"]
        self.assertEqual(
            {
                (
                    row["minimum_occupied_anchors"],
                    row["minimum_total_phased_fragments"],
                    row["maximum_single_anchor_fraction"],
                )
                for row in sparse
            },
            {
                (occupied, total, concentration)
                for occupied in (3, 5, 8)
                for total in (3, 5, 8)
                for concentration in (0.5, 0.7, 1.0)
            },
        )

    def test_metrics_distinguish_distributed_and_concentrated_evidence(self):
        concentrated = evidence_metrics(np.asarray([20, 20, 0, 0]))
        distributed = evidence_metrics(np.ones(8, dtype=int))
        self.assertEqual(concentrated["anchors_with_any_phased_fragment"], 2)
        self.assertEqual(concentrated["total_phased_fragments"], 40)
        self.assertEqual(concentrated["maximum_single_anchor_fraction"], 0.5)
        self.assertEqual(concentrated["effective_anchor_count"], 2.0)
        self.assertEqual(distributed["anchors_with_any_phased_fragment"], 8)
        self.assertEqual(distributed["effective_anchor_count"], 8.0)
        self.assertEqual(distributed["occupied_anchor_bandwidth_cv"], 0.0)

    def test_sparse_rule_pools_singletons_but_rejects_two_anchor_spike(self):
        candidate = {
            "candidate_id": "test",
            "mode": "sparse_cross_anchor",
            "minimum_occupied_anchors": 8,
            "minimum_total_phased_fragments": 8,
            "maximum_single_anchor_fraction": 0.5,
        }
        target = {
            "HDE04": evidence_metrics(np.ones(8, dtype=int)),
            "HDE06": evidence_metrics(np.asarray([20, 20, 0, 0])),
        }
        self.assertEqual(candidate_calls(target, candidate), ["HDE04"])

    def test_selection_is_deterministic_and_prefers_frozen_strictness_order(self):
        def result(candidate, low=0.8):
            gates = {
                "HDE04_low_sensitivity": {"value": low},
                "HDE06_low_sensitivity": {"value": low},
                "dual_positive_complete_calls": {"value": 1.0},
            }
            return {
                "candidate": candidate,
                "gate_summary": {"all_pass": True, "gates": gates},
            }

        candidates = [
            {
                "candidate_id": "loose",
                "mode": "sparse_cross_anchor",
                "minimum_occupied_anchors": 3,
                "minimum_total_phased_fragments": 3,
                "maximum_single_anchor_fraction": 1.0,
            },
            {
                "candidate_id": "strict",
                "mode": "sparse_cross_anchor",
                "minimum_occupied_anchors": 8,
                "minimum_total_phased_fragments": 8,
                "maximum_single_anchor_fraction": 0.5,
            },
        ]
        selected, ranking = select_candidate([result(row) for row in candidates])
        self.assertEqual(selected["candidate_id"], "strict")
        self.assertEqual(ranking, ["strict", "loose"])

    def test_frozen_panel_separates_development_and_heldout_seeds(self):
        root = Path(__file__).parent
        path = root / "results/kmer_sphere_v8b_aggregation_panel.json"
        if not path.exists():
            self.skipTest("frozen v8b panel is absent")
        panel = json.loads(path.read_text())
        self.assertEqual(
            panel["status"],
            "frozen_before_v8b_development_replay_and_heldout_generation",
        )
        self.assertEqual(len(panel["development_libraries"]), 102)
        self.assertEqual(len(panel["heldout_libraries"]), 108)
        development_seeds = {row["seed"] for row in panel["development_libraries"]}
        heldout_seeds = {row["seed"] for row in panel["heldout_libraries"]}
        self.assertFalse(development_seeds & heldout_seeds)
        two_anchor = [
            row
            for row in panel["heldout_libraries"]
            if row["condition"] == "two_anchor_phased_spike"
        ]
        self.assertEqual(len(two_anchor), 6)
        self.assertTrue(all(len(row["spike"]["anchors"]) == 2 for row in two_anchor))

    def test_completed_artifacts_are_locked_and_decision_consistent(self):
        root = Path(__file__).parent
        development_path = root / "results/kmer_sphere_v8b_development.json"
        selection_path = root / "results/kmer_sphere_v8b_selection.json"
        heldout_path = root / "results/kmer_sphere_v8b_heldout.json"
        if not heldout_path.exists():
            self.skipTest("formal v8b held-out result is absent")
        development = json.loads(development_path.read_text())
        selection = json.loads(selection_path.read_text())
        heldout = json.loads(heldout_path.read_text())
        self.assertTrue(development["v8_baseline_replay_exact"])
        self.assertEqual(development["selected_candidate_id"], "sparse_o8_t8_c050")
        self.assertEqual(len(development["feasible_ranking"]), 27)
        self.assertEqual(
            selection["development_sha256"],
            hashlib.sha256(development_path.read_bytes()).hexdigest(),
        )
        self.assertEqual(
            heldout["selection_sha256"],
            hashlib.sha256(selection_path.read_bytes()).hexdigest(),
        )
        self.assertEqual(
            heldout["advance_to_materialized_fastq"],
            heldout["selected_gate_summary"]["all_pass"],
        )
        self.assertEqual(len(heldout["evidence"]), 108)
        self.assertTrue(heldout["selected_gate_summary"]["all_pass"])
        self.assertTrue(heldout["advance_to_materialized_fastq"])
        gates = heldout["selected_gate_summary"]["gates"]
        for label, denominator in (("HDE04", 14), ("HDE06", 5)):
            self.assertEqual(gates[f"{label}_low_sensitivity"]["numerator"], denominator)
            self.assertEqual(gates[f"{label}_low_sensitivity"]["denominator"], denominator)
            self.assertEqual(gates[f"{label}_false_positive_calls"]["value"], 0)
        self.assertEqual(gates["mechanism_control_calls"]["value"], 0)
        self.assertEqual(
            gates["two_anchor_concentration_control_calls"]["value"],
            0,
        )


if __name__ == "__main__":
    unittest.main()
