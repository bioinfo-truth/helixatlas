import gzip
import json
import unittest
from collections import Counter

import numpy as np

from kmer_sphere_v6_identity_audit import MARKER_K, canonical_codes_with_positions, file_sha256
from kmer_sphere_v15b_flank_continuity import (
    CONTRACT_PATH,
    DEVELOPMENT_PATH,
    HELDOUT_PATH,
    MARKERS_PATH,
    SELECTION_PATH,
    branch_relaxed_call,
    candidate_grid,
    rescue_call,
    scan_pairs_with_flanks,
)


class V15bFlankContinuityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.contract = json.loads(CONTRACT_PATH.read_text())
        cls.development = json.loads(DEVELOPMENT_PATH.read_text())
        cls.selection = json.loads(SELECTION_PATH.read_text())
        cls.heldout = json.loads(HELDOUT_PATH.read_text())
        with gzip.open(MARKERS_PATH, "rt") as handle:
            cls.markers = json.load(handle)

    def test_contract_freezes_balanced_genome_level_split_and_grid(self):
        self.assertEqual(self.contract["status"], "frozen_before_v15b_flank_outcomes")
        self.assertEqual(len(candidate_grid()), 36)
        counts = Counter((row["partition"], row["category"]) for row in self.contract["libraries"])
        self.assertEqual(counts[("development", "positive_holdout")], 64)
        self.assertEqual(counts[("heldout", "positive_holdout")], 64)
        self.assertEqual(counts[("development", "strict_negative_holdout")], 4)
        self.assertEqual(counts[("heldout", "strict_negative_holdout")], 4)
        genomes = {
            partition: {row["test_accession"] for row in self.contract["libraries"] if row["partition"] == partition}
            for partition in ("development", "heldout")
        }
        self.assertTrue(genomes["development"].isdisjoint(genomes["heldout"]))

    def test_training_only_markers_exclude_test_and_have_both_sides(self):
        self.assertEqual(self.markers["contract_sha256"], file_sha256(CONTRACT_PATH))
        self.assertEqual(len(self.markers["folds"]), 12)
        for row in self.markers["audit"]:
            self.assertEqual(len(row["excluded_accessions"]), 1)
            self.assertIn(row["excluded_accessions"][0], row["fold_id"])
            self.assertGreaterEqual(row["flank_callable_anchors"], 58)
            self.assertGreaterEqual(row["minimum_left_markers"], 5)
            self.assertGreaterEqual(row["minimum_right_markers"], 5)

    def test_pair_scanner_requires_two_branch_islands_but_links_any_branch_marker(self):
        rng = np.random.default_rng(20260806)
        r1 = "".join(rng.choice(list("ACGT"), 150))
        r2 = "".join(rng.choice(list("ACGT"), 150))
        c1, _ = canonical_codes_with_positions(r1, MARKER_K)
        c2, _ = canonical_codes_with_positions(r2, MARKER_K)
        branch_rows = sorted([(int(c1[4]), 0, 0), (int(c1[40]), 0, 1)])
        flank_code = next(int(code) for code in c2 if int(code) not in {x[0] for x in branch_rows})
        branch_index = (
            np.asarray([x[0] for x in branch_rows], dtype=np.uint64),
            np.asarray([0, 0], dtype=np.int32),
            np.asarray([x[2] for x in branch_rows], dtype=np.int16),
            [("HDE04", "a0")],
        )
        flank_index = (
            np.asarray([flank_code], dtype=np.uint64),
            np.asarray([0], dtype=np.int32),
            np.asarray([0], dtype=np.int8),
        )
        branch, left, right = scan_pairs_with_flanks([(r1, r2)], branch_index, flank_index)
        self.assertEqual((branch.tolist(), left.tolist(), right.tolist()), ([1], [1], [0]))

    def test_selection_is_locked_to_development_before_heldout(self):
        self.assertEqual(self.selection["development_sha256"], file_sha256(DEVELOPMENT_PATH))
        self.assertEqual(self.selection["selected_candidate"]["candidate_id"], "flank_o6_t6_s2_u4")
        outcome = self.selection["selected_development_outcome"]
        self.assertEqual((outcome["baseline_quarter_x_target_calls"], outcome["quarter_x_target_calls"]), (12, 15))
        self.assertTrue(outcome["eligible"])
        self.assertEqual(sum(row["branch_counts_exact"] for row in self.development["libraries"]), 68)

    def test_heldout_frozen_gates_pass_and_branch_transport_is_exact(self):
        self.assertTrue(self.heldout["all_pass"])
        self.assertTrue(all(gate["pass"] for gate in self.heldout["gates"].values()))
        self.assertEqual(sum(row["branch_counts_exact"] for row in self.heldout["heldout_libraries"]), 68)
        gain = self.heldout["gates"]["added_quarter_x_calls"]
        self.assertEqual((gain["baseline"], gain["selected"], gain["value"]), (11, 14, 3))
        self.assertEqual(self.heldout["gates"]["half_x_target_misses"]["value"], 0)

    def test_matched_ablation_prevents_overattributing_gain_to_flanks(self):
        ablation = self.heldout["matched_ablation"]
        self.assertIn("descriptive", ablation["status"])
        self.assertEqual(
            ablation["quarter_x"]["heldout"],
            {"baseline": 11, "branch_relaxed": 14, "flank_composite": 14, "seeds": 16},
        )
        self.assertEqual(len(ablation["flank_vetoes"]), 1)
        veto = ablation["flank_vetoes"][0]
        self.assertEqual((veto["target_depth"], veto["truth_label"]), (0.1, "HDE06"))

    def test_flank_rule_is_stricter_than_matched_branch_relaxation(self):
        candidate = self.selection["selected_candidate"]
        metrics = {
            "anchors_with_any_phased_fragment": 6,
            "total_phased_fragments": 6,
            "maximum_single_anchor_fraction": 1 / 6,
            "left_linked_anchors": 1,
            "right_linked_anchors": 7,
            "linked_union_anchors": 8,
        }
        self.assertTrue(branch_relaxed_call(metrics, candidate))
        self.assertFalse(rescue_call(metrics, candidate))


if __name__ == "__main__":
    unittest.main()
