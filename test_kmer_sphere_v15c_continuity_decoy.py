import json
import unittest
from collections import Counter, defaultdict

from kmer_sphere_v6_identity_audit import file_sha256
from kmer_sphere_v15c_continuity_decoy import (
    BROKEN_TOPOLOGIES,
    CONTRACT_PATH,
    RESULT_PATH,
    TOPOLOGIES,
    _source_paths,
)


class V15cContinuityDecoyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.contract = json.loads(CONTRACT_PATH.read_text())
        cls.result = json.loads(RESULT_PATH.read_text())

    def test_contract_freezes_paired_blocks_and_balanced_topologies(self):
        self.assertEqual(self.contract["status"], "frozen_before_v15c_sequence_generation")
        self.assertEqual(len(self.contract["blocks"]), 24)
        self.assertEqual(len(self.contract["libraries"]), 120)
        self.assertEqual(Counter(row["topology"] for row in self.contract["libraries"]), {name: 24 for name in TOPOLOGIES})
        by_block = defaultdict(list)
        for row in self.contract["libraries"]:
            by_block[row["block_id"]].append(row)
        for rows in by_block.values():
            self.assertEqual({row["topology"] for row in rows}, set(TOPOLOGIES))
            self.assertEqual(len({tuple(row["anchor_ids"]) for row in rows}), 1)
            self.assertEqual(len({tuple(row["balanced_sides"]) for row in rows}), 1)
            self.assertEqual(len({row["pair_count"] for row in rows}), 1)

    def test_contract_locks_all_source_hashes_and_v15b_rules(self):
        for key, path in _source_paths().items():
            self.assertEqual(self.contract["source_artifacts"][key], file_sha256(path))
        self.assertEqual(self.contract["production_baseline"]["candidate_id"], "sparse_o8_t8_c050")
        self.assertEqual(self.contract["flank_composite"]["candidate_id"], "flank_o6_t6_s2_u4")
        self.assertEqual(self.contract["matched_branch_relaxation"]["minimum_occupied_anchors"], 6)

    def test_every_library_has_exact_frozen_bandwidth_and_topology(self):
        self.assertEqual(self.result["contract_sha256"], file_sha256(CONTRACT_PATH))
        self.assertEqual(len(self.result["libraries"]), 120)
        self.assertTrue(all(row["topology_exact"] for row in self.result["libraries"]))
        for row in self.result["libraries"]:
            metrics = row["target_metrics"]
            self.assertEqual(metrics["anchors_with_any_phased_fragment"], row["bandwidth"])
            self.assertEqual(metrics["total_phased_fragments"], row["bandwidth"])
            self.assertEqual(row["observed_pairs"], 3 * row["bandwidth"])

    def test_matched_branch_calls_all_and_flank_separates_topology(self):
        for row in self.result["libraries"]:
            label = row["truth_label"]
            self.assertNotIn(label, row["production_baseline_calls"])
            self.assertIn(label, row["branch_relaxed_calls"])
            self.assertEqual(
                label in row["flank_composite_calls"],
                row["topology"] == "balanced_linked_control",
            )

    def test_balanced_unlinked_is_the_same_density_linkage_control(self):
        table = {row["topology"]: row for row in self.result["summary"]["topology_table"]}
        unlinked = table["balanced_unlinked_broken"]
        linked = table["balanced_linked_control"]
        self.assertEqual((unlinked["branch_relaxed_calls"], linked["branch_relaxed_calls"]), (24, 24))
        self.assertEqual((unlinked["flank_composite_calls"], linked["flank_composite_calls"]), (0, 24))
        self.assertEqual((unlinked["median_left_links"], unlinked["median_right_links"]), (0.0, 0.0))
        self.assertGreater(linked["median_left_links"], 0)
        self.assertGreater(linked["median_right_links"], 0)

    def test_all_frozen_gates_and_paired_blocks_pass(self):
        self.assertTrue(self.result["summary"]["all_pass"])
        self.assertTrue(all(gate["pass"] for gate in self.result["summary"]["gates"].values()))
        self.assertEqual(sum(row["fully_discriminated"] for row in self.result["summary"]["block_audit"]), 24)
        self.assertEqual(self.result["summary"]["gates"]["broken_flank_false_calls"]["value"], 0)
        self.assertEqual(self.result["summary"]["gates"]["linked_flank_misses"]["value"], 0)

    def test_decision_demonstrates_mechanism_without_promoting_caller(self):
        self.assertTrue(self.result["decision"]["mechanism_demonstrated"])
        self.assertFalse(self.result["decision"]["promote_caller"])
        self.assertEqual(self.result["resource"]["synthetic_pairs"], 2340)


if __name__ == "__main__":
    unittest.main()
