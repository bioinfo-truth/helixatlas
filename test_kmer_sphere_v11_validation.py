import hashlib
import json
import unittest
from pathlib import Path

import numpy as np

from kmer_sphere_v6_identity_audit import canonical_codes
from kmer_sphere_v8_read_validation import _marker_index
from kmer_sphere_v11_validation import (
    ExactPatternOracle,
    decode_canonical_code,
    reverse_complement,
)


class IndependentOracleBreadthTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(__file__).parent

    def test_code_decoder_round_trips_numeric_canonical_encoding(self):
        v8 = json.loads((self.root / "results/kmer_sphere_v8_read_panel.json").read_text())
        codes, _, _, _ = _marker_index(v8)
        for code in codes[::503]:
            sequence = decode_canonical_code(int(code))
            self.assertEqual(int(canonical_codes(sequence, 31)[0]), int(code))
            self.assertEqual(len(sequence), 31)

    def test_independent_oracle_requires_two_islands_in_one_pair(self):
        v8 = json.loads((self.root / "results/kmer_sphere_v8_read_panel.json").read_text())
        codes, anchors, islands, anchor_keys = _marker_index(v8)
        oracle = ExactPatternOracle(codes, anchors, islands, len(anchor_keys))
        anchor = v8["signatures"]["HDE04"][0]
        sequence = anchor["sequence"][:150]
        counts = oracle.count_pairs([(sequence, "A" * 150)])
        index = anchor_keys.index(("HDE04", anchor["anchor_id"]))
        self.assertEqual(int(counts[index]), 1)
        marker = decode_canonical_code(anchor["markers"][0]["code"])
        single_island = marker.ljust(150, "A")
        counts = oracle.count_pairs([(single_island, "A" * 150)])
        self.assertEqual(int(counts[index]), 0)
        self.assertEqual(reverse_complement(reverse_complement(marker)), marker)

    def test_frozen_panel_contains_independent_units_and_controls(self):
        panel = json.loads((self.root / "results/kmer_sphere_v11_panel.json").read_text())
        self.assertEqual(panel["status"],
                         "frozen_before_v11_oracle_or_breadth_outcomes")
        self.assertFalse(panel["oracle"]["uses_numeric_scan_pairs"])
        self.assertEqual(panel["oracle"]["expected_library_anchor_comparisons"], 4731)
        representatives = [row for row in panel["libraries"]
                           if row["category"] == "low_abundance_representative"]
        boundaries = [row for row in panel["libraries"]
                      if row["category"] == "nearest_outside_control"]
        self.assertEqual(len(representatives), 19)
        self.assertEqual(len({row["target_accession"] for row in representatives}), 19)
        self.assertEqual(len(boundaries), 4)
        self.assertEqual(len({row["seed"] for row in panel["libraries"]}), 23)

    def test_completed_result_passes_both_arms_without_open_world_claim(self):
        result_path = self.root / "results/kmer_sphere_v11_validation.json"
        if not result_path.exists():
            self.skipTest("formal V11 result is absent")
        panel_path = self.root / "results/kmer_sphere_v11_panel.json"
        result = json.loads(result_path.read_text())
        self.assertEqual(result["panel_sha256"],
                         hashlib.sha256(panel_path.read_bytes()).hexdigest())
        self.assertTrue(result["oracle_summary"]["all_pass"])
        self.assertTrue(result["breadth_summary"]["all_pass"])
        self.assertTrue(result["all_pass"])
        self.assertFalse(result["advance_to_open_world_claim"])
        self.assertEqual(len(result["oracle_libraries"]), 19)
        self.assertEqual(len(result["breadth_libraries"]), 23)
        self.assertTrue(all(row["differing_anchor_counts"] == 0
                            for row in result["oracle_libraries"]))
        representatives = [row for row in result["breadth_libraries"]
                           if row["category"] == "low_abundance_representative"]
        self.assertEqual(sum(row["fastq_calls"] == row["expected_labels"]
                             for row in representatives), 19)
        self.assertEqual(result["breadth_summary"]["absent_label_false_calls"],
                         {"HDE04": 0, "HDE06": 0})


if __name__ == "__main__":
    unittest.main()
