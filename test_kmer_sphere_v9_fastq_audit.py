import hashlib
import json
import unittest
from pathlib import Path

from kmer_sphere_v8_read_validation import _marker_index
from kmer_sphere_v9_fastq_audit import (
    _reverse_complement,
    _synthetic_pairs,
    _target_calls,
    scan_pairs,
)


class MaterializedFastqAuditTests(unittest.TestCase):
    def test_reverse_complement(self):
        self.assertEqual(_reverse_complement("ACGTN"), "NACGT")

    def test_synthetic_bandwidth_controls_cross_only_the_intended_gate(self):
        root = Path(__file__).parent
        v8 = json.loads((root / "results/kmer_sphere_v8_read_panel.json").read_text())
        selection = json.loads((root / "results/kmer_sphere_v8b_selection.json").read_text())
        v8["caller"] = selection["selected_candidate"]
        index = _marker_index(v8)
        expected = {
            "broad_eight": ["HDE04"],
            "one_anchor": [],
            "two_anchor": [],
        }
        for kind, calls in expected.items():
            pairs = [row[:2] for row in _synthetic_pairs(
                {"type": kind, "target": "HDE04"}, v8
            )]
            counts = scan_pairs(pairs, *index[:3], len(index[3]))
            self.assertEqual(_target_calls(counts, index[3], v8["caller"])[1], calls)

    def test_panel_is_frozen_before_manifest_generation(self):
        root = Path(__file__).parent
        panel = json.loads((root / "results/kmer_sphere_v9_fastq_panel.json").read_text())
        self.assertEqual(panel["status"], "frozen_before_manifest_or_fastq_generation")
        self.assertEqual(len(panel["libraries"]), 19)
        self.assertEqual(panel["parameters"]["uniform_pairs_per_library"], 10_000)
        self.assertEqual(panel["parameters"]["caller"]["candidate_id"],
                         "sparse_o8_t8_c050")
        self.assertEqual(len({row["seed"] for row in panel["libraries"]}), 19)

    def test_completed_result_is_exact_and_checksum_locked(self):
        root = Path(__file__).parent
        result_path = root / "results/kmer_sphere_v9_fastq_audit.json"
        if not result_path.exists():
            self.skipTest("formal V9 result is absent")
        panel_path = root / "results/kmer_sphere_v9_fastq_panel.json"
        result = json.loads(result_path.read_text())
        self.assertEqual(result["panel_sha256"],
                         hashlib.sha256(panel_path.read_bytes()).hexdigest())
        self.assertTrue(result["all_pass"])
        self.assertTrue(result["advance_to_full_depth_fastq_and_catalog_delta"])
        self.assertEqual(len(result["libraries"]), 19)
        self.assertTrue(all(result["gates"].values()))
        for row in result["libraries"]:
            self.assertEqual(row["manifest_pairs"], row["parsed_pairs"])
            self.assertEqual(row["truth_calls"], row["fastq_calls"])
            self.assertTrue(row["anchor_counts_exact"])
            self.assertEqual(row["differing_anchor_counts"], 0)


if __name__ == "__main__":
    unittest.main()
