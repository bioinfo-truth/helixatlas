import gzip
import hashlib
import json
import unittest
from pathlib import Path

import numpy as np

from kmer_sphere_v6_identity_audit import (
    MARKER_K,
    TARGET_SUBMITTER,
    canonical_codes,
    evaluate_target_gates,
    marker_hits,
    merge_marker_islands,
    select_anchor_windows,
    submitter_split,
)


class IdentityAnchorAuditTests(unittest.TestCase):
    def test_canonical_codes_equate_reverse_complements_and_skip_ambiguity(self):
        left = "ACGTTGCAACGTTGCAACGTTGCAACGTTGC"
        complement = str.maketrans("ACGT", "TGCA")
        right = left.translate(complement)[::-1]
        np.testing.assert_array_equal(
            canonical_codes(left, MARKER_K),
            canonical_codes(right, MARKER_K)[::-1],
        )
        self.assertEqual(len(canonical_codes("A" * 31 + "N" + "C" * 31, 31)), 2)

    def test_submitter_split_is_blocked_and_targets_are_discovery(self):
        self.assertEqual(submitter_split(TARGET_SUBMITTER), "discovery")
        self.assertEqual(submitter_split("Stanford University"), "challenge")
        self.assertEqual(submitter_split("Stanford University"), submitter_split("Stanford University"))

    def test_overlapping_markers_merge_into_one_island(self):
        islands = merge_marker_islands(np.asarray([10, 11, 12, 80, 81]))
        self.assertEqual(len(islands), 2)
        self.assertEqual(islands[0]["marker_count"], 3)
        self.assertEqual(islands[1]["marker_count"], 2)
        adjacent = merge_marker_islands(np.asarray([10, 10 + MARKER_K]))
        self.assertEqual(len(adjacent), 2)

    def test_marker_hits_are_exact_across_contigs(self):
        candidates = np.unique(
            np.concatenate(
                [
                    canonical_codes("A" * 31, 31),
                    canonical_codes("C" * 31, 31),
                    canonical_codes("ACGT" * 8, 31),
                ]
            )
        )
        hits = marker_hits(candidates, ["N" + "A" * 31, "T" * 31])
        self.assertEqual(int(hits.sum()), 1)

    def test_anchor_selection_requires_separated_islands_and_respects_mask(self):
        islands = [[
            {"start": 100, "end": 135, "marker_count": 5},
            {"start": 180, "end": 215, "marker_count": 5},
            {"start": 20_100, "end": 20_135, "marker_count": 5},
            {"start": 20_180, "end": 20_215, "marker_count": 5},
        ]]
        selected = select_anchor_windows(islands, [30_000], {0: [(0, 1_000)]})
        self.assertEqual(len(selected), 1)
        self.assertGreaterEqual(selected[0]["start"], 20_000)

    def test_gates_use_anchor_not_window_pseudoreplication(self):
        selected = [
            {
                "challenge_survives": True,
                "challenge_island_count": 3,
                "prior_overlap": False,
                "copy_or_panel_violation": False,
            }
            for _ in range(12)
        ]
        result = evaluate_target_gates(selected)
        self.assertTrue(result["all_pass"])
        selected[0]["challenge_survives"] = False
        self.assertFalse(evaluate_target_gates(selected)["all_pass"])

    def test_formal_artifacts_are_locked_and_match_frozen_decision(self):
        root = Path(__file__).parent
        audit_path = root / "results/kmer_sphere_v6_identity_anchor_audit.json"
        if not audit_path.exists():
            self.skipTest("formal v6 audit artifacts are not present")
        audit = json.loads(audit_path.read_text())
        panel_path = root / "results/kmer_sphere_v6_identity_anchor_panel.json"
        table_path = root / "results/kmer_sphere_v6_identity_anchor_tables.json.gz"
        tree_path = root / "results/kmer_sphere_v6_identity_anchor_tree.nwk"

        def sha256(path):
            digest = hashlib.sha256()
            with path.open("rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    digest.update(chunk)
            return digest.hexdigest()

        panel = json.loads(panel_path.read_text())
        self.assertEqual(len(panel["assemblies"]), 129)
        self.assertEqual(panel["split_counts"], {"challenge": 17, "discovery": 112})
        self.assertEqual(panel["submitter_overlap"], [])
        self.assertEqual(audit["panel"]["panel_sha256"], sha256(panel_path))
        self.assertEqual(audit["panel"]["tables_sha256"], sha256(table_path))
        self.assertEqual(audit["panel"]["tree_sha256"], sha256(tree_path))
        self.assertFalse(audit["all_pass"])
        self.assertFalse(audit["advance_to_caller"])
        self.assertEqual(audit["targets"]["HDE04"]["gate_summary"]["surviving_anchors"], 131)
        self.assertEqual(audit["targets"]["HDE06"]["gate_summary"]["surviving_anchors"], 51)

        with gzip.open(table_path, "rt") as handle:
            tables = json.load(handle)
        for target in ("HDE04", "HDE06"):
            anchors = tables[target]["selected_anchors"]
            self.assertTrue(anchors)
            self.assertFalse(any(row["prior_overlap"] for row in anchors))
            self.assertFalse(any(row["copy_or_panel_violation"] for row in anchors))
            by_contig = {}
            for row in anchors:
                by_contig.setdefault(row["contig_index"], []).append(row["center"])
            for centers in by_contig.values():
                self.assertTrue(
                    all(right - left >= 10_000 for left, right in zip(centers, centers[1:]))
                )


if __name__ == "__main__":
    unittest.main()
