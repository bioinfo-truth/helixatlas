import gzip
import hashlib
import json
import unittest
from pathlib import Path

import numpy as np

from kmer_sphere_v6b_identity_scope import (
    EXPECTED_CHALLENGE,
    MIN_MARKERS_PER_ISLAND,
    EdgeDefinition,
    choose_pair_scope,
    evaluate_edge_member,
    initial_edge_candidates,
    usable_islands,
)


class IdentityScopeAuditTests(unittest.TestCase):
    def test_terminal_and_pair_clade_candidates_have_frozen_meaning(self):
        single_copy = {
            "A": np.asarray([1, 2, 4, 8], dtype=np.uint64),
            "B": np.asarray([2, 3, 4, 9], dtype=np.uint64),
        }
        terminal = EdgeDefinition("A_terminal", "terminal", "A--B", ("A",))
        clade = EdgeDefinition("A--B_pair_clade", "pair_clade", "A--B", ("A", "B"))
        np.testing.assert_array_equal(
            initial_edge_candidates(terminal, single_copy), single_copy["A"]
        )
        np.testing.assert_array_equal(
            initial_edge_candidates(clade, single_copy),
            np.asarray([2, 4], dtype=np.uint64),
        )

    def test_usable_islands_require_three_markers_after_overlap_merge(self):
        positions = np.asarray([10, 11, 12, 80, 81, 140, 141, 142])
        islands = usable_islands(positions)
        self.assertEqual(len(islands), 2)
        self.assertTrue(
            all(row["marker_count"] >= MIN_MARKERS_PER_ISLAND for row in islands)
        )

    def test_pair_scope_requires_symmetric_member_passes(self):
        self.assertEqual(choose_pair_scope([True, True], [True, True]), "terminal")
        self.assertEqual(choose_pair_scope([True, False], [True, True]), "pair_clade")
        self.assertEqual(choose_pair_scope([False, False], [True, False]), "unresolved")

    def test_member_gate_counts_anchors_not_kmers_as_units(self):
        selected = [
            {
                "expanded_survives": True,
                "catalog_delta_survives": True,
                "expanded_island_count": 2,
                "expanded_minimum_island_marker_count": 3,
                "expanded_marker_span": 70,
                "prior_overlap": False,
                "copy_or_panel_violation": False,
            }
            for _ in range(12)
        ]
        self.assertTrue(evaluate_edge_member(selected)["all_pass"])
        selected[0]["expanded_survives"] = False
        self.assertFalse(evaluate_edge_member(selected)["all_pass"])

    def test_frozen_metadata_panel_precedes_sequence_audit(self):
        root = Path(__file__).parent
        panel_path = root / "results/kmer_sphere_v6b_identity_scope_panel.json"
        if not panel_path.exists():
            self.skipTest("frozen v6b metadata panel is absent")
        panel = json.loads(panel_path.read_text())
        self.assertEqual(panel["status"], "frozen_metadata_before_sequence_download")
        self.assertEqual(panel["api"]["assembly_reports"], 1156)
        self.assertEqual(panel["counts"]["catalog_delta_challenge"], 5)
        self.assertEqual(panel["counts"]["fragmented_presence_only"], 157)
        self.assertEqual(panel["challenge_submitter_overlap_with_base"], [])
        challenge = {
            row["accession"]
            for row in panel["assemblies"]
            if row["panel_class"] == "catalog_delta_challenge"
        }
        self.assertEqual(challenge, EXPECTED_CHALLENGE)

    def test_completed_artifacts_are_internally_locked(self):
        root = Path(__file__).parent
        audit_path = root / "results/kmer_sphere_v6b_identity_scope_audit.json"
        if not audit_path.exists():
            self.skipTest("formal v6b audit artifacts are absent")
        audit = json.loads(audit_path.read_text())
        panel_path = root / "results/kmer_sphere_v6b_identity_scope_panel.json"
        manifest_path = (
            root / "results/kmer_sphere_v6b_identity_scope_sequence_manifest.json"
        )
        table_path = root / "results/kmer_sphere_v6b_identity_scope_tables.json.gz"

        def sha256(path: Path) -> str:
            digest = hashlib.sha256()
            with path.open("rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    digest.update(chunk)
            return digest.hexdigest()

        self.assertEqual(audit["panel"]["panel_sha256"], sha256(panel_path))
        self.assertEqual(
            audit["panel"]["sequence_manifest_sha256"], sha256(manifest_path)
        )
        self.assertEqual(audit["panel"]["tables_sha256"], sha256(table_path))
        self.assertEqual(set(audit["pair_scope_decisions"]), {
            "HDE06--1A8_2",
            "HDE04--Ncuspy_516",
        })
        self.assertEqual(
            set(audit["pair_scope_decisions"].values()), {"unresolved"}
        )
        self.assertFalse(audit["advance_to_read_validation"])
        expected_terminal_anchors = {
            "HDE06_terminal": 57,
            "1A8_2_terminal": 95,
            "HDE04_terminal": 48,
            "Ncuspy_516_terminal": 78,
        }
        for edge_id, expected in expected_terminal_anchors.items():
            edge = audit["edges"][edge_id]
            member = edge["member_accessions"][0]
            gate = edge["members"][member]["gate_summary"]
            self.assertEqual(gate["expanded_surviving_anchors"], expected)
            self.assertFalse(gate["all_pass"])
        self.assertEqual(
            audit["catalog_delta_nearest_neighbors"]["HDE06"][0]["accession"],
            "GCF_016803255.1",
        )
        self.assertEqual(
            audit["catalog_delta_nearest_neighbors"]["HDE04"][0]["accession"],
            "GCF_902399905.1",
        )
        with gzip.open(table_path, "rt") as handle:
            tables = json.load(handle)
        for edge in tables.values():
            for member in edge["members"].values():
                for anchor in member["selected_anchors"]:
                    self.assertFalse(anchor["prior_overlap"])
                    self.assertFalse(anchor["copy_or_panel_violation"])


if __name__ == "__main__":
    unittest.main()
