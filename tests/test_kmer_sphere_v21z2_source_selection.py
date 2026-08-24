from __future__ import annotations

import json
import unittest

import kmer_sphere_v21z2_source_selection as v21z2


class V21z2SourceSelectionContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.audit = json.loads(v21z2.SELECTION_AUDIT.read_text())
        cls.contract = json.loads(v21z2.SOURCE_CONTRACT.read_text())

    def test_frozen_contract_file_is_unchanged(self) -> None:
        self.assertEqual(
            v21z2.v21z.file_sha256(v21z2.SOURCE_CONTRACT),
            "dce0e21fb01ad7edcdafe8cdae53a6d7373fe69b5783cf88708792075af42543",
        )

    def test_panel_is_fresh_and_disjoint(self) -> None:
        self.assertEqual(len(self.contract["panel"]), 6)
        accessions = {row["accession"] for row in self.contract["panel"]}
        self.assertEqual(len(accessions), 6)
        self.assertTrue(self.audit["passed"])
        self.assertTrue(self.audit["checks"]["zero_exact_accession_overlap"])
        self.assertTrue(self.audit["checks"]["candidate_history_cluster_disjoint"])
        self.assertTrue(self.audit["checks"]["candidate_pair_cluster_disjoint"])
        self.assertEqual(
            self.audit["revealed_v21z_accessions"],
            ["GCF_003330865.1", "GCF_023983615.1", "GCF_026250525.1", "GCF_028021195.1", "GCF_049674955.1", "GCF_050209195.1"],
        )
        self.assertTrue(
            accessions.isdisjoint(set(self.audit["revealed_v21z_accessions"]))
        )

    def test_gates_and_geometry_invariant_are_frozen(self) -> None:
        self.assertEqual(self.contract["gates"]["maximum_placement_network_assignment_count"], 18)
        self.assertEqual(self.contract["fixed"]["geometry_invariant"], "realized_insert_210_bp_exact")
        self.assertEqual(self.contract["fixed"]["insert_mean_bp"], 210)
        self.assertEqual(self.contract["fixed"]["read_length"], 100)
        self.assertEqual(self.contract["expected"]["matched_blocks"], 6)
        self.assertEqual(self.contract["expected"]["arm_rows"], 48)

    def test_every_locus_is_structure_validated(self) -> None:
        for row in self.contract["panel"]:
            locus = row["locus"]
            self.assertEqual(locus["copy_count"], 2)
            self.assertGreaterEqual(locus["repeat_length"], 120)
            self.assertLessEqual(locus["repeat_length"], 300)
            self.assertGreaterEqual(locus["spacer_length"], 40)
            self.assertLessEqual(locus["spacer_length"], 800)
            self.assertEqual(
                locus["unique_replacement"]["length"], locus["repeat_length"]
            )


if __name__ == "__main__":
    unittest.main()
