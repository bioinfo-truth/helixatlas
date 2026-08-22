from __future__ import annotations

import json
import unittest

import kmer_sphere_v21z_source_selection as v21z
from kmer_sphere_v21z_source_selection import (
    ARMS,
    GATES,
    REPO_ROOT,
    SELECTION_AUDIT,
    SOURCE_CONTRACT,
    file_sha256,
    sha256,
)


class V21zSourceSelectionContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.audit = json.loads(SELECTION_AUDIT.read_text())
        cls.contract = json.loads(SOURCE_CONTRACT.read_text())

    def test_frozen_contract_file_is_unchanged(self) -> None:
        # Frozen literal recorded at selection time; the contract is not
        # allowed to hash itself, so integrity lives here (V21b convention).
        self.assertEqual(
            file_sha256(SOURCE_CONTRACT),
            "c586dbd9d581b76c59c74a714d9887d8863216d781cf21302814d95b65813f8a",
        )

    def test_contract_is_frozen_before_any_outcome(self) -> None:
        self.assertEqual(self.contract["status"], "frozen_before_outcomes")
        self.assertFalse(self.contract["qualification_claimed"])
        self.assertFalse(self.contract["outcome_visibility"]["v21z_read_outcomes_seen"])
        self.assertFalse(self.contract["outcome_visibility"]["parameter_grid_searched"])
        self.assertTrue(self.audit["passed"])

    def test_panel_shape_and_arms_are_frozen(self) -> None:
        self.assertEqual(len(self.contract["panel"]), 6)
        accessions = {row["accession"] for row in self.contract["panel"]}
        self.assertEqual(len(accessions), 6)
        self.assertEqual(tuple(self.contract["arms"]), ARMS)
        self.assertEqual(self.contract["expected"]["arm_rows"], 48)
        self.assertEqual(self.contract["expected"]["matched_blocks"], 6)

    def test_gates_and_fixed_parameters_are_frozen(self) -> None:
        for key, value in GATES.items():
            self.assertEqual(self.contract["gates"][key], value)
        self.assertEqual(self.contract["fixed"]["read_length"], 100)
        self.assertEqual(self.contract["fixed"]["insert_mean_bp"], 210)
        self.assertEqual(self.contract["fixed"]["insert_sd_bp"], 10)
        self.assertEqual(self.contract["fixed"]["top_k"], 16)
        self.assertEqual(self.contract["fixed"]["phase_log_weight_per_molecule"], 1.0)

    def test_audit_disjointness_checks_hold(self) -> None:
        self.assertTrue(self.audit["checks"]["zero_exact_accession_overlap"])
        self.assertTrue(self.audit["checks"]["candidate_history_cluster_disjoint"])
        self.assertTrue(self.audit["checks"]["candidate_pair_cluster_disjoint"])
        self.assertLess(
            self.audit["maximum_nonself_candidate_pair_ani"],
            v21z.ANI_CLUSTER_THRESHOLD,
        )
        self.assertFalse(
            set(self.audit["candidate_accessions"])
            & set(self.audit["historical_accessions"])
        )

    def test_source_artifact_hashes_match(self) -> None:
        expected = self.contract["source_artifact_sha256"]
        for path, digest in expected.items():
            self.assertEqual(
                file_sha256(REPO_ROOT / path),
                digest,
                f"source artifact changed: {path}",
            )

    def test_every_locus_is_sequence_structure_validated(self) -> None:
        for row in self.contract["panel"]:
            locus = row["locus"]
            self.assertEqual(locus["copy_count"], 2)
            self.assertGreaterEqual(locus["repeat_length"], v21z.MIN_REPEAT_LENGTH)
            self.assertLessEqual(locus["repeat_length"], v21z.MAX_REPEAT_LENGTH)
            self.assertGreaterEqual(locus["spacer_length"], v21z.MIN_SPACER_BP)
            self.assertLessEqual(locus["spacer_length"], v21z.MAX_SPACER_BP)
            self.assertEqual(locus["path_start"], v21z.PATH_START)
            self.assertEqual(
                locus["path_end"],
                locus["copy2_start"]
                - locus["context_start"]
                + locus["repeat_length"]
                + v21z.DOWNSTREAM_PATH_MARGIN_BP,
            )
            self.assertIsNotNone(locus["unique_replacement"])
            self.assertEqual(
                locus["unique_replacement"]["length"], v21z.UNIQUE_REPLACEMENT_LENGTH
            )

    def test_materialized_panel_reproduces_frozen_loci(self) -> None:
        missing = [
            row["fasta_path"]
            for row in self.contract["panel"]
            if not (REPO_ROOT / row["fasta_path"]).is_file()
        ]
        if missing:
            self.skipTest(
                "requires the materialized V21z FASTA panel "
                f"({len(missing)}/{len(self.contract['panel'])} files missing)"
            )
        for row in self.contract["panel"]:
            contigs = v21z.load_contigs(REPO_ROOT / row["fasta_path"])
            self.assertEqual(
                sha256(REPO_ROOT / row["fasta_path"]), row["fasta_sha256"]
            )
            found = v21z.find_natural_repeat(contigs)
            self.assertIsNotNone(found)
            self.assertEqual(found["copy1_start"], row["locus"]["copy1_start"])
            self.assertEqual(found["copy2_start"], row["locus"]["copy2_start"])
            self.assertEqual(found["repeat_length"], row["locus"]["repeat_length"])
            self.assertEqual(
                found["repeat_sha256"], row["locus"]["repeat_sha256"]
            )
            self.assertEqual(
                found["context_sha256"], row["locus"]["context_sha256"]
            )


if __name__ == "__main__":
    unittest.main()
