import hashlib
import json
import unittest
from pathlib import Path

from kmer_sphere_v12a2_data_recovery import (
    build_contract,
    evaluate_run,
)


class EmpiricalDataRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(__file__).parent

    def test_contract_keeps_positive_and_control_strata_separate(self):
        contract = build_contract()
        hde06 = [row for row in contract["candidates"]
                 if row["role"] == "HDE06_positive"]
        outside = [row for row in contract["candidates"]
                   if row["role"] == "outside_both_control_candidate"]
        self.assertEqual(len(hde06), 5)
        self.assertEqual(len(outside), 20)
        self.assertEqual(contract["schema_version"], 2)
        self.assertEqual(contract["retrieval"]["biosample_query_field"],
                         "sample_accession")
        self.assertEqual(len({row["biosample"] for row in outside}), 20)
        self.assertTrue(all(row["challenge_distance"] <= row["farther_distance"]
                            for row in outside))
        observed_order = [(row["challenge_distance"], row["farther_distance"],
                           row["assembly_accession"]) for row in outside]
        self.assertEqual(observed_order, sorted(observed_order))

    def test_ena_run_requires_downloadable_paired_wgs(self):
        row = {
            "run_accession": "SRR_TEST",
            "experiment_accession": "SRX_TEST",
            "sample_accession": "SRS_TEST",
            "secondary_sample_accession": "SAMN_TEST",
            "study_accession": "SRP_TEST",
            "instrument_platform": "ILLUMINA",
            "instrument_model": "Illumina NovaSeq 6000",
            "library_strategy": "WGS",
            "library_source": "GENOMIC",
            "library_layout": "PAIRED",
            "read_count": "1000000",
            "base_count": "300000000",
            "fastq_ftp": "ftp/one.fastq.gz;ftp/two.fastq.gz",
            "fastq_bytes": "100;100",
            "fastq_md5": "aaa;bbb",
            "first_public": "2026-01-01",
        }
        result = evaluate_run(row, genome_size=4_000_000)
        self.assertTrue(result["eligible"])
        self.assertEqual(result["mean_read_length"], 150.0)
        self.assertEqual(result["metadata_implied_coverage"], 75.0)

        row["library_strategy"] = "WGA"
        result = evaluate_run(row, genome_size=4_000_000)
        self.assertFalse(result["eligible"])
        self.assertIn("strategy_not_wgs", result["ineligibility_reasons"])

    def test_completed_recovery_preserves_download_gate(self):
        result_path = self.root / "results/kmer_sphere_v12a2_recovery.json"
        if not result_path.exists():
            self.skipTest("formal V12a2 result is absent")
        result = json.loads(result_path.read_text())
        contract = self.root / "results/kmer_sphere_v12a2_contract.json"
        raw = self.root / "results/kmer_sphere_v12a2_ena_raw.json.gz"
        self.assertEqual(result["contract_sha256"],
                         hashlib.sha256(contract.read_bytes()).hexdigest())
        self.assertEqual(result["raw_metadata"]["sha256"],
                         hashlib.sha256(raw.read_bytes()).hexdigest())
        self.assertTrue(result["gates"]["ena_count_reconciled"])
        self.assertFalse(result["reads_downloaded"])
        self.assertFalse(result["advance_to_open_world_claim"])


if __name__ == "__main__":
    unittest.main()
