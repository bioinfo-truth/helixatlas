import json
import unittest
from collections import Counter
from pathlib import Path

from kmer_sphere_v6_identity_audit import file_sha256
from kmer_sphere_v15a_materialized_holdout import (
    CONTRACT_PATH,
    RESOURCE_AUDIT_PATH,
    RESULT_PATH,
    V14_SIGNATURES_PATH,
    _library_design,
)


class V15aMaterializedHoldoutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.v7 = json.loads(
            Path("results/kmer_sphere_v7_neighborhood_panel.json").read_text()
        )
        cls.v14_contract = json.loads(
            Path("results/kmer_sphere_v14_genome_holdout_contract.json").read_text()
        )
        cls.v14_result = json.loads(
            Path("results/kmer_sphere_v14_genome_holdout_validation.json").read_text()
        )
        cls.contract = json.loads(CONTRACT_PATH.read_text())
        cls.result = json.loads(Path("results", RESULT_PATH.name).read_text())

    def test_design_has_frozen_nested_replication_and_unique_random_order(self):
        libraries = _library_design(self.v7, self.v14_contract, self.v14_result)
        self.assertEqual(len(libraries), 136)
        self.assertEqual(
            Counter(row["category"] for row in libraries),
            {"positive_holdout": 128, "strict_negative_holdout": 8},
        )
        self.assertEqual(len({row["library_id"] for row in libraries}), 136)
        self.assertEqual(
            sorted(row["run_order"] for row in libraries), list(range(136))
        )
        cells = Counter(
            (row["test_accession"], row["context"], row["target_depth"])
            for row in libraries
            if row["category"] == "positive_holdout"
        )
        self.assertEqual(set(cells.values()), {2})

    def test_contract_locks_sources_caller_and_leakage_boundary(self):
        self.assertEqual(
            self.contract["status"],
            "frozen_before_v15a_fastq_or_manifest_generation",
        )
        self.assertEqual(len(self.contract["libraries"]), 136)
        self.assertEqual(
            self.contract["caller"]["candidate_id"], "sparse_o8_t8_c050"
        )
        self.assertEqual(
            self.contract["source_artifacts"]["v14_signatures_sha256"],
            file_sha256(V14_SIGNATURES_PATH),
        )
        self.assertTrue(
            all(row["excluded_from_signature"] for row in self.contract["leakage_audit"])
        )

    def test_frozen_v14_reference_classes_preserve_boundary_cells(self):
        classes = Counter(
            row["v14_target_reference"]["classification"]
            for row in self.contract["libraries"]
            if row["v14_target_reference"]
        )
        self.assertEqual(
            classes,
            {"robust_abstain": 58, "robust_call": 48, "boundary": 22},
        )

    def test_result_reconciles_every_materialized_pair_anchor_metric_and_call(self):
        self.assertTrue(self.result["summary"]["all_pass"])
        self.assertEqual(self.result["contract_sha256"], file_sha256(CONTRACT_PATH))
        self.assertEqual(len(self.result["libraries"]), 136)
        self.assertEqual(
            sum(row["parsed_pairs"] for row in self.result["libraries"]), 17_722_042
        )
        self.assertTrue(
            all(
                row["manifest_pairs"] == row["parsed_pairs"]
                and row["anchor_counts_exact"]
                and row["truth_target_metrics"] == row["fastq_target_metrics"]
                and row["truth_calls"] == row["fastq_calls"]
                for row in self.result["libraries"]
            )
        )

    def test_specificity_and_half_x_genome_gates_pass(self):
        strict = [
            row
            for row in self.result["libraries"]
            if row["category"] == "strict_negative_holdout"
        ]
        self.assertEqual(len(strict), 8)
        self.assertTrue(all(not row["fastq_calls"] for row in strict))
        zero = [
            row
            for row in self.result["libraries"]
            if row["category"] == "positive_holdout" and row["target_depth"] == 0
        ]
        self.assertEqual(len(zero), 32)
        self.assertTrue(
            all(row["truth_label"] not in row["fastq_calls"] for row in zero)
        )
        half = [
            row
            for row in self.result["summary"]["sensitivity_cells"]
            if row["target_depth"] == 0.5
        ]
        self.assertEqual(len(half), 4)
        self.assertTrue(
            all(row["genome_calls_2_of_2"] == row["genomes"] == 4 for row in half)
        )

    def test_robust_transport_and_band_shape_match_v14_with_boundary_noise(self):
        gate = self.result["summary"]["gates"]["robust_v14_concordance"]
        self.assertEqual((gate["numerator"], gate["denominator"]), (102, 106))
        self.assertGreaterEqual(gate["value"], 0.90)
        differences = [
            abs(
                row["fastq_median_effective_band_fraction"]
                - row["v14_median_effective_band_fraction"]
            )
            for row in self.result["summary"]["band_comparison"]
        ]
        self.assertLess(max(differences), 0.04)

    def test_read_only_resource_audit_is_locked_and_exact(self):
        path = Path("results", RESOURCE_AUDIT_PATH.name)
        audit = json.loads(path.read_text())
        self.assertEqual(
            self.result["resource_audit"]["sha256"], file_sha256(path)
        )
        self.assertEqual(audit["libraries"], 136)
        self.assertTrue(audit["all_counts_exact"])
        self.assertEqual(audit["count_mismatches"], 0)
        self.assertLess(audit["resource"]["peak_rss_gb"], 16.0)


if __name__ == "__main__":
    unittest.main()
