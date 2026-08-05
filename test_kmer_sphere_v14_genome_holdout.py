import gzip
import json
import unittest
from collections import Counter
from pathlib import Path

from kmer_sphere_v6_identity_audit import file_sha256
from kmer_sphere_v14_genome_holdout import (
    CONTRACT_PATH,
    SIGNATURES_PATH,
    _aggregate,
    _holdout_folds,
    _library_design,
    _wilson,
)


class V14GenomeHoldoutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = json.loads(
            Path("results/kmer_sphere_v7_neighborhood_panel.json").read_text()
        )

    def test_fold_design_separates_holdouts_from_reference_controls(self):
        folds = _holdout_folds(self.panel)
        counts = Counter(row["category"] for row in folds)
        self.assertEqual(
            counts,
            {
                "positive_holdout": 12,
                "strict_negative_holdout": 8,
                "reference_process_control": 2,
            },
        )
        for row in folds:
            if row["category"] == "reference_process_control":
                self.assertEqual(row["excluded_accessions"], [])
                self.assertTrue(row["leakage_expected"])
            else:
                self.assertEqual(
                    row["excluded_accessions"], [row["test_accession"]]
                )

    def test_library_design_nests_seeds_and_randomizes_unique_ids(self):
        libraries = _library_design(_holdout_folds(self.panel))
        self.assertEqual(len(libraries), 540)
        self.assertEqual(len({row["library_id"] for row in libraries}), 540)
        self.assertEqual(
            sorted(row["run_order"] for row in libraries), list(range(540))
        )
        cells = Counter(
            (row["test_accession"], row["context"], row["target_depth"])
            for row in libraries
            if row["category"] == "positive_holdout"
        )
        self.assertEqual(set(cells.values()), {3})

    def test_wilson_interval_contains_observed_fraction(self):
        interval = _wilson(7, 8)
        self.assertIsNotNone(interval)
        self.assertLess(interval[0], 7 / 8)
        self.assertGreater(interval[1], 7 / 8)
        self.assertIsNone(_wilson(0, 0))

    def test_aggregate_uses_two_of_three_seeds_per_genome(self):
        libraries = []
        for accession, calls in (
            ("g1", [True, True, False]),
            ("g2", [True, False, False]),
        ):
            for replicate, called in enumerate(calls):
                libraries.append(
                    {
                        "category": "positive_holdout",
                        "truth_label": "HDE04",
                        "test_accession": accession,
                        "context": "outside_background",
                        "target_depth": 1.0,
                        "calls": ["HDE04"] if called else [],
                        "technical_replicate": replicate,
                    }
                )
        aggregate = _aggregate(libraries)
        cell = next(
            row
            for row in aggregate["sensitivity_cells"]
            if row["label"] == "HDE04"
            and row["context"] == "outside_background"
            and row["target_depth"] == 1.0
        )
        self.assertEqual(cell["genome_successes"], 1)
        self.assertEqual(cell["genomes"], 2)
        self.assertEqual(cell["seed_successes"], 3)
        self.assertEqual(cell["seeds"], 6)

    def test_contract_and_signatures_are_locked_and_leakage_free(self):
        contract = json.loads(CONTRACT_PATH.read_text())
        self.assertEqual(contract["status"], "frozen_before_v14_library_outcomes")
        self.assertEqual(
            contract["signature_artifact"]["sha256"], file_sha256(SIGNATURES_PATH)
        )
        self.assertEqual(len(contract["folds"]), 22)
        self.assertEqual(len(contract["libraries"]), 540)
        self.assertTrue(
            all(
                row["test_excluded"]
                for row in contract["leakage_audit"]
                if row["category"] != "reference_process_control"
            )
        )
        with gzip.open(SIGNATURES_PATH, "rt") as handle:
            signatures = json.load(handle)
        self.assertEqual(
            min(
                len(anchors)
                for fold in signatures["folds"].values()
                for anchors in fold["signatures"].values()
            ),
            79,
        )

    def test_validation_has_no_zero_depth_or_strict_negative_calls(self):
        result = json.loads(
            Path("results/kmer_sphere_v14_genome_holdout_validation.json").read_text()
        )
        self.assertTrue(result["gate_summary"]["all_pass"])
        self.assertEqual(result["contract_sha256"], file_sha256(CONTRACT_PATH))
        self.assertEqual(
            result["signature_artifact_sha256"], file_sha256(SIGNATURES_PATH)
        )
        self.assertEqual(len(result["libraries"]), 540)
        strict_negative = [
            row
            for row in result["libraries"]
            if row["category"] == "strict_negative_holdout"
        ]
        self.assertEqual(len(strict_negative), 24)
        self.assertTrue(all(not row["calls"] for row in strict_negative))
        zero_depth = [
            row
            for row in result["libraries"]
            if row["category"] == "positive_holdout"
            and row["target_depth"] == 0
        ]
        self.assertTrue(
            all(row["truth_label"] not in row["calls"] for row in zero_depth)
        )
        minimum_depth = {
            (row["label"], row["context"]): row["minimum_reliable_depth"]
            for row in result["aggregate"]["minimum_reliable_depth"]
        }
        self.assertEqual(
            minimum_depth,
            {
                ("HDE04", "outside_background"): 0.25,
                ("HDE04", "opposite_neighborhood_10x"): 0.25,
                ("HDE06", "outside_background"): 0.25,
                ("HDE06", "opposite_neighborhood_10x"): 0.5,
            },
        )

    def test_effective_band_fraction_increases_with_depth(self):
        result = json.loads(
            Path("results/kmer_sphere_v14_genome_holdout_validation.json").read_text()
        )
        for label in ("HDE04", "HDE06"):
            medians = {}
            for depth in (0.05, 2.0):
                values = sorted(
                    row["target_metrics"][label]["effective_band_fraction"]
                    for row in result["libraries"]
                    if row["category"] == "positive_holdout"
                    and row["truth_label"] == label
                    and row["context"] == "outside_background"
                    and row["target_depth"] == depth
                )
                medians[depth] = values[len(values) // 2]
            self.assertGreater(medians[2.0], medians[0.05])


if __name__ == "__main__":
    unittest.main()
