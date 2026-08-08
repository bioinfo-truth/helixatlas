import gzip
import json
import unittest

from kmer_sphere_v6_identity_audit import file_sha256
from kmer_sphere_v15d_materialized_pair_challenge import (
    CONTRACT_PATH,
    FIGURE_PATH,
    INVENTORY_PATH,
    PANEL_PATH,
    RESULT_PATH,
    _select_candidates,
    _source_hashes,
    _stable_seed,
)


class V15dMaterializedPairChallengeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = json.loads(PANEL_PATH.read_text())
        with gzip.open(INVENTORY_PATH, "rt") as handle:
            cls.inventory = json.load(handle)
        cls.contract = json.loads(CONTRACT_PATH.read_text())
        cls.result = json.loads(RESULT_PATH.read_text())

    def test_source_panel_is_frozen_before_candidate_extraction(self):
        self.assertEqual(self.panel["status"], "frozen_before_materialized_pair_candidate_extraction")
        self.assertEqual(len(self.panel["source_libraries"]), 16)
        self.assertEqual(len(self.panel["donor_libraries"]), 4)
        for key, path in _source_hashes().items():
            self.assertEqual(self.panel["source_artifacts"][key], file_sha256(path))

    def test_inventory_reconciles_all_sources_and_materialized_pairs(self):
        self.assertEqual(self.inventory["panel_sha256"], file_sha256(PANEL_PATH))
        self.assertEqual(len(self.inventory["sources"]), 16)
        self.assertEqual(sum(row["parsed_pairs"] for row in self.inventory["sources"]), 2_116_608)
        self.assertEqual(sum(len(row["candidates"]) for row in self.inventory["sources"]), 137)
        for source in self.inventory["sources"]:
            for candidate in source["candidates"]:
                self.assertEqual(len(candidate["r1"]), 150)
                self.assertEqual(len(candidate["r2"]), 150)
                self.assertIn(candidate["side"], ("left", "right"))

    def test_preregistered_balanced_six_gate_finds_exactly_four_failures(self):
        rows = []
        for source in self.inventory["sources"]:
            selected = _select_candidates(source["candidates"], _stable_seed(f"selection:{source['library_id']}"))
            rows.append((source["library_id"], selected is not None))
        self.assertEqual(sum(feasible for _, feasible in rows), 12)
        failures = {library_id for library_id, feasible in rows if not feasible}
        self.assertEqual(
            failures,
            {
                "positive_HDE04_GCF_054890165.1__outside_background__d0.5__fq1",
                "positive_HDE06_GCF_016803255.1__outside_background__d0.5__fq0",
                "positive_HDE06_GCF_051861805.1__opposite_neighborhood_10x__d0.5__fq0",
                "positive_HDE06_GCF_051861805.1__opposite_neighborhood_10x__d0.5__fq1",
            },
        )

    def test_contract_stops_before_mate_perturbation(self):
        self.assertEqual(self.contract["status"], "stopped_before_mate_perturbation_due_to_infeasible_sources")
        self.assertEqual((self.contract["feasible_source_blocks"], self.contract["infeasible_source_blocks"]), (12, 4))
        self.assertFalse(self.contract["mate_perturbation_authorized"])
        self.assertEqual(self.contract["libraries"], [])

    def test_result_records_failed_feasibility_without_caller_outcomes(self):
        self.assertEqual(self.result["status"], "complete_preregistered_feasibility_stop")
        self.assertFalse(self.result["all_pass"])
        self.assertFalse(self.result["mate_perturbation_performed"])
        self.assertFalse(self.result["caller_comparison_performed"])
        self.assertEqual(self.result["gates"]["balanced_six_source_blocks"]["value"], 12)
        self.assertFalse(self.result["gates"]["balanced_six_source_blocks"]["pass"])
        self.assertEqual(self.result["gates"]["infeasible_source_blocks"]["value"], 4)
        self.assertFalse(self.result["decision"]["promote_caller"])

    def test_failure_is_directional_in_challenged_1a8_sources(self):
        rows = {
            row["library_id"]: row for row in self.result["feasibility"]["sources"]
            if row["test_accession"] == "GCF_051861805.1" and row["context"] == "opposite_neighborhood_10x"
        }
        self.assertEqual(len(rows), 2)
        self.assertEqual(sorted(row["left_distinct_anchors"] for row in rows.values()), [0, 1])
        self.assertEqual(sorted(row["right_distinct_anchors"] for row in rows.values()), [4, 6])
        self.assertTrue(FIGURE_PATH.exists())


if __name__ == "__main__":
    unittest.main()
