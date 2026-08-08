import hashlib
import json
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"


def load(name):
    return json.loads((RESULTS / name).read_text())


class V13a6IndependentStudySearchTests(unittest.TestCase):
    def test_contract_freezes_taxonomic_and_repository_expansion(self):
        contract = load("kmer_sphere_v13a6_search_contract.json")
        self.assertIn("tax_tree(165179)",
                      contract["sources"]["ena"]["queries"]["taxonomic_subtree"])
        self.assertIn("txid165179[Organism:exp]",
                      contract["sources"]["ncbi_sra"]["queries"]["taxonomic_subtree"])
        self.assertEqual(contract["target"]["study_must_differ_from"],
                         "PRJNA217052")
        self.assertEqual(contract["identity"]["high_priority_min_hde06_coverage"],
                         0.40)
        self.assertEqual(contract["identity"]["high_priority_min_margin"], 0.20)
        self.assertFalse(contract["identity"]["caller_features_used"])
        for relative, expected in contract["source_artifacts"].items():
            self.assertEqual(hashlib.sha256((ROOT / relative).read_bytes()).hexdigest(),
                             expected)

    def test_resolution_finds_ten_new_runs_and_one_ncbi_only_run(self):
        result = load("kmer_sphere_v13a6_search_resolution.json")
        self.assertEqual(result["counts"]["previous_v13a_runs"], 159)
        self.assertEqual(result["counts"]["ena_union_runs"], 168)
        self.assertEqual(result["counts"]["ncbi_sra_runs"], 169)
        self.assertEqual(result["counts"]["new_runs"], 10)
        self.assertEqual(result["counts"]["screen_authorized_runs"], 9)
        self.assertEqual(result["ncbi_sra_only_runs"], ["SRR37351042"])

    def test_all_ena_candidates_are_screened_and_negative(self):
        result = load("kmer_sphere_v13a6_ena_screen.json")
        self.assertEqual(result["counts"], {
            "errors": 0, "high_priority_hde06": 0, "planned": 9, "screened": 9
        })
        self.assertTrue(all(not row["high_priority_hde06_candidate"]
                            for row in result["runs"]))
        self.assertTrue(all(row["hde06_margin"] < 0 for row in result["runs"]))

    def test_ncbi_only_run_has_exact_file_and_negative_identity(self):
        result = load("kmer_sphere_v13a6_sra_only_screen.json")
        self.assertEqual(result["run_accession"], "SRR37351042")
        self.assertEqual(result["study_accession"], "PRJNA1427662")
        self.assertTrue(result["sra_source"]["bytes_and_md5_exact"])
        self.assertEqual(result["sample"]["sampled_pairs"], 50000)
        self.assertEqual(result["sample"]["discordant_pair_ids"], 0)
        self.assertFalse(result["high_priority_hde06_candidate"])
        self.assertLess(result["hde06_margin"], 0)

    def test_formal_result_reconciles_and_preserves_claim_boundary(self):
        result = load("kmer_sphere_v13a6_independent_study_search.json")
        self.assertEqual(result["counts"]["new_candidate_biosamples"], 10)
        self.assertEqual(result["counts"]["new_candidate_studies"], 4)
        self.assertEqual(result["counts"]["screened_new_runs"], 10)
        self.assertEqual(result["counts"]["high_priority_hde06_candidates"], 0)
        self.assertTrue(result["gates"]["all_route_counts_reconciled"])
        self.assertTrue(result["gates"]["all_new_runs_screened"])
        self.assertFalse(result["gates"][
            "new_independent_study_hde06_biosample_found"])
        self.assertTrue(all(row["global_best_classification"] ==
                            "strict_outside_both" for row in result["candidates"]))
        self.assertEqual(result[
            "minimum_additional_independent_study_hde06_biosamples"], 1)
        self.assertFalse(result["v13b_authorized"])
        self.assertFalse(result["advance_to_terminal_strain_claim"])
        self.assertFalse(result["advance_to_open_world_claim"])


if __name__ == "__main__":
    unittest.main()
