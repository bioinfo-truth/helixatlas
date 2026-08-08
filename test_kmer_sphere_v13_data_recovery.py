import hashlib
import gzip
import json
import tempfile
import unittest
from pathlib import Path

from kmer_sphere_v13a2_data_recovery import classify_distances
from kmer_sphere_v13a5_de_novo_recovery import load_fasta_records


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"


def read_result(name):
    return json.loads((RESULTS / name).read_text())


class V13DataRecoveryTests(unittest.TestCase):
    def test_fasta_loader_accepts_spades_plain_and_filtered_gzip(self):
        fasta = ">short\nACGT\n>long description\nAACCGGTT\n"
        with tempfile.TemporaryDirectory() as directory:
            plain = Path(directory) / "scaffolds.fasta"
            compressed = Path(directory) / "scaffolds.min500.fasta.gz"
            plain.write_text(fasta)
            with gzip.open(compressed, "wt") as handle:
                handle.write(fasta)
            expected = (["long", "short"], ["AACCGGTT", "ACGT"])
            self.assertEqual(load_fasta_records(plain), expected)
            self.assertEqual(load_fasta_records(compressed), expected)

    def test_frozen_distance_boundaries_are_inclusive(self):
        rules = {"hde04_left_max": 0.66357421875,
                 "hde06_left_max": 0.57763671875,
                 "outside_min": 0.825927734375}
        self.assertEqual(classify_distances(rules["outside_min"],
                                            rules["hde06_left_max"], rules), "HDE06")
        self.assertEqual(classify_distances(rules["hde04_left_max"],
                                            rules["outside_min"], rules), "HDE04")
        self.assertEqual(classify_distances(rules["outside_min"],
                                            rules["outside_min"], rules),
                         "strict_outside_both")

    def test_v13a2_resolves_background_but_not_hde06(self):
        contract = read_result("kmer_sphere_v13a2_recovery_contract.json")
        result = read_result("kmer_sphere_v13a2_data_recovery.json")
        self.assertEqual(len(contract["candidate_universe"]["full_current_outside_both"]),
                         232)
        self.assertEqual(result["counts"]["eligible_hde06_units"], 0)
        self.assertEqual(result["counts"][
            "eligible_non_prjna895213_background_units"], 4)
        self.assertEqual(result["selected_background"][0]["run"]["run_accession"],
                         "SRR31382154")
        self.assertTrue(result["gates"]["new_independent_study_background"])

    def test_v13a3_has_no_hidden_hde06_alias(self):
        result = read_result("kmer_sphere_v13a3_alias_recovery.json")
        self.assertEqual(len(result["resolved_run_aliases"]), 3)
        self.assertEqual(result["hde06_provisional_alias_count"], 0)
        self.assertFalse(result["identity_audit_authorized"])
        self.assertFalse(result["advance_to_v13b"])

    def test_v13a4_screen_is_complete_and_adaptive_top_three_are_frozen(self):
        result = read_result("kmer_sphere_v13a4_whole_genome_screen.json")
        self.assertEqual(result["counts"],
                         {"eligible": 103, "errors": 0, "positive": 0, "runs": 103})
        panel = read_result("kmer_sphere_v13a5_panel.json")
        self.assertEqual([row["run_accession"] for row in panel["units"]], [
            "SRR26987571", "SRR26987561", "SRR26987551"
        ])
        self.assertEqual({row["study_accession"] for row in panel["units"]},
                         {"PRJNA217052"})

    def test_v13a5_recovers_three_hde06_units_with_exact_integrity(self):
        download = read_result("kmer_sphere_v13a5_download.json")
        result = read_result("kmer_sphere_v13a5_de_novo_recovery.json")
        self.assertTrue(download["all_files_pass"])
        self.assertEqual(len(download["files"]), 6)
        self.assertEqual(result["new_hde06_units_recovered"], 3)
        self.assertEqual(result["hde06_studies"], ["PRJNA217052"])
        self.assertTrue(result["all_three_units_recovered"])
        for unit in result["units"]:
            self.assertTrue(unit["all_pass"])
            self.assertEqual(unit["assembly_metrics"]["classification"], "HDE06")
            self.assertTrue(all(unit["gates"].values()))
            self.assertEqual(unit["fastq_integrity"]["discordant_pair_ids"], 0)
            self.assertEqual(unit["fastq_integrity"]["parsed_pairs"],
                             unit["ena_read_count"])

    def test_final_manifest_preserves_hashes_and_remaining_study_gate(self):
        manifest = read_result("kmer_sphere_v13_data_acquisition_manifest.json")
        for relative, expected in manifest["source_artifacts"].items():
            observed = hashlib.sha256((ROOT / relative).read_bytes()).hexdigest()
            self.assertEqual(observed, expected)
        self.assertTrue(manifest["gates"]["new_hde06_units_at_least_3"])
        self.assertFalse(manifest["gates"]["hde06_studies_at_least_2"])
        self.assertEqual(manifest["remaining_acquisition"]["HDE06"][
            "minimum_biological_units"], 1)
        self.assertFalse(manifest["v13b_authorized"])
        self.assertFalse(manifest["advance_to_terminal_strain_claim"])
        self.assertFalse(manifest["advance_to_open_world_claim"])


if __name__ == "__main__":
    unittest.main()
