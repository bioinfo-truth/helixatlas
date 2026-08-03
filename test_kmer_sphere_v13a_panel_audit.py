import hashlib
import json
import unittest
from pathlib import Path

from kmer_sphere_v13a_panel_audit import (
    CONTRACT,
    RESULT,
    _spaced,
    audit,
    build_contract,
    evaluate_run,
    normalize_strain,
)


def eligible_row(run="SRR_TEST", sample="SAMN_TEST", study="PRJNA_TEST"):
    return {
        "run_accession": run,
        "sample_accession": sample,
        "study_accession": study,
        "instrument_model": "Illumina NovaSeq 6000",
        "instrument_platform": "ILLUMINA",
        "library_strategy": "WGS",
        "library_source": "GENOMIC",
        "library_layout": "PAIRED",
        "read_count": "1000000",
        "base_count": "300000000",
        "fastq_ftp": (
            f"ftp.sra.ebi.ac.uk/vol1/fastq/test/{run}_1.fastq.gz;"
            f"ftp.sra.ebi.ac.uk/vol1/fastq/test/{run}_2.fastq.gz"
        ),
        "fastq_bytes": "100;101",
        "fastq_md5": "0" * 32 + ";" + "1" * 32,
        "strain": "",
        "isolate": "",
    }


class V13aPanelAuditTests(unittest.TestCase):
    def test_contract_freezes_locked_caller_and_nonoverlapping_roles(self):
        contract = build_contract()
        self.assertEqual(contract["immutable_caller"]["candidate_id"],
                         "sparse_o8_t8_c050")
        self.assertEqual(contract["candidate_universe"]["positive_counts"],
                         {"HDE04": 42, "HDE06": 5})
        self.assertEqual(contract["candidate_universe"]["near_boundary_count"], 40)
        self.assertEqual(
            contract["candidate_universe"]["distance_spanning_background_count"], 40
        )
        accessions = [row["assembly_accession"] for row in contract["candidates"]]
        self.assertEqual(len(accessions), len(set(accessions)))
        self.assertEqual(len(contract["v12b_exclusions"]["run_accessions"]), 6)
        self.assertFalse(contract["band_diagnostics"]["gating"])

    def test_distance_spanning_selection_is_deterministic(self):
        rows = [{"index": index} for index in range(101)]
        first = _spaced(rows, 40)
        second = _spaced(rows, 40)
        self.assertEqual(first, second)
        self.assertEqual(len(first), 40)
        self.assertEqual(first[0], rows[0])
        self.assertEqual(first[-1], rows[-1])

    def test_strain_normalization_is_exact_but_format_tolerant(self):
        self.assertEqual(normalize_strain("Y7-FG"), normalize_strain(" y7_fg "))
        self.assertNotEqual(normalize_strain("Y7-FG"), normalize_strain("Y7-XP"))
        self.assertEqual(normalize_strain(None), "")

    def test_run_eligibility_uses_read_length_coverage_and_fastq_tuple(self):
        candidate = {"genome_size": 4_000_000}
        row = eligible_row()
        result = evaluate_run(row, candidate)
        self.assertTrue(result["eligible"])
        self.assertEqual(result["mean_read_length"], 150.0)
        self.assertEqual(result["metadata_implied_coverage"], 75.0)
        row["base_count"] = "4000000"
        row["library_layout"] = "SINGLE"
        failed = evaluate_run(row, candidate)
        self.assertFalse(failed["eligible"])
        self.assertIn("coverage_below_20x", failed["ineligibility_reasons"])
        self.assertIn("layout_not_paired", failed["ineligibility_reasons"])

    def test_provisional_alias_never_authorizes_v13b(self):
        contract = {
            "candidates": [{
                "role": "positive_candidate", "target_label": "HDE06",
                "assembly_accession": "GCF_TEST", "biosample": "SAMN_ASSEMBLY",
                "genome_size": 4_000_000, "strain": "Y7-FG",
            }],
            "v12b_exclusions": {"run_accessions": [], "run_biosamples": []},
            "v13b_requirements": {
                "new_exact_positive_units_per_label": 3,
            },
        }
        row = eligible_row(sample="SAMN_RUN")
        row["strain"] = "Y7 FG"
        raw = {"count": 1, "rows": [row], "accessed_at_utc": "test"}
        result = audit(contract, raw)
        self.assertEqual(result["availability"]["new_provisional_alias_units"]["HDE06"], 1)
        self.assertEqual(result["availability"]["new_exact_positive_units"]["HDE06"], 0)
        self.assertTrue(result["identity_audit_authorized"])
        self.assertFalse(result["v13b_authorized"])

    def test_completed_result_preserves_frozen_provenance_and_claim_boundary(self):
        if not RESULT.exists():
            self.skipTest("formal V13a result is absent")
        result = json.loads(RESULT.read_text())
        self.assertEqual(result["contract_sha256"],
                         hashlib.sha256(CONTRACT.read_bytes()).hexdigest())
        self.assertEqual(result["count_reconciliation"]["ena_count"],
                         result["count_reconciliation"]["retrieved_rows"])
        self.assertEqual(result["count_reconciliation"]["ena_count"], 159)
        self.assertEqual(result["availability"]["new_exact_positive_units"],
                         {"HDE04": 20, "HDE06": 0})
        self.assertEqual(result["availability"]["new_exact_near_boundary_units"], 10)
        self.assertEqual(result["availability"]["new_exact_background_units"], 3)
        self.assertFalse(result["gates"]["new_exact_hde06_units_at_least_3"])
        self.assertFalse(result["gates"]["hde06_studies_at_least_2"])
        self.assertFalse(result["gates"]["background_studies_at_least_2"])
        self.assertTrue(result["gates"]["new_biological_unit_biosamples_are_distinct"])
        self.assertTrue(result["gates"]["selected_fastq_tuples_reconciled"])
        self.assertFalse(result["v13b_authorized"])
        self.assertFalse(result["advance_to_terminal_strain_claim"])
        self.assertFalse(result["advance_to_open_world_claim"])


if __name__ == "__main__":
    unittest.main()
