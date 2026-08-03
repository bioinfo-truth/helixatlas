import hashlib
import json
import unittest
from pathlib import Path

from kmer_sphere_v12a_metadata_audit import (
    BACKGROUND_ACCESSION,
    OUTSIDE_BOTH_ACCESSION,
    build_contract,
    evaluate_run,
    parse_sra_xml,
    select_positive,
)


SYNTHETIC_XML = """<?xml version="1.0"?>
<EXPERIMENT_PACKAGE_SET>
  <EXPERIMENT_PACKAGE>
    <EXPERIMENT accession="SRX1">
      <STUDY_REF accession="SRP1"/>
      <DESIGN>
        <SAMPLE_DESCRIPTOR refname="SRS1"/>
        <LIBRARY_DESCRIPTOR>
          <LIBRARY_STRATEGY>WGS</LIBRARY_STRATEGY>
          <LIBRARY_SOURCE>GENOMIC</LIBRARY_SOURCE>
          <LIBRARY_SELECTION>RANDOM</LIBRARY_SELECTION>
          <LIBRARY_LAYOUT><PAIRED/></LIBRARY_LAYOUT>
        </LIBRARY_DESCRIPTOR>
      </DESIGN>
      <PLATFORM><ILLUMINA><INSTRUMENT_MODEL>Illumina NovaSeq 6000</INSTRUMENT_MODEL></ILLUMINA></PLATFORM>
    </EXPERIMENT>
    <SAMPLE accession="SRS1">
      <IDENTIFIERS><EXTERNAL_ID namespace="BioSample">SAMN_TEST</EXTERNAL_ID></IDENTIFIERS>
    </SAMPLE>
    <RUN_SET>
      <RUN accession="SRR1" total_spots="1000000" total_bases="300000000">
        <Statistics nreads="2"/>
      </RUN>
    </RUN_SET>
  </EXPERIMENT_PACKAGE>
</EXPERIMENT_PACKAGE_SET>
"""


class EmpiricalMetadataAuditTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(__file__).parent

    def test_contract_freezes_complete_candidate_universe(self):
        contract = build_contract()
        accessions = {row["assembly_accession"] for row in contract["candidates"]}
        self.assertIn(BACKGROUND_ACCESSION, accessions)
        self.assertIn(OUTSIDE_BOTH_ACCESSION, accessions)
        self.assertEqual(len(accessions), 22)
        self.assertEqual(contract["status"], "frozen_before_sra_metadata_query")
        self.assertEqual(contract["selection"]["biological_unit"], "BioSample")

    def test_parser_and_eligibility_use_only_declared_metadata(self):
        packages = parse_sra_xml(SYNTHETIC_XML)
        self.assertEqual(len(packages), 1)
        package = packages[0]
        self.assertEqual(package["biosamples"], ["SAMN_TEST"])
        self.assertEqual(package["library_layout"], "PAIRED")
        run = evaluate_run(package, package["runs"][0], genome_size=4_000_000)
        self.assertTrue(run["eligible"])
        self.assertEqual(run["mean_read_length"], 150.0)
        self.assertEqual(run["metadata_implied_coverage"], 75.0)

    def test_low_coverage_or_single_end_run_is_ineligible(self):
        package = parse_sra_xml(SYNTHETIC_XML)[0]
        package["library_layout"] = "SINGLE"
        run = dict(package["runs"][0], total_bases=4_000_000)
        result = evaluate_run(package, run, genome_size=4_000_000)
        self.assertFalse(result["eligible"])
        self.assertIn("layout_not_paired", result["ineligibility_reasons"])
        self.assertIn("coverage_below_20x", result["ineligibility_reasons"])

    def test_positive_selection_uses_distinct_margin_extremes(self):
        def row(accession, biosample, occupancy, mass, effective):
            return {
                "assembly_accession": accession,
                "biosample": biosample,
                "eligible": True,
                "v11_metrics": {
                    "label": "HDE04",
                    "occupied_anchors": occupancy,
                    "phased_mass": mass,
                    "effective_anchors": effective,
                },
            }

        rows = [
            row("GCF_LOW", "SAMN_LOW", 13, 14, 12.25),
            row("GCF_MID", "SAMN_MID", 20, 22, 18.0),
            row("GCF_HIGH", "SAMN_HIGH", 25, 27, 23.5),
        ]
        selected = select_positive(rows, "HDE04")
        self.assertEqual([item["assembly_accession"] for item in selected],
                         ["GCF_LOW", "GCF_HIGH"])

    def test_completed_audit_preserves_stop_decision_and_raw_checksum(self):
        result_path = self.root / "results/kmer_sphere_v12a_metadata_audit.json"
        if not result_path.exists():
            self.skipTest("formal V12a metadata result is absent")
        result = json.loads(result_path.read_text())
        contract_path = self.root / "results/kmer_sphere_v12a_contract.json"
        raw_path = self.root / "results/kmer_sphere_v12a_sra_raw.json.gz"
        self.assertEqual(result["contract_sha256"],
                         hashlib.sha256(contract_path.read_bytes()).hexdigest())
        self.assertEqual(result["raw_metadata"]["sha256"],
                         hashlib.sha256(raw_path.read_bytes()).hexdigest())
        self.assertEqual(result["count_reconciliation"]["server_count"], 14)
        self.assertEqual(result["count_reconciliation"]["retrieved_uid_count"], 14)
        self.assertEqual(result["count_reconciliation"]["parsed_package_count"], 14)
        self.assertEqual(result["filter_summary"]["eligible_runs"], 5)
        self.assertTrue(result["gates"]["two_hde04_biosamples"])
        self.assertTrue(result["gates"]["parsed_package_count_reconciled"])
        self.assertFalse(result["gates"]["two_hde06_biosamples"])
        self.assertFalse(result["gates"]["outside_both_eligible"])
        self.assertFalse(result["v12b_authorized"])
        self.assertFalse(result["advance_to_open_world_claim"])


if __name__ == "__main__":
    unittest.main()
