from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import (
    AUDIT,
    CONTRACT,
    CONTRACT_SHA256,
    V21_CONTRACT,
    load_longest,
    mutate,
    sha256,
    text_sha256,
)


class V21bBenchmarkContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(CONTRACT.read_text())
        cls.audit = json.loads(AUDIT.read_text())

    def test_contract_is_frozen_and_source_hashes_match(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        for raw_path, expected in self.contract["source_artifacts"].items():
            self.assertEqual(sha256(CONTRACT.parent.parent / raw_path), expected)

    def test_partitions_are_balanced_and_v21_disjoint(self) -> None:
        splits = [row["split"] for row in self.contract["panel"]]
        self.assertEqual(splits.count("development"), 6)
        self.assertEqual(splits.count("reserved_heldout"), 6)
        current = {row["accession"] for row in self.contract["panel"]}
        previous = {row["accession"] for row in json.loads(V21_CONTRACT.read_text())["panel"]}
        self.assertFalse(current & previous)

    def test_observability_labels_are_excluded_from_caller_input(self) -> None:
        excluded = set(self.contract["caller_input_excludes"])
        self.assertIn("truth_edge_observable_fraction", excluded)
        self.assertIn("all_truth_edges_observed", excluded)
        self.assertIn("realized_insert", excluded)

    def test_each_alternate_shares_the_frozen_entrance_and_exit(self) -> None:
        fasta_paths = {
            row["accession"]: CONTRACT.parent.parent / row["fasta_path"]
            for row in self.contract["panel"]
        }
        missing = tuple(path for path in fasta_paths.values() if not path.is_file())
        if missing:
            self.skipTest(
                "requires the materialized V21b FASTA panel "
                f"({len(missing)}/{len(fasta_paths)} files missing)"
            )
        sequences = {
            accession: load_longest(path) for accession, path in fasta_paths.items()
        }
        start = self.contract["parameters"]["truth_path_start"]
        end = self.contract["parameters"]["truth_path_end"]
        for genome in self.contract["panel"]:
            sequence = sequences[genome["accession"]]
            for locus in genome["loci"]:
                local = sequence[locus["contig_start"] : locus["contig_start"] + locus["local_length"]]
                donor = None
                if locus["context"] == "donor_segment":
                    donor_sequence = sequences[locus["donor_accession"]]
                    position = locus["contig_start"] + locus["local_length"] // 2
                    donor_start = 1000 + (position % (len(donor_sequence) - 2050))
                    donor = donor_sequence[donor_start : donor_start + 50]
                alternate, _ = mutate(local, locus["context"], donor)
                self.assertEqual(local[start : start + 20], locus["entrance_node"])
                self.assertEqual(alternate[start : start + 20], locus["entrance_node"])
                self.assertEqual(local[end - 20 : end], locus["exit_node"])
                self.assertEqual(alternate[end - 20 : end], locus["exit_node"])
                self.assertEqual(text_sha256(alternate[start:end]), locus["truth_path_sha256"])

    def test_donor_segments_never_cross_partitions(self) -> None:
        split_by_accession = {row["accession"]: row["split"] for row in self.contract["panel"]}
        for genome in self.contract["panel"]:
            donors = [row["donor_accession"] for row in genome["loci"] if row["context"] == "donor_segment"]
            self.assertEqual(len(donors), 1)
            self.assertEqual(split_by_accession[donors[0]], genome["split"])

    def test_simulator_audit_passed_without_caller_outcomes(self) -> None:
        self.assertTrue(self.audit["passed"])
        self.assertFalse(self.audit["caller_outcomes_generated"])
        self.assertEqual(self.audit["contract_sha256"], CONTRACT_SHA256)


if __name__ == "__main__":
    unittest.main()
