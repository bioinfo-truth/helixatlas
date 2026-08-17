from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4t_fresh_locus_validation import (
    ACCESSIONS,
    CONTRACT,
    CONTRACT_SHA256,
    VALIDATION,
)


class V21f4tFreshLocusValidationTests(unittest.TestCase):
    def test_contract_freezes_fresh_units_and_sealed_holdout(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(contract["counts"], {
            "chimera": 16,
            "genome_loci": 8,
            "genomes": 4,
            "no_target": 32,
            "systematic_error": 16,
            "two_strain": 96,
        })
        self.assertEqual(
            [row["accession"] for row in contract["panel"]], list(ACCESSIONS)
        )
        self.assertFalse(
            set(ACCESSIONS) & set(contract["sealed_reserved_heldout_accessions"])
        )
        self.assertFalse(
            set(ACCESSIONS)
            & set(contract["panel_selection"]["excluded_v21_accessions"])
        )
        self.assertFalse(
            contract["panel_selection"]["caller_outcomes_used_for_selection"]
        )

    def test_validation_result_obeys_frozen_conjunctive_decision(self) -> None:
        result = json.loads(VALIDATION.read_text())
        self.assertEqual(result["contract_sha256"], CONTRACT_SHA256)
        self.assertEqual(
            result["passed"],
            all(result["gates"].values()) and all(result["cross_cutting"].values()),
        )
        self.assertEqual(len(result["rows"]), 160)
        self.assertFalse(result["reserved_heldout_opened"])


if __name__ == "__main__":
    unittest.main()
