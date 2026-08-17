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
from kmer_sphere_v21f4t_fresh_locus_validation_attribution import ATTRIBUTION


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

    def test_attribution_does_not_relabel_the_frozen_failure(self) -> None:
        audit = json.loads(ATTRIBUTION.read_text())
        self.assertFalse(audit["frozen_validation_passed"])
        self.assertEqual(
            audit["failed_frozen_gates"],
            ["unit_macro_h1_truth_in_component_set"],
        )
        identity = audit["identity_estimand"]
        self.assertEqual(identity["complete_h1_calls"], 18)
        self.assertEqual(identity["complete_h1_truth_in_component_set"], 18)
        self.assertEqual(identity["h1_bearing_units"], 7)
        self.assertEqual(len(identity["zero_h1_units"]), 1)
        self.assertTrue(all(
            not row["truth_in_proposal"]
            for row in audit["proposal"]["posthoc_wider_frontiers"]
        ))
        self.assertFalse(audit["v21g_design_authorized"])


if __name__ == "__main__":
    unittest.main()
