from __future__ import annotations

import json
import unittest

import numpy as np

from helixatlas_path import PairObservation
from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4q_fresh_validation import (
    ACCESSIONS,
    CONTRACT,
    CONTRACT_SHA256,
    VALIDATION,
    _heterogeneous_chimeras,
    _systematic_cycle_errors,
)


class V21f4qFreshValidationTests(unittest.TestCase):
    def test_contract_is_frozen_and_genome_disjoint(self) -> None:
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
        panel = {row["accession"] for row in contract["panel"]}
        self.assertEqual(panel, set(ACCESSIONS))
        self.assertTrue(panel.isdisjoint(contract["sealed_reserved_heldout_accessions"]))
        self.assertEqual(contract["fixed_stack"]["likelihood_ratio_floor"], 0.05)

    def test_adversarial_controls_are_deterministic_and_not_identity_preserving(self) -> None:
        pairs = [
            PairObservation(f"p:{index}", "ACGT" * 38, "TGCA" * 38, "I" * 152, "I" * 152)
            for index in range(12)
        ]
        systematic_a = _systematic_cycle_errors(pairs, np.random.default_rng(17))
        systematic_b = _systematic_cycle_errors(pairs, np.random.default_rng(17))
        chimera_a = _heterogeneous_chimeras(pairs, np.random.default_rng(19))
        chimera_b = _heterogeneous_chimeras(pairs, np.random.default_rng(19))
        self.assertEqual(systematic_a, systematic_b)
        self.assertEqual(chimera_a, chimera_b)
        self.assertNotEqual(systematic_a, pairs)
        self.assertNotEqual(chimera_a, pairs)
        self.assertEqual([row.pair_id for row in chimera_a], [row.pair_id for row in pairs])

    def test_prospective_result_respects_frozen_decision(self) -> None:
        result = json.loads(VALIDATION.read_text())
        self.assertEqual(result["contract_sha256"], CONTRACT_SHA256)
        self.assertEqual(result["passed"], all(result["gates"].values()) and all(result["cross_cutting"].values()))
        self.assertFalse(result["reserved_heldout_opened"])
        self.assertTrue(result["cross_cutting"]["zero_reference_candidates"])
        self.assertEqual(len(result["rows"]), 160)


if __name__ == "__main__":
    unittest.main()
