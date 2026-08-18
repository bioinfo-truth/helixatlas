from __future__ import annotations

import json
import unittest

import kmer_sphere_v21f6b_residual_pathlet_confirmation as v21f6b


class V21f6bProspectiveContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(v21f6b.CONTRACT.read_text())

    def test_contract_has_four_previously_unused_genomes_and_eight_loci(self) -> None:
        self.assertEqual(
            tuple(row["accession"] for row in self.contract["panel"]),
            v21f6b.ACCESSIONS,
        )
        self.assertEqual(self.contract["counts"]["genomes"], 4)
        self.assertEqual(self.contract["counts"]["genome_loci"], 8)
        self.assertFalse(set(v21f6b.ACCESSIONS) & v21f6b._prior_accessions())

    def test_contract_has_balanced_64_cell_design(self) -> None:
        self.assertEqual(len(self.contract["cells"]), 64)
        self.assertEqual(self.contract["counts"]["two_strain"], 16)
        self.assertEqual(self.contract["counts"]["no_target"], 16)
        self.assertEqual(self.contract["counts"]["systematic_error"], 16)
        self.assertEqual(self.contract["counts"]["chimera"], 16)
        self.assertEqual(
            {row["technical_seed"] for row in self.contract["cells"]},
            set(v21f6b.TECHNICAL_SEEDS),
        )

    def test_controls_are_insert_and_quality_matched(self) -> None:
        self.assertTrue(all(
            row["insert_mean"] == 420 and row["quality_profile"] == "cycle"
            for row in self.contract["cells"]
        ))
        starts = {
            row["systematic_cycle_start"]
            for row in self.contract["cells"]
            if row["sample_type"] == "systematic_error"
        }
        self.assertEqual(starts, set(v21f6b.SYSTEMATIC_CYCLE_STARTS))

    def test_frozen_discovery_boundary_matches_v21f6a(self) -> None:
        config = self.contract["fixed_discovery_config"]
        self.assertEqual(config["kmer"], 21)
        self.assertEqual(config["minimum_supporting_fragments"], 2)
        self.assertEqual(config["minimum_base_events"], 3)
        self.assertEqual(config["cycle_window_bases"], 3)
        self.assertEqual(config["maximum_cycle_window_fraction"], 0.5)

    def test_confirmation_is_preserved_as_a_two_gate_failure(self) -> None:
        result = json.loads(v21f6b.CONFIRMATION.read_text())
        self.assertFalse(result["passed"])
        failed = {name for name, passed in result["checks"].items() if not passed}
        self.assertEqual(failed, {
            "no_presence_unobservable_h1",
            "target_mechanism_exercised",
        })
        self.assertEqual(result["summary"]["control_plugins"], 0)
        self.assertEqual(result["summary"]["incompatible_positive_languages"], 0)


if __name__ == "__main__":
    unittest.main()
