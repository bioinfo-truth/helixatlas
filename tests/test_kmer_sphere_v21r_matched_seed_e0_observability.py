from __future__ import annotations

import json
import unittest
from collections import defaultdict

import kmer_sphere_v21r_matched_seed_e0_observability as v21r


class V21RMatchedSeedE0ObservabilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(v21r.CONTRACT.read_text())
        cls.payload = json.loads(v21r.RESULT.read_text())

    def test_frozen_boundary_and_schedule_are_preserved(self) -> None:
        self.assertEqual(self.payload["contract_sha256"], v21r.sha256(v21r.CONTRACT))
        self.assertEqual(len(self.payload["rows"]), 864)
        self.assertEqual(self.payload["summary"]["independent_genomes"], 6)
        self.assertEqual(self.payload["summary"]["nested_loci"], 18)
        self.assertEqual(self.payload["summary"]["technical_seeds"], 24)
        self.assertFalse(self.payload["qualification_claimed"])
        self.assertFalse(self.payload["v21q_reinterpreted"])

    def test_every_matched_block_has_equal_pair_counts(self) -> None:
        blocks = defaultdict(dict)
        for row in self.payload["rows"]:
            key = (row["accession"], row["locus_id"], row["technical_seed"])
            blocks[key][row["geometry"]] = row["pair_count"]
        self.assertEqual(len(blocks), 432)
        self.assertTrue(
            all(
                set(values) == set(v21r.GEOMETRIES)
                and values["gapped_narrow"] == values["gapped_wide"]
                for values in blocks.values()
            )
        )

    def test_integrity_and_resource_gates_pass(self) -> None:
        self.assertTrue(self.payload["passed"])
        self.assertTrue(all(self.payload["checks"].values()))
        self.assertEqual(self.payload["summary"]["resource_unresolved_cells"], 0)
        self.assertLessEqual(
            self.payload["summary"]["maximum_stored_state_count"],
            self.contract["gates"]["maximum_stored_state_count"],
        )

    def test_frozen_systematic_geometry_rule_is_triggered(self) -> None:
        summary = self.payload["summary"]
        test = summary["geometry_test"]
        self.assertTrue(summary["systematic_narrow_geometry_deficit"])
        self.assertAlmostEqual(
            test["observed_genome_macro_narrow_minus_wide"],
            -0.19675925925925927,
        )
        self.assertEqual(
            test["one_sided_exact_sign_flip_p_for_narrow_deficit"], 0.015625
        )
        self.assertTrue(all(value < 0 for value in test["genome_narrow_minus_wide"].values()))

    def test_absence_attribution_is_complete(self) -> None:
        for geometry in ("narrow", "wide"):
            summary = self.payload["summary"][geometry]
            accepted = round(
                summary["cells"] * summary["pooled_e0_truth_observable_rate"]
            )
            absent = sum(summary["absence_reason_counts"].values())
            self.assertEqual(accepted + absent, summary["cells"])


if __name__ == "__main__":
    unittest.main()
