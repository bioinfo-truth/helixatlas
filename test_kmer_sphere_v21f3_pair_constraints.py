from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f3_pair_constraints import CONTRACT, CONTRACT_SHA256


class V21f3PairConstraintTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.contract = json.loads(CONTRACT.read_text())

    def test_contract_and_sources_are_frozen(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        for raw_path, expected in self.contract["source_artifacts"].items():
            self.assertEqual(sha256(CONTRACT.parent.parent / raw_path), expected)

    def test_heldout_accessions_are_sealed_and_disjoint(self) -> None:
        development = set(self.contract["authorized_development_accessions"])
        heldout = set(self.contract["sealed_reserved_heldout_accessions"])
        self.assertEqual(len(development), 6)
        self.assertEqual(len(heldout), 6)
        self.assertFalse(development & heldout)

    def test_identifiability_strata_and_pair_prefixes_are_frozen(self) -> None:
        strata = self.contract["strata"]
        self.assertLess(strata["short_single_read_identifiable"]["path_length"], 150)
        self.assertGreater(strata["long_pair_geometry_identifiable"]["path_length"], 150)
        self.assertEqual(self.contract["candidate_constraint_prefixes"], [0, 1, 2, 4, 8, 16, "all"])


if __name__ == "__main__":
    unittest.main()

