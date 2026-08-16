from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4a2_sphere_path_decomposition import CONTRACT, CONTRACT_SHA256


class V21f4a2SpherePathDecompositionTests(unittest.TestCase):
    def test_frozen_contract_preserves_development_boundary(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(len(contract["authorized_development_accessions"]), 6)
        self.assertEqual(len(contract["sealed_reserved_heldout_accessions"]), 6)
        self.assertTrue(
            set(contract["authorized_development_accessions"]).isdisjoint(
                contract["sealed_reserved_heldout_accessions"]
            )
        )


if __name__ == "__main__":
    unittest.main()
