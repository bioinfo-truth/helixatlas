from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4h_edge_equivalence_audit import CONTRACT, CONTRACT_SHA256


class V21f4hEdgeEquivalenceAuditTests(unittest.TestCase):
    def test_frozen_comparisons_and_heldout_boundary(self) -> None:
        self.assertNotEqual(CONTRACT_SHA256, "TO_BE_FROZEN")
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(len(contract["positive_comparisons"]), 3)
        self.assertEqual(len({row["cell_id"].split(":", 1)[0] for row in contract["positive_comparisons"]}), 3)
        self.assertTrue(
            set(contract["authorized_development_accessions"]).isdisjoint(
                contract["sealed_reserved_heldout_accessions"]
            )
        )


if __name__ == "__main__":
    unittest.main()
