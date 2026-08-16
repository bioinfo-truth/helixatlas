from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4d_joint_mate_interval import CONTRACT, CONTRACT_SHA256


class V21f4dJointMateIntervalTests(unittest.TestCase):
    def test_frozen_contract_preserves_development_boundary(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        development = set(contract["authorized_development_accessions"])
        heldout = set(contract["sealed_reserved_heldout_accessions"])
        self.assertEqual(len(development), 6)
        self.assertEqual(len(heldout), 6)
        self.assertTrue(development.isdisjoint(heldout))
        self.assertTrue(contract["cells"]["same_candidate_set_across_arms"])
        self.assertEqual(
            contract["factorial_grid"]["joint_pair_likelihood_weight"], [0.0, 2.0]
        )


if __name__ == "__main__":
    unittest.main()
