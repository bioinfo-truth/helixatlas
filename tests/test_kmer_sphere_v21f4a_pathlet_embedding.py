from __future__ import annotations

import json
import unittest

import numpy as np

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4a_pathlet_embedding import (
    CONTRACT,
    CONTRACT_SHA256,
    _balanced_accuracy,
)


class V21f4aPathletEmbeddingTests(unittest.TestCase):
    def test_frozen_contract_and_holdout_boundary(self) -> None:
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(len(contract["authorized_development_accessions"]), 6)
        self.assertEqual(len(contract["sealed_reserved_heldout_accessions"]), 6)
        self.assertTrue(
            set(contract["authorized_development_accessions"]).isdisjoint(
                contract["sealed_reserved_heldout_accessions"]
            )
        )

    def test_balanced_accuracy_is_factor_permutation_invariant(self) -> None:
        labels = np.asarray([0, 0, 1, 1])
        self.assertEqual(_balanced_accuracy(labels, np.asarray([0, 0, 1, 1])), 1.0)
        self.assertEqual(_balanced_accuracy(labels, np.asarray([1, 1, 0, 0])), 1.0)


if __name__ == "__main__":
    unittest.main()
