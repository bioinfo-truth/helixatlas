from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4i_matched_null_margin import CONTRACT, CONTRACT_SHA256


class V21f4iMatchedNullMarginTests(unittest.TestCase):
    def test_frozen_three_block_matched_design(self) -> None:
        self.assertNotEqual(CONTRACT_SHA256, "TO_BE_FROZEN")
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(len(contract["matched_pairs"]), 3)
        self.assertEqual(len({row["cell_id"].split(":", 1)[0] for row in contract["matched_pairs"]}), 3)
        self.assertTrue(
            set(contract["authorized_development_accessions"]).isdisjoint(
                contract["sealed_reserved_heldout_accessions"]
            )
        )


if __name__ == "__main__":
    unittest.main()
