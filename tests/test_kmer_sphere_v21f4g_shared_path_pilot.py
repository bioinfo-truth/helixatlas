from __future__ import annotations

import json
import unittest

from kmer_sphere_v21b_observable_benchmark import sha256
from kmer_sphere_v21f4g_shared_path_pilot import (
    CONTRACT,
    CONTRACT_SHA256,
    NO_TARGET_CELL_IDS,
    POSITIVE_CELL_IDS,
)


class V21f4gSharedPathPilotTests(unittest.TestCase):
    def test_frozen_case_inventory_and_heldout_boundary(self) -> None:
        self.assertNotEqual(CONTRACT_SHA256, "TO_BE_FROZEN")
        self.assertEqual(sha256(CONTRACT), CONTRACT_SHA256)
        contract = json.loads(CONTRACT.read_text())
        self.assertEqual(tuple(contract["positive_cell_ids"]), POSITIVE_CELL_IDS)
        self.assertEqual(tuple(contract["matched_no_target_cell_ids"]), NO_TARGET_CELL_IDS)
        self.assertEqual(len({cell_id.split(":", 1)[0] for cell_id in POSITIVE_CELL_IDS}), 3)
        self.assertTrue(
            set(contract["authorized_development_accessions"]).isdisjoint(
                contract["sealed_reserved_heldout_accessions"]
            )
        )


if __name__ == "__main__":
    unittest.main()
