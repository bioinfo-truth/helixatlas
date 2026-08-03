import gzip
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from kmer_sphere_v12a3_identity_audit import (
    ASSEMBLIES,
    RUNS,
    containment_fraction,
    freeze_panel,
    sample_pairs,
)


class StrainAliasIdentityTests(unittest.TestCase):
    def test_panel_freezes_two_aliases_and_exact_control(self):
        panel = freeze_panel()
        self.assertEqual(panel["status"],
                         "frozen_before_sequence_download_or_inspection")
        self.assertEqual(len(panel["runs"]), 3)
        self.assertEqual(len(panel["assemblies"]), 6)
        self.assertEqual(len(ASSEMBLIES), len(set(ASSEMBLIES)))
        self.assertEqual(sum(row["provenance"] == "strain_alias" for row in RUNS), 2)
        self.assertEqual(sum(row["run_biosample"] == row["assembly_biosample"]
                             for row in RUNS), 1)

    def test_containment_fraction_counts_repeated_read_kmers(self):
        reads = np.asarray([1, 2, 2, 3, 8], dtype=np.uint64)
        genome = np.asarray([2, 3, 4], dtype=np.uint64)
        self.assertEqual(containment_fraction(reads, genome), 3 / 5)

    def test_pair_sampler_counts_pairs_not_individual_reads(self):
        with tempfile.TemporaryDirectory() as temporary:
            paths = [Path(temporary) / name for name in ("r1.gz", "r2.gz")]
            for mate, path in enumerate(paths, start=1):
                with gzip.open(path, "wt") as handle:
                    for index in range(12):
                        handle.write(
                            f"@read{index}/{mate}\nACGTACGT\n+\nFFFFFFFF\n"
                        )
            sampled, metrics = sample_pairs(paths[0], paths[1], 12)
        self.assertEqual(metrics["total_pairs"], 12)
        self.assertEqual(metrics["sampled_pairs"], 12)
        self.assertEqual(metrics["discordant_pair_ids"], 0)
        self.assertEqual(len(sampled), 24)

    def test_completed_identity_audit_preserves_decision_boundary(self):
        root = Path(__file__).parent
        result_path = root / "results/kmer_sphere_v12a3_identity.json"
        if not result_path.exists():
            self.skipTest("formal V12a3 result is absent")
        result = json.loads(result_path.read_text())
        panel = root / "results/kmer_sphere_v12a3_panel.json"
        self.assertEqual(
            result["panel_sha256"], hashlib.sha256(panel.read_bytes()).hexdigest()
        )
        self.assertEqual(len(result["runs"]), 3)
        self.assertTrue(all(row["all_pass"] for row in result["runs"]))
        self.assertTrue(result["advance_to_caller_validation"])
        self.assertFalse(result["advance_to_open_world_claim"])


if __name__ == "__main__":
    unittest.main()
