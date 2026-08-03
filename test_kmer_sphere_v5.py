import hashlib
import json
import unittest
from pathlib import Path

from kmer_sphere_v5_validation import (
    clustered_error_stream,
    select_configuration,
)
from test_kmer_sphere_v3 import random_dna, toy_assembly


def ablation(rate, call, retained=0, ceiling=0):
    return {
        "branch_signatures_per_callable_mb": rate,
        "sample_call": call,
        "sample_abstain": not call,
        "retained_loci": retained,
        "ceiling_positive_loci": ceiling,
    }


class KmerSphereV5Tests(unittest.TestCase):
    def test_clustered_error_stream_keeps_algorithm_names_opaque(self):
        major = toy_assembly(random_dna(50_000, seed=303), isolate="major")
        rows = list(
            clustered_error_stream(
                major, coverage=1, error_rate=0.0, seed=17
            )
        )
        self.assertTrue(rows)
        names = [read.name for reads, _ in rows for read in reads]
        self.assertTrue(all(name.startswith("F") for name in names))
        self.assertTrue(all("clustered" not in name for name in names))
        self.assertTrue(
            all(read.strain == -1 for reads, _ in rows for read in reads)
        )

    def test_selection_cannot_choose_reject_all_configuration(self):
        names = (
            "baseline", "B", "L", "LB", "G", "GB", "GL", "GLB",
            "P", "PB", "PL", "PLB", "PG", "PGB", "PGL", "PGLB",
        )
        rows = []
        for frontend in ("external_pangenome", "reference_free_unitig"):
            for major, minor in ((20, 0), (100, 0), (95, 5)):
                row = {
                    "frontend": frontend,
                    "major_coverage": major,
                    "minor_coverage": minor,
                    "loci": [],
                    "ablations": {},
                }
                for name in names:
                    row["ablations"][name] = ablation(
                        0.0 if name == "PGLB" else (0.1 if name == "P" else 1.0),
                        minor > 0 and name != "PGLB",
                        retained=0,
                        ceiling=1,
                    )
                rows.append(row)
            for replicate in range(3):
                row = {
                    "frontend": frontend,
                    "major_coverage": 15,
                    "minor_coverage": 5,
                    "loci": [{"ceiling_called": True}],
                    "ablations": {},
                }
                for name in names:
                    feasible = name != "PGLB"
                    row["ablations"][name] = ablation(
                        1.0,
                        feasible,
                        retained=int(feasible),
                        ceiling=1,
                    )
                rows.append(row)
        selected, summaries, advance = select_configuration(rows, [])
        self.assertTrue(advance)
        self.assertEqual(selected, "P")
        reject_all = next(
            row for row in summaries if row["configuration"] == "PGLB"
        )
        self.assertFalse(reject_all["feasibility"]["pass"])

    def test_frozen_panel_is_balanced_and_excludes_v1_to_v4(self):
        path = Path("results/kmer_sphere_v5_panel.json")
        if not path.is_file():
            self.skipTest("v5 panel has not been frozen")
        panel = json.loads(path.read_text())
        self.assertEqual(panel["status"], "frozen_before_v5_candidate_annotation")
        self.assertEqual(len(panel["windows"]), 24)
        counts = {}
        for window in panel["windows"]:
            key = (window["split"], window["stratum"])
            counts[key] = counts.get(key, 0) + 1
        self.assertEqual(
            counts,
            {
                ("development", "medium"): 6,
                ("development", "high"): 6,
                ("heldout", "medium"): 6,
                ("heldout", "high"): 6,
            },
        )
        for prior_path, audit in panel["audit"]["prior_panels"].items():
            prior_file = Path(prior_path)
            self.assertEqual(
                hashlib.sha256(prior_file.read_bytes()).hexdigest(),
                audit["sha256"],
            )
            prior = json.loads(prior_file.read_text())
            for current in panel["windows"]:
                for old in prior["windows"]:
                    self.assertGreaterEqual(
                        abs(current["anchor_position"] - old["anchor_position"]),
                        10_000,
                    )
                    self.assertGreaterEqual(
                        abs(current["target_position"] - old["target_position"]),
                        10_000,
                    )

    def test_formal_artifacts_are_checksum_locked_and_gate_complete(self):
        paths = {
            "selection": Path("results/kmer_sphere_v5_selection.json"),
            "development": Path("results/kmer_sphere_v5_development.json"),
            "heldout": Path("results/kmer_sphere_v5_heldout.json"),
        }
        if not all(path.is_file() for path in paths.values()):
            self.skipTest("formal v5 artifacts have not been generated")

        selection = json.loads(paths["selection"].read_text())
        development = json.loads(paths["development"].read_text())
        heldout = json.loads(paths["heldout"].read_text())
        panel_sha = hashlib.sha256(
            Path("results/kmer_sphere_v5_panel.json").read_bytes()
        ).hexdigest()

        self.assertEqual(selection["status"], "locked_before_heldout")
        self.assertEqual(selection["selected_configuration"], "P")
        self.assertTrue(selection["advance_to_heldout"])
        self.assertEqual(selection["panel_sha256"], panel_sha)
        self.assertEqual(development["panel_sha256"], panel_sha)
        self.assertEqual(heldout["panel_sha256"], panel_sha)
        self.assertEqual(development["selection"], selection)
        self.assertEqual(heldout["selection"], selection)

        for artifact in (development, heldout):
            table = Path(artifact["candidate_table"])
            self.assertEqual(
                hashlib.sha256(table.read_bytes()).hexdigest(),
                artifact["candidate_table_sha256"],
            )
        self.assertEqual(
            selection["development_candidates_sha256"],
            development["candidate_table_sha256"],
        )
        self.assertEqual(len(heldout["libraries"]), 40)
        self.assertEqual(len(heldout["mechanism_controls"]), 8)
        self.assertTrue(heldout["gates"]["evaluated"])
        self.assertFalse(heldout["gates"]["all_pass"])
        self.assertFalse(heldout["gates"]["expand_panel"])


if __name__ == "__main__":
    unittest.main()
