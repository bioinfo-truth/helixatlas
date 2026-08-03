import gzip
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from kmer_sphere_v4_validation import (
    build_paralog_challenge_assembly,
    neutral_stream_library,
    select_configuration,
)
from kmer_sphere_v4_paralog_diagnostic import supports_synthetic_pair
from test_kmer_sphere_v3 import random_dna, toy_assembly


def ablation(
    *,
    rate: float,
    sample_call: bool,
    retained: int = 0,
    ceiling: int = 1,
) -> dict:
    return {
        "branch_signatures_per_callable_mb": rate,
        "sample_call": sample_call,
        "retained_loci": retained,
        "ceiling_positive_loci": ceiling,
    }


class KmerSphereV4Tests(unittest.TestCase):
    def test_algorithm_facing_names_do_not_reveal_source_strain(self):
        major = toy_assembly(random_dna(3_000, seed=101), isolate="major")
        minor = toy_assembly(random_dna(3_000, seed=103), isolate="minor")
        rows = list(
            neutral_stream_library(
                major,
                minor,
                major_coverage=1,
                minor_coverage=1,
                error_rate=0.0,
                seed=7,
            )
        )
        names = [
            read.name
            for reads, _ in rows
            for read in reads
        ]
        self.assertTrue(all(name.startswith("F") for name in names))
        self.assertTrue(all("P0" not in name and "P1" not in name for name in names))
        self.assertEqual(len(names), len(set(names)))
        self.assertEqual(
            {read.strain for reads, _ in rows for read in reads},
            {-1},
        )
        self.assertEqual({origin.strain for _, origin in rows}, {0, 1})

    def test_paralog_challenge_adds_one_mutated_two_kb_copy(self):
        major = toy_assembly(random_dna(50_000, seed=111), isolate="major")
        augmented, audit = build_paralog_challenge_assembly(major, seed=19)
        self.assertEqual(len(augmented.contigs), len(major.contigs) + 1)
        self.assertEqual(len(augmented.contigs[-1]), 2_000)
        self.assertEqual(audit["substitutions"], 40)
        source = major.longest_contig[
            audit["source_start"] : audit["source_start"] + 2_000
        ]
        differences = sum(
            left != right
            for left, right in zip(
                source, augmented.contigs[-1], strict=True
            )
        )
        self.assertEqual(differences, 40)

    def test_paralog_attribution_requires_opposite_copy_support(self):
        self.assertTrue(
            supports_synthetic_pair(
                {
                    "alternate_synthetic": 4,
                    "alternate_source": 0,
                    "dominant_synthetic": 0,
                    "dominant_source": 5,
                }
            )
        )
        self.assertFalse(
            supports_synthetic_pair(
                {
                    "alternate_synthetic": 4,
                    "alternate_source": 0,
                    "dominant_synthetic": 0,
                    "dominant_source": 3,
                }
            )
        )

    def test_selection_first_minimizes_worst_negative_rate(self):
        rows = []
        names = (
            "baseline",
            "U",
            "F",
            "E",
            "C",
            "UF",
            "UE",
            "UC",
            "FE",
            "FC",
            "EC",
            "UFE",
            "UFC",
            "UEC",
            "FEC",
            "UFEC",
        )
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
                        rate=0.1 if name == "U" else 1.0,
                        sample_call=minor > 0,
                        retained=1,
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
                    row["ablations"][name] = ablation(
                        rate=0.1 if name == "U" else 1.0,
                        sample_call=True,
                        retained=1,
                    )
                rows.append(row)
        selected, summaries, advance = select_configuration(rows)
        self.assertEqual(selected, "U")
        self.assertTrue(advance)
        self.assertEqual(len(summaries), 16)

    def test_frozen_panel_is_balanced_and_excludes_prior_panels(self):
        panel_path = Path("results/kmer_sphere_v4_panel.json")
        if not panel_path.is_file():
            self.skipTest("panel-only command has not been run")
        panel = json.loads(panel_path.read_text())
        self.assertEqual(panel["status"], "frozen_before_v4_detector_output")
        self.assertEqual(len(panel["windows"]), 24)
        counts = {}
        for window in panel["windows"]:
            key = (window["split"], window["stratum"])
            counts[key] = counts.get(key, 0) + 1
        self.assertEqual(set(counts.values()), {4})
        for prior_path in panel["audit"]["prior_panels"]:
            prior = json.loads(Path(prior_path).read_text())
            for current in panel["windows"]:
                for old in prior["windows"]:
                    self.assertGreaterEqual(
                        abs(
                            current["anchor_position"]
                            - old["anchor_position"]
                        ),
                        10_000,
                    )
                    self.assertGreaterEqual(
                        abs(
                            current["target_position"]
                            - old["target_position"]
                        ),
                        10_000,
                    )

    def test_completed_heldout_artifacts_match_locked_selection(self):
        result_path = Path("results/kmer_sphere_v4_heldout.json")
        if not result_path.is_file():
            self.skipTest("held-out command has not completed")
        result = json.loads(result_path.read_text())
        selection = json.loads(
            Path("results/kmer_sphere_v4_selection.json").read_text()
        )
        candidate_path = Path(result["candidate_table"])
        digest = hashlib.sha256(candidate_path.read_bytes()).hexdigest()
        with gzip.open(candidate_path, "rt", encoding="utf-8") as handle:
            candidate_table = json.load(handle)
        compact = [
            {key: value for key, value in row.items() if key != "candidates"}
            for row in candidate_table["libraries"]
        ]
        self.assertEqual(len(result["libraries"]), 40)
        self.assertEqual(compact, result["libraries"])
        self.assertEqual(
            len(
                {
                    (row["library_id"], row["frontend"])
                    for row in result["libraries"]
                }
            ),
            40,
        )
        self.assertEqual(result["candidate_table_sha256"], digest)
        self.assertEqual(
            result["selection"]["development_candidates_sha256"],
            selection["development_candidates_sha256"],
        )
        self.assertEqual(
            result["selection"]["selected_configuration"],
            selection["selected_configuration"],
        )
        self.assertTrue(result["gates"]["evaluated"])

    def test_paralog_diagnostic_is_evaluation_only_and_locked(self):
        result_path = Path("results/kmer_sphere_v4_paralog_diagnostic.json")
        if not result_path.is_file():
            self.skipTest("paralog diagnostic has not completed")
        result = json.loads(result_path.read_text())
        selection_path = Path(result["locked_selection"])
        candidate_path = Path(result["candidate_table"])
        self.assertTrue(result["evaluation_only"])
        self.assertTrue(result["selection_unchanged"])
        self.assertEqual(
            result["locked_selection_sha256"],
            hashlib.sha256(selection_path.read_bytes()).hexdigest(),
        )
        self.assertEqual(
            result["candidate_table_sha256"],
            hashlib.sha256(candidate_path.read_bytes()).hexdigest(),
        )
        self.assertEqual(
            {row["frontend"] for row in result["libraries"]},
            {"external_pangenome", "reference_free_unitig"},
        )
        self.assertTrue(
            all(
                row["ablations"]["F"]["synthetic_paralog_detected"]
                for row in result["libraries"]
            )
        )


if __name__ == "__main__":
    unittest.main()
