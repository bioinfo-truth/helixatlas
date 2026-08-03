import gzip
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from kmer_sphere_v11_validation import ExactPatternOracle, decode_canonical_code
from kmer_sphere_v12b_empirical_validation import (
    RUN_SPECS,
    V8_PANEL,
    _validate_ena_rows,
    aggregate_decision,
    build_panel,
    failure_reasons,
    indices_sha256,
    materialize_libraries,
    scan_pairs_variable,
    selected_indices,
)
from kmer_sphere_v8_read_validation import _marker_index


def ena_fixture():
    rows = []
    for spec in RUN_SPECS:
        run = spec["run_accession"]
        rows.append({
            "run_accession": run,
            "experiment_accession": "SRX1",
            "sample_accession": spec["run_biosample"],
            "secondary_sample_accession": "SRS1",
            "study_accession": "PRJNA1",
            "scientific_name": "Segatella copri",
            "instrument_platform": "ILLUMINA",
            "instrument_model": "Illumina test",
            "library_strategy": "WGS",
            "library_source": "GENOMIC",
            "library_layout": "PAIRED",
            "read_count": "12000000",
            "base_count": "3600000000",
            "fastq_ftp": (
                f"ftp.sra.ebi.ac.uk/vol1/fastq/{run}/{run}_1.fastq.gz;"
                f"ftp.sra.ebi.ac.uk/vol1/fastq/{run}/{run}_2.fastq.gz"
            ),
            "fastq_bytes": "100;101",
            "fastq_md5": "0" * 32 + ";" + "1" * 32,
            "first_public": "2020-01-01",
        })
    return rows


class EmpiricalV12bTests(unittest.TestCase):
    def test_panel_has_frozen_biological_and_technical_replication(self):
        panel = build_panel(ena_fixture())
        self.assertEqual(len(panel["sources"]), 6)
        self.assertEqual(len(panel["libraries"]), 38)
        positives = [row for row in panel["libraries"] if row["category"] == "positive"]
        self.assertEqual(len(positives), 36)
        self.assertEqual({row["biological_unit"] for row in positives},
                         {row["run_accession"] for row in RUN_SPECS
                          if row["role"] == "positive"})
        for unit in {row["biological_unit"] for row in positives}:
            unit_rows = [row for row in positives if row["biological_unit"] == unit]
            self.assertEqual(sorted(row["target_coverage"] for row in unit_rows),
                             [0.25] * 3 + [0.5] * 3 + [1.0] * 3)
        self.assertFalse(panel["claim_boundary"]["open_world_claim"])

    def test_exact_run_metadata_validation_rejects_a_substitution(self):
        rows = ena_fixture()
        rows[0]["sample_accession"] = "SAMN_SUBSTITUTED"
        with self.assertRaisesRegex(ValueError, "unexpected sample_accession"):
            _validate_ena_rows(rows)

    def test_sampling_is_deterministic_and_without_replacement(self):
        first = selected_indices(1000, 250, 77)
        second = selected_indices(1000, 250, 77)
        self.assertTrue(np.array_equal(first, second))
        self.assertEqual(len(np.unique(first)), 250)
        self.assertEqual(indices_sha256(first), indices_sha256(second))

    def test_variable_length_numeric_scanner_matches_string_oracle(self):
        v8 = json.loads(V8_PANEL.read_text())
        codes, anchors, islands, _ = _marker_index(v8)
        anchor = int(anchors[0])
        marker_indexes = []
        observed_islands = set()
        for index in np.flatnonzero(anchors == anchor):
            island = int(islands[index])
            if island not in observed_islands:
                observed_islands.add(island)
                marker_indexes.append(int(index))
            if len(marker_indexes) == 2:
                break
        self.assertEqual(len(marker_indexes), 2)
        patterns = [decode_canonical_code(int(codes[index])) for index in marker_indexes]
        pairs = [
            ("A" * 17 + patterns[0] + "C" * 83,
             "G" * 41 + patterns[1] + "T" * 59),
            ("A" * 251, "C" * 146),
        ]
        numeric = scan_pairs_variable(pairs, codes, anchors, islands, len(set(anchors)))
        oracle = ExactPatternOracle(codes, anchors, islands, len(set(anchors)))
        string_counts = oracle.count_pairs(pairs)
        self.assertTrue(np.array_equal(numeric, string_counts))
        self.assertEqual(int(numeric[anchor]), 1)

    def test_failure_attribution_uses_locked_thresholds(self):
        caller = {
            "minimum_occupied_anchors": 8,
            "minimum_total_phased_fragments": 8,
            "maximum_single_anchor_fraction": 0.5,
        }
        metrics = {
            "anchors_with_any_phased_fragment": 4,
            "total_phased_fragments": 7,
            "maximum_single_anchor_fraction": 0.75,
        }
        self.assertEqual(failure_reasons(metrics, caller), [
            "occupied_anchors_below_8", "phased_fragments_below_8",
            "single_anchor_concentration_above_0.50",
        ])

    def test_decision_requires_each_biological_unit_not_pooled_replicates(self):
        rows = []
        for unit, label in (("u1", "HDE04"), ("u2", "HDE04"),
                            ("u3", "HDE06"), ("u4", "HDE06")):
            for coverage in (1.0, 0.5, 0.25):
                for replicate in (1, 2, 3):
                    rows.append({
                        "category": "positive", "biological_unit": unit,
                        "target_label": label, "target_coverage": coverage,
                        "numeric_calls": [label], "unexpected_absent_labels": [],
                        "parsed_materialized_exact": True,
                        "numeric_oracle_exact": True,
                    })
        for unit in ("background", "outside"):
            rows.append({
                "category": unit, "biological_unit": unit,
                "target_label": None, "target_coverage": None,
                "numeric_calls": [], "unexpected_absent_labels": [],
                "parsed_materialized_exact": True, "numeric_oracle_exact": True,
            })
        passed = aggregate_decision({}, {"all_pass": True}, rows)
        self.assertTrue(passed["all_gates_pass"])
        self.assertFalse(passed["advance_to_open_world_claim"])
        failed_row = next(row for row in rows
                          if row["biological_unit"] == "u1"
                          and row["target_coverage"] == 1.0)
        failed_row["numeric_calls"] = []
        failed = aggregate_decision({}, {"all_pass": True}, rows)
        self.assertFalse(failed["gates"]["one_x_all_units_three_of_three"])
        self.assertFalse(failed["advance_to_next_closed_panel_stage"])

    def test_one_pass_materialization_reconciles_a_variable_length_source(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source_paths = [root / f"source_{mate}.fastq.gz" for mate in (1, 2)]
            for mate, path in enumerate(source_paths, 1):
                with gzip.open(path, "wt") as handle:
                    for index in range(10):
                        sequence = ("ACGT" * 3)[:7 + mate]
                        handle.write(
                            f"@read{index} {mate}/2\n{sequence}\n+\n"
                            f"{'F' * len(sequence)}\n"
                        )
            files = []
            for mate, path in enumerate(source_paths, 1):
                files.append({
                    "mate": mate, "local_path": str(path),
                    "bytes": path.stat().st_size,
                    "md5": hashlib.md5(path.read_bytes()).hexdigest(),
                })
            seed = 991
            indexes = selected_indices(10, 5, seed)
            panel = {
                "sources": [{
                    "run_accession": "RUN1", "source_pair_count": 10,
                    "source_base_count": 170, "genome_size": 17, "files": files,
                }],
                "libraries": [{
                    "library_id": "tiny", "components": [{
                        "run_accession": "RUN1", "expected_pair_count": 5,
                        "sampling_seed": seed,
                        "selected_indices_sha256": indices_sha256(indexes),
                    }],
                }],
            }
            result = materialize_libraries(
                panel, path=root / "materialization.json", library_dir=root / "libraries"
            )
            self.assertTrue(result["all_pass"])
            self.assertEqual(result["libraries"][0]["written_pair_count"], 5)

    def test_completed_formal_result_preserves_frozen_decision_boundary(self):
        root = Path(__file__).parent
        result_path = root / "results/kmer_sphere_v12b_validation.json"
        if not result_path.exists():
            self.skipTest("formal V12b result is absent")
        result = json.loads(result_path.read_text())
        panel_path = root / "results/kmer_sphere_v12b_panel.json"
        materialization_path = root / "results/kmer_sphere_v12b_materialization.json"
        self.assertEqual(
            result["panel_sha256"], hashlib.sha256(panel_path.read_bytes()).hexdigest()
        )
        self.assertEqual(
            result["materialization_sha256"],
            hashlib.sha256(materialization_path.read_bytes()).hexdigest(),
        )
        self.assertEqual(len(result["libraries"]), 38)
        self.assertTrue(result["all_gates_pass"])
        self.assertTrue(result["advance_to_next_closed_panel_stage"])
        self.assertFalse(result["advance_to_open_world_claim"])
        self.assertEqual(result["absent_label_call_count"], 0)
        self.assertTrue(all(row["numeric_oracle_exact"] for row in result["libraries"]))


if __name__ == "__main__":
    unittest.main()
