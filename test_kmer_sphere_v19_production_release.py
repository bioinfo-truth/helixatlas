import gzip
import json
import shutil
import tempfile
import unittest
from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path

from helixatlas_caller import InputValidationError, ReleaseIntegrityError, analyze_fastq, validate_release
from helixatlas_caller.cli import main as cli_main
from helixatlas_caller.monitoring import summarize_results
from kmer_sphere_v19_productionize import (
    FIXTURE_DIR,
    PACKAGE_DATA,
    RELEASE_DIR,
    sha256,
    verify_frozen_release,
)


class V19ProductionReleaseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.positive_r1 = FIXTURE_DIR / "positive_HDE04_R1.fastq"
        cls.positive_r2 = FIXTURE_DIR / "positive_HDE04_R2.fastq"
        cls.negative_r1 = FIXTURE_DIR / "negative_R1.fastq"
        cls.negative_r2 = FIXTURE_DIR / "negative_R2.fastq"
        cls.supported = {
            "reporting_target_depth": 0.5,
            "estimated_substitution_error": 0.002,
            "estimated_insert_size": 350,
            "context": "outside_background",
        }

    def call_positive(self, **overrides):
        parameters = dict(self.supported)
        parameters.update(overrides)
        return analyze_fastq(self.positive_r1, self.positive_r2, **parameters)

    def test_release_artifacts_and_source_contract_are_frozen(self):
        integrity = validate_release()
        self.assertTrue(integrity["valid"])
        self.assertEqual((integrity["anchors"], integrity["markers"]), (249, 10_553))
        self.assertTrue(verify_frozen_release()["valid"])
        spec = json.loads((PACKAGE_DATA / "release_spec.json").read_text())
        self.assertEqual(spec["caller"]["candidate_id"], "sparse_o8_t8_c050")
        self.assertEqual(spec["operating_envelope"]["outside_envelope_action"], "abstain_unsupported")
        self.assertEqual(sha256(PACKAGE_DATA / "marker_database.json.gz"), spec["artifacts"]["marker_database_sha256"])

    def test_supported_positive_and_negative_regressions(self):
        positive = self.call_positive()
        negative = analyze_fastq(self.negative_r1, self.negative_r2, **self.supported)
        self.assertEqual((positive["status"], positive["calls"]), ("complete", ["HDE04"]))
        self.assertEqual((negative["status"], negative["calls"]), ("complete", []))
        self.assertEqual(positive["evidence"]["HDE04"]["anchors_with_any_phased_fragment"], 8)
        self.assertEqual(positive["evidence"]["HDE04"]["total_phased_fragments"], 8)

    def test_unsupported_inputs_suppress_raw_positive_evidence(self):
        cases = (
            {"reporting_target_depth": 0.25},
            {"estimated_substitution_error": 0.021},
            {"estimated_insert_size": 300},
            {"context": None},
        )
        for override in cases:
            with self.subTest(override=override):
                result = self.call_positive(**override)
                self.assertEqual(result["status"], "abstain_unsupported")
                self.assertEqual(result["calls"], [])
                self.assertEqual(result["raw_candidate_calls"], ["HDE04"])
                self.assertTrue(result["qc"]["unsupported_reasons"])

    def test_missing_operating_metadata_is_not_a_negative(self):
        result = analyze_fastq(self.positive_r1, self.positive_r2)
        self.assertEqual(result["status"], "abstain_unsupported")
        self.assertEqual(result["calls"], [])
        self.assertEqual(result["raw_candidate_calls"], ["HDE04"])
        self.assertEqual(len(result["qc"]["unsupported_reasons"]), 4)

    def test_non_pe150_is_an_abstention(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for mate in (1, 2):
                (root / f"r{mate}.fastq").write_text(f"@x/{mate}\n{'A' * 149}\n+\n{'I' * 149}\n")
            result = analyze_fastq(root / "r1.fastq", root / "r2.fastq", **self.supported)
        self.assertEqual(result["status"], "abstain_unsupported")
        self.assertFalse(result["qc"]["scanner_eligible"])
        self.assertIn("read_length_outside_validated_envelope", result["qc"]["unsupported_reasons"])

    def test_malformed_truncated_empty_and_mismatched_pairs_fail_closed(self):
        cases = (
            ("@x/1\nAAAA\n+\n", "@x/2\nAAAA\n+\nIIII\n"),
            ("", ""),
            ("@x/1\nAAAA\n+\nIIII\n", "@y/2\nAAAA\n+\nIIII\n"),
            ("@x/2\nAAAA\n+\nIIII\n", "@x/1\nAAAA\n+\nIIII\n"),
            ("@x/1\nAAAA\n+\nIII\n", "@x/2\nAAAA\n+\nIIII\n"),
            ("@x/1\nAAZX\n+\nIIII\n", "@x/2\nAAAA\n+\nIIII\n"),
        )
        for first, second in cases:
            with self.subTest(first=first[:10], second=second[:10]), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                (root / "r1.fastq").write_text(first)
                (root / "r2.fastq").write_text(second)
                with self.assertRaises(InputValidationError):
                    analyze_fastq(root / "r1.fastq", root / "r2.fastq", **self.supported)

    def test_casava_and_gzip_inputs_are_supported(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for source, target, mate in (
                (self.positive_r1, root / "r1.fastq.gz", 1),
                (self.positive_r2, root / "r2.fastq.gz", 2),
            ):
                text = source.read_text().replace(f"/{mate}\n", f" {mate}:N:0:1\n")
                with gzip.open(target, "wt") as handle:
                    handle.write(text)
            result = analyze_fastq(root / "r1.fastq.gz", root / "r2.fastq.gz", **self.supported)
        self.assertEqual(result["calls"], ["HDE04"])

    def test_api_output_is_exactly_deterministic(self):
        self.assertEqual(self.call_positive(), self.call_positive())

    def test_corrupted_marker_database_fails_integrity_check(self):
        with tempfile.TemporaryDirectory() as directory:
            corrupted = Path(directory) / "markers.json.gz"
            shutil.copyfile(PACKAGE_DATA / "marker_database.json.gz", corrupted)
            with corrupted.open("ab") as handle:
                handle.write(b"corruption")
            with self.assertRaises(ReleaseIntegrityError):
                validate_release(corrupted, PACKAGE_DATA / "release_spec.json")

    def test_same_file_and_corrupt_gzip_fail_closed(self):
        with self.assertRaises(InputValidationError):
            analyze_fastq(self.positive_r1, self.positive_r1, **self.supported)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "r1.fastq.gz").write_bytes(b"\x1f\x8bnot-a-valid-stream")
            (root / "r2.fastq.gz").write_bytes(b"\x1f\x8bnot-a-valid-stream")
            with self.assertRaises(InputValidationError):
                analyze_fastq(root / "r1.fastq.gz", root / "r2.fastq.gz", **self.supported)

    def test_cli_writes_atomic_json_and_returns_structured_errors(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "result.json"
            argv = [
                "call", "--r1", str(self.positive_r1), "--r2", str(self.positive_r2),
                "--reporting-target-depth", "0.5", "--estimated-substitution-error", "0.002",
                "--estimated-insert-size", "350", "--context", "outside_background",
                "--output", str(output),
            ]
            self.assertEqual(cli_main(argv), 0)
            self.assertEqual(json.loads(output.read_text())["calls"], ["HDE04"])
            error = StringIO()
            with redirect_stderr(error):
                code = cli_main(["call", "--r1", "missing", "--r2", "missing"])
            self.assertEqual(code, 2)
            self.assertEqual(json.loads(error.getvalue())["error"], "InputValidationError")

    def test_monitoring_flags_unsupported_and_call_rate_drift(self):
        positive = self.call_positive()
        unsupported = self.call_positive(reporting_target_depth=0.25)
        summary = summarize_results(
            [positive, unsupported],
            baseline={"call_rates": {"HDE04": 0.0, "HDE06": 0.0}},
            maximum_unsupported_fraction=0.1,
            maximum_absolute_call_rate_shift=0.2,
        )
        self.assertFalse(summary["healthy"])
        self.assertIn("unsupported_fraction_above_limit", summary["alerts"])
        self.assertIn("call_rate_shift:HDE04", summary["alerts"])

    def test_output_schema_has_stable_top_level_contract(self):
        schema = json.loads((PACKAGE_DATA / "output_schema.json").read_text())
        result = self.call_positive()
        self.assertEqual(set(result), set(schema["required"]))
        self.assertEqual(result["schema_version"], schema["properties"]["schema_version"]["const"])
        self.assertEqual(result["release_version"], schema["properties"]["release_version"]["const"])


if __name__ == "__main__":
    unittest.main()
