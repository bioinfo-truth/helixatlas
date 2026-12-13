import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts import m1_4_pilot_screen as pilot
from scripts.m1_4_genome_sim import PANEL


class PilotScreenTests(unittest.TestCase):
    def test_refseq_version_is_checked_before_recording_source(self):
        def fetch(_, destination):
            destination.write_text(">NC_004567.1\nACGT\n")
            return "fixture-digest"

        with TemporaryDirectory() as temp:
            with patch.object(pilot, "download", side_effect=fetch), patch.object(pilot, "emit") as emit:
                with self.assertRaisesRegex(ValueError, "NC_004567.2"):
                    pilot.chromosome(Path(temp), "NC_004567.2")
                emit.assert_not_called()

    def test_skani_record_preserves_direction_specific_coverage(self):
        stdout = (b"Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\n"
                  b"a.fa\tb.fa\t99.14\t90.05\t93.16\n")
        with patch.object(pilot, "run", return_value=stdout) as run:
            result = pilot.ani(Path("skani"), Path("a.fa"), Path("b.fa"))
        self.assertEqual(run.call_args.args[0][-4:], ["-r", Path("a.fa"), "-q", Path("b.fa")])
        self.assertEqual(result, {"identity_pct": 99.14, "reference_coverage_pct": 90.05,
                                  "query_coverage_pct": 93.16})

    def test_reciprocal_repeat_rows_are_counted_once(self):
        text = ("a\t1000\t0\t500\t+\ta\t1000\t500\t1000\n"
                "a\t1000\t500\t1000\t+\ta\t1000\t0\t500\n"
                "a\t1000\t0\t500\t+\ta\t1000\t0\t500\n"
                "a\t1000\t0\t100\t+\ta\t1000\t500\t600\n")
        with patch.object(pilot, "run", return_value=text.encode("ascii")):
            metrics = pilot.repeats(Path("minimap2"), Path("a.fa"))
        self.assertEqual((metrics["chain_count"], metrics["longest_chain_bp"]), (1, 500))

    def test_unrun_ledger_preserves_all_authorized_seats_and_unknown_comparisons(self):
        panel = json.loads(PANEL.read_text())
        ledger = json.loads((PANEL.parent / "pilot-7666348104" / "ledger.json").read_text())
        self.assertEqual([row["condition"] for row in ledger["slots"]],
                         [row["id"] for row in panel["conditions"]])
        self.assertEqual(len(ledger["slots"]), 12)
        self.assertTrue(all(row["status"] == "not_run" and row["reason"]
                            and row["prediction"] is row["reference"] is None
                            for row in ledger["slots"]))
        self.assertEqual(ledger["family"]["admitted"], 0)
        self.assertEqual(ledger["consumed"]["read_pairs"], 0)
        self.assertEqual(ledger["comparison"], {"old_c_to_strong_c": None, "strong_c_to_d": None})
