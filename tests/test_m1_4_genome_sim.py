from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from helixatlas_sphere.fastq import FastqRecord, iter_pairs
from scripts.m1_4_genome_sim import PANEL, fragment_truth, mix_wgsim, plan, requested_pairs, seed_bytes


def record(sequence):
    return FastqRecord("@test", sequence, "+", "I" * len(sequence))


def write_manifest(directory, bases):
    sources = []
    for source in ("source_a", "source_b"):
        fasta = directory / f"{source}.fa"
        fasta.write_text(f">{source}\n{bases}\n")
        sources.append({"id": source, "fasta": fasta.name, "start0": 0,
                        "sha256": sha256(fasta.read_bytes()).hexdigest()})
    manifest = directory / "manifest.json"
    manifest.write_text(json.dumps({"library_id": "fixture", "condition": "A", "sources": sources}))
    return manifest


def exact_repeat_pairs(command, **kwargs):
    fasta, r1, r2 = map(Path, command[-3:])
    count = int(command[command.index("-N") + 1])
    for mate, path in enumerate((r1, r2), 1):
        path.write_text("".join(
            f"@{fasta.stem}_1_500_0:0:0_0:0:0_{index:x}/{mate}\n{'AT' * 75}\n+\n{'I' * 150}\n"
            for index in range(count)
        ))
    return subprocess.CompletedProcess(command, 0, stdout=b"")


class GenomeSimulationTests(unittest.TestCase):
    def test_panel_retains_every_unregistered_slot_within_budget(self):
        receipt = plan(json.loads(PANEL.read_text()))
        keys = {(row["family"], row["condition"]) for row in receipt["slots"]}
        self.assertEqual(len(keys), 36)
        self.assertTrue(all(row["reason"] for row in receipt["slots"]))
        self.assertEqual(receipt["upper_pairs_including_calibration_and_smoke"], 684828)

    def test_pair_counts_use_both_read_lengths_and_individual_rounding(self):
        self.assertEqual(requested_pairs(0.2, 20000), 13)
        self.assertEqual(requested_pairs(5, 6000000), 100000)

    def test_seed_derivation_separates_purpose_and_source(self):
        key = bytes(32)
        self.assertEqual(seed_bytes(key, "wgsim", "case", "a"), seed_bytes(key, "wgsim", "case", "a"))
        self.assertNotEqual(seed_bytes(key, "wgsim", "case", "a"), seed_bytes(key, "wgsim", "case", "b"))
        self.assertNotEqual(seed_bytes(key, "wgsim", "case", "a"), seed_bytes(key, "shuffle", "case", "a"))

    def test_wgsim_coordinates_use_inclusive_header_end_and_both_mate_orders(self):
        bases = "G" + "A" * 150 + "C" * 150 + "A"
        header = "source_with_underscores_2_301_0:0:0_0:0:0_2a"
        first, second = record("A" * 150), record("G" * 150)
        for forward, mates in ((1, (first, second)), (2, (second, first))):
            with self.subTest(forward=forward):
                self.assertEqual(fragment_truth(header, "source_with_underscores", bases, 1000, *mates),
                                 {"start0": 1001, "end0": 1301, "forward_mate": forward})

    def test_wgsim_rejects_mutation_bounds_and_sequence_mismatch(self):
        for coords, errors, bases, first, second in (
            ("1_300", "0:1:0", "A" * 150 + "C" * 150, "A", "G"),
            ("1_301", "0:0:0", "A" * 150 + "C" * 150, "A", "G"),
            ("1_300", "0:0:0", "A" * 150 + "C" * 150, "A", "C"),
            ("1_300", "0:0:0", "A" * 150 + "T" * 150, "C", "C"),
        ):
            with self.subTest(coords=coords, errors=errors, second=second):
                with self.assertRaises(ValueError):
                    fragment_truth(f"source_{coords}_{errors}_0:0:0_1", "source", bases, 0,
                                   record(first * 150), record(second * 150))

    def test_mix_preserves_ambiguous_repeats_in_truth_and_fastq(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            manifest = write_manifest(root, "AT" * 360)
            output = root / "mixed"
            with patch("scripts.m1_4_genome_sim.subprocess.run", side_effect=exact_repeat_pairs):
                mix_wgsim(json.loads(PANEL.read_text()), manifest, Path(sys.executable), bytes(32), output)

            truth = [json.loads(line) for line in (output / "scoring/truth.jsonl").read_text().splitlines()]
            receipt = json.loads((output / "scoring/receipt.json").read_text())
            pairs = list(iter_pairs(output / "prediction/1.fq", output / "prediction/2.fq"))
            self.assertEqual((receipt["pairs"], receipt["ambiguous_orientation_pairs"]), (24, 24))
            self.assertEqual([row["molecule"] for row in truth], [pair[1] for pair in pairs])
            self.assertEqual({(row["start0"], row["end0"], row["forward_mate"]) for row in truth},
                             {(0, 500, None)})

    def test_mix_rejects_all_n_without_launching_wgsim(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            manifest = write_manifest(root, "N" * 720)
            with patch("scripts.m1_4_genome_sim.subprocess.run") as run:
                with self.assertRaisesRegex(ValueError, "source_a.*no N-free 150 bp mate"):
                    mix_wgsim(json.loads(PANEL.read_text()), manifest, Path(sys.executable), bytes(32),
                              root / "mixed")
            run.assert_not_called()
            self.assertEqual({path.name for path in root.iterdir()}, {"manifest.json", "source_a.fa", "source_b.fa"})

    def test_mix_timeout_cleans_partial_second_source_and_does_not_publish(self):
        def run(command, **kwargs):
            if Path(command[-3]).stem == "source_a":
                return exact_repeat_pairs(command, **kwargs)
            Path(command[-2]).write_text("partial output")
            raise subprocess.TimeoutExpired(command, kwargs["timeout"])

        with TemporaryDirectory() as directory:
            root = Path(directory)
            manifest = write_manifest(root, "AT" * 360)
            with patch("scripts.m1_4_genome_sim.subprocess.run", side_effect=run) as simulator:
                with self.assertRaisesRegex(ValueError, "fixture.*source_b.*timed out after 3 s"):
                    mix_wgsim(json.loads(PANEL.read_text()), manifest, Path(sys.executable), bytes(32),
                              root / "mixed", timeout_seconds=3)
            self.assertEqual([call.kwargs["timeout"] for call in simulator.call_args_list], [3, 3])
            self.assertEqual({path.name for path in root.iterdir()}, {"manifest.json", "source_a.fa", "source_b.fa"})
