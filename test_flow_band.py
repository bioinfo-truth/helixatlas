import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np

from flow_band_validation import (
    LOCAL_LENGTH,
    VARIANTS,
    Window,
    calibrate,
    detect_window,
    kmer_divergence,
    oriented_interval,
    simulate_library_window,
)
from pilot import project_sketch, reverse_complement
from vectorizers import build_specs, vectorize_reads


class FlowBandValidationTests(unittest.TestCase):
    def test_calibration_ignores_heldout_observations(self):
        def row(split, positive, score):
            return {
                "split": split,
                "minor_coverage": 5 if positive else 0,
                "stratum": "high",
                "truth_positive": positive,
                "scores": {name: score for name in VARIANTS},
            }

        development = [
            row("development", False, 0.1),
            row("development", False, 0.2),
            row("development", True, 0.8),
            row("development", True, 0.9),
        ]
        baseline = calibrate(development)
        with_heldout = calibrate(
            development
            + [
                row("heldout", False, 1.0),
                row("heldout", True, 0.0),
            ]
        )
        self.assertEqual(baseline.thresholds, with_heldout.thresholds)

    def test_oriented_interval_is_reverse_complement_invariant(self):
        rng = np.random.default_rng(7)
        sequence = "".join(rng.choice(list("ACGT"), size=4_000))
        position = 1_800
        observed = oriented_interval(sequence, position, True, 2_000)
        reversed_sequence = reverse_complement(sequence)
        reversed_position = len(sequence) - position - 31
        reversed_observed = oriented_interval(
            reversed_sequence,
            reversed_position,
            False,
            2_000,
        )
        self.assertEqual(observed, reversed_observed)

    def test_kmer_divergence_bounds_and_identity(self):
        sequence = "ACGT" * 500
        self.assertEqual(kmer_divergence(sequence, sequence), 0.0)
        observed = kmer_divergence(sequence, "TGCA" * 500)
        self.assertGreaterEqual(observed, 0.0)
        self.assertLessEqual(observed, 1.0)

    def test_absolute_coverage_controls_read_count(self):
        rng = np.random.default_rng(13)
        sequence = "".join(rng.choice(list("ACGT"), size=LOCAL_LENGTH))
        window = Window(
            window_id="test",
            split="development",
            stratum="high",
            anchor_position=20_000,
            target_position=20_000,
            divergence=1.0,
            anchor_sequence=sequence,
            target_sequence=sequence,
            truth_profile=(1.0,),
            truth_peak_bp=1_000,
        )
        reads = simulate_library_window(
            window,
            total_coverage=20,
            minor_coverage=5,
            error_rate=0,
            rng=rng,
            prefix="test",
        )
        expected_pairs = round(15 * LOCAL_LENGTH / 300) + round(
            5 * LOCAL_LENGTH / 300
        )
        self.assertEqual(len(reads), 2 * expected_pairs)
        self.assertEqual(sum(read.strain == 1 for read in reads), 2 * round(5 * LOCAL_LENGTH / 300))

    def test_detector_returns_finite_ordered_scores(self):
        rng = np.random.default_rng(17)
        sequence = "".join(rng.choice(list("ACGT"), size=LOCAL_LENGTH))
        mutated = "".join(
            base if index % 11 else {"A": "C", "C": "G", "G": "T", "T": "A"}[base]
            for index, base in enumerate(sequence)
        )
        window = Window(
            window_id="synthetic",
            split="development",
            stratum="high",
            anchor_position=20_000,
            target_position=20_000,
            divergence=kmer_divergence(sequence, mutated),
            anchor_sequence=sequence,
            target_sequence=mutated,
            truth_profile=(1.0,),
            truth_peak_bp=1_000,
        )
        reads = simulate_library_window(
            window,
            total_coverage=40,
            minor_coverage=10,
            error_rate=0,
            rng=rng,
            prefix="synthetic",
        )
        spec = {
            item.name: item for item in build_specs()
        }["single_k15"]
        projected = project_sketch(vectorize_reads(reads, spec), 128, 19)
        scores = detect_window(reads, projected)
        for name in (
            "density_only",
            "density_bandwidth",
            "density_bandwidth_flow",
            "density_bandwidth_flow_mate",
        ):
            self.assertTrue(np.isfinite(scores[name]))
            self.assertGreaterEqual(scores[name], 0.0)

        relabeled = [
            replace(read, strain=1 - read.strain)
            for read in reads
        ]
        relabeled_scores = detect_window(relabeled, projected)
        for name in (
            "density_only",
            "density_bandwidth",
            "density_bandwidth_flow",
            "density_bandwidth_flow_mate",
        ):
            self.assertEqual(scores[name], relabeled_scores[name])


if __name__ == "__main__":
    unittest.main()
