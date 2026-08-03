import hashlib
import json
import unittest
from pathlib import Path

from kmer_sphere_v8_read_validation import (
    MIN_CALLED_ANCHORS,
    MIN_PHASED_FRAGMENTS,
    _marker_index,
    _stable_seed,
    phased_start_mass,
)


class NeighborhoodReadValidationTests(unittest.TestCase):
    def test_seed_is_stable_and_library_specific(self):
        self.assertEqual(_stable_seed("library-a"), _stable_seed("library-a"))
        self.assertNotEqual(_stable_seed("library-a"), _stable_seed("library-b"))

    def test_phased_mass_requires_two_islands_and_decreases_with_error(self):
        two_islands = [(100, 0), (101, 0), (102, 0), (180, 1), (181, 1), (182, 1)]
        exact = phased_start_mass(1_000, two_islands, 0.0)
        noisy = phased_start_mass(1_000, two_islands, 0.01)
        self.assertGreater(exact, 0.0)
        self.assertGreater(exact, noisy)
        self.assertEqual(phased_start_mass(1_000, two_islands[:3], 0.0), 0.0)

    def test_frozen_panel_has_signatures_and_randomized_library_units(self):
        root = Path(__file__).parent
        panel_path = root / "results/kmer_sphere_v8_read_panel.json"
        if not panel_path.exists():
            self.skipTest("frozen v8 panel is absent")
        panel = json.loads(panel_path.read_text())
        self.assertEqual(panel["status"], "frozen_before_v8_library_simulation")
        self.assertEqual(len(panel["libraries"]), 102)
        self.assertEqual(panel["signature_counts"]["HDE06"]["anchors"], 141)
        self.assertEqual(panel["signature_counts"]["HDE04"]["anchors"], 108)
        self.assertEqual(panel["signature_counts"]["HDE06"]["markers"], 6101)
        self.assertEqual(panel["signature_counts"]["HDE04"]["markers"], 4452)
        self.assertEqual(
            sorted(row["run_order"] for row in panel["libraries"]), list(range(102))
        )
        self.assertEqual(
            len({row["seed"] for row in panel["libraries"]}), len(panel["libraries"])
        )
        codes, anchors, islands, anchor_keys = _marker_index(panel)
        self.assertEqual(len(codes), 6101 + 4452)
        self.assertEqual(len(set(map(int, codes))), len(codes))
        self.assertEqual(len(anchor_keys), 141 + 108)
        self.assertEqual(len(anchors), len(islands))

    def test_mechanism_controls_cannot_meet_frozen_sample_gate_by_construction(self):
        root = Path(__file__).parent
        panel_path = root / "results/kmer_sphere_v8_read_panel.json"
        if not panel_path.exists():
            self.skipTest("frozen v8 panel is absent")
        panel = json.loads(panel_path.read_text())
        controls = [row for row in panel["libraries"] if row["category"] == "mechanism_control"]
        self.assertEqual(len(controls), 12)
        for row in controls:
            spike = row["spike"]
            if spike["type"] == "one_anchor_phased":
                self.assertLess(1, MIN_CALLED_ANCHORS)
                self.assertGreaterEqual(spike["fragments"], MIN_PHASED_FRAGMENTS)
            else:
                self.assertEqual(spike["type"], "three_anchor_unphased")

    def test_completed_artifacts_match_frozen_panel_and_decision(self):
        root = Path(__file__).parent
        result_path = root / "results/kmer_sphere_v8_read_validation.json"
        if not result_path.exists():
            self.skipTest("formal v8 result is absent")
        result = json.loads(result_path.read_text())
        panel_path = root / "results/kmer_sphere_v8_read_panel.json"
        digest = hashlib.sha256(panel_path.read_bytes()).hexdigest()
        self.assertEqual(result["panel"]["panel_sha256"], digest)
        self.assertEqual(result["panel"]["libraries"], 102)
        self.assertEqual(len(result["libraries"]), 102)
        self.assertEqual(
            result["advance_to_full_read_implementation"],
            result["gate_summary"]["all_pass"],
        )
        self.assertFalse(result["gate_summary"]["all_pass"])
        self.assertFalse(result["advance_to_full_read_implementation"])
        gates = result["gate_summary"]["gates"]
        self.assertEqual(gates["HDE04_standard_sensitivity"]["numerator"], 14)
        self.assertEqual(gates["HDE04_standard_sensitivity"]["denominator"], 14)
        self.assertEqual(gates["HDE06_standard_sensitivity"]["numerator"], 5)
        self.assertEqual(gates["HDE06_standard_sensitivity"]["denominator"], 5)
        self.assertEqual(gates["HDE04_low_sensitivity"]["numerator"], 7)
        self.assertEqual(gates["HDE04_low_sensitivity"]["denominator"], 14)
        self.assertFalse(gates["HDE04_low_sensitivity"]["pass"])
        self.assertEqual(gates["HDE06_low_sensitivity"]["numerator"], 4)
        self.assertEqual(gates["HDE04_false_positive_calls"]["value"], 0)
        self.assertEqual(gates["HDE06_false_positive_calls"]["value"], 0)
        self.assertEqual(gates["mechanism_control_calls"]["value"], 0)
        self.assertEqual(len(result["assembly_profiles"]), 30)
        for row in result["libraries"]:
            self.assertEqual(
                set(row["calls"]),
                {
                    label
                    for label, metrics in row["target_metrics"].items()
                    if metrics["anchors_with_minimum_support"] >= MIN_CALLED_ANCHORS
                },
            )


if __name__ == "__main__":
    unittest.main()
