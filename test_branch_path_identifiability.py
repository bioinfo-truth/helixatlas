import unittest

import numpy as np

from branch_identifiability import marker_model_from_sequences
from branch_path_identifiability import (
    PATH_CONFIGS,
    PathConfig,
    annotate_path_evidence,
    annotate_path_localization,
    evaluate_path_configuration,
    exact_context_count,
    exact_context_counts,
    global_alignment,
    path_edit_events,
    permute_candidate_phasing,
)
from pilot import ReadRecord


def reads_for(sequence: str, count: int, prefix: str, mate: int = 1):
    return [
        ReadRecord(
            name=f"{prefix}{index:03d}/{mate}",
            sequence=sequence,
            strain=-1,
            start=-1,
            midpoint=-1.0,
            mate=mate,
            overlaps_variant=False,
        )
        for index in range(count)
    ]


def toy_candidate(order: int = 0):
    dominant = "A" * 21 + "C" * 25 + "G" * 25 + "T" * 21
    alternate = list(dominant)
    alternate[28] = "G"
    alternate[58] = "A"
    alternate = "".join(alternate)
    dominant_markers = {
        min(dominant[i : i + 21], dominant[i : i + 21][::-1])
        for i in range(len(dominant) - 20)
    }
    # Use the production canonicalizer through annotation; these explicit
    # sets include only markers absent from the opposite path.
    from branch_path_identifiability import canonical_word

    alt_all = {
        canonical_word(alternate[i : i + 21])
        for i in range(len(alternate) - 20)
    }
    dom_all = {
        canonical_word(dominant[i : i + 21])
        for i in range(len(dominant) - 20)
    }
    return {
        "base_called": True,
        "chunk_id": order,
        "chunk_group": 0,
        "chunk_order": order * 3,
        "matched_truth": [f"truth_{order}"],
        "dominant_path": dominant,
        "alternate_path": alternate,
        "dominant_specific_markers": sorted(dom_all - alt_all),
        "alternate_specific_markers": sorted(alt_all - dom_all),
        "left_flank_marker": "C" + dominant[:20],
        "right_flank_marker": dominant[-20:] + "A",
        "evidence": {"score": 8.0, "path_length": len(dominant)},
    }


class BranchPathIdentifiabilityTests(unittest.TestCase):
    def test_factorial_has_sixteen_unaliased_combinations(self):
        self.assertEqual(len(PATH_CONFIGS), 16)
        self.assertEqual(len({config.name for config in PATH_CONFIGS}), 16)

    def test_global_alignment_and_events_are_deterministic(self):
        left, right = global_alignment("AACCGG", "AATCGG")
        self.assertEqual(len(left), len(right))
        events = path_edit_events("A" * 30, "A" * 10 + "C" + "A" * 19)
        self.assertEqual(len(events), 1)
        self.assertEqual(events[0]["alternate_start"], 10)

    def test_joint_fragment_phase_and_error_likelihood(self):
        candidate = toy_candidate()
        reads = []
        reads.extend(reads_for(candidate["alternate_path"], 5, "F", mate=1))
        reads.extend(reads_for(candidate["alternate_path"], 5, "G", mate=2))
        reads.extend(reads_for(candidate["dominant_path"], 20, "D", mate=1))
        annotate_path_evidence(candidate, reads, error_rate=0.002)
        evidence = candidate["path_evidence"]
        self.assertGreaterEqual(evidence["event_count"], 2)
        self.assertGreaterEqual(evidence["event_span_bp"], 20)
        self.assertEqual(evidence["joint_phased_fragments"], 10)
        self.assertGreater(evidence["log10_haplotype_vs_error"], 6)

    def test_external_complete_context_must_be_unique(self):
        candidate = toy_candidate()
        context = (
            candidate["left_flank_marker"][0]
            + candidate["dominant_path"]
            + candidate["right_flank_marker"][-1]
        )
        model = marker_model_from_sequences(
            ["G" * 100 + context + "C" * 100],
            kmer=21,
            source="external_pangenome",
        )
        annotate_path_localization(candidate, model, ("G" * 100 + context + "C" * 100,))
        self.assertTrue(candidate["path_localization"]["compatible"])
        annotate_path_localization(candidate, model, (context + "A" * 10 + context,))
        self.assertFalse(candidate["path_localization"]["compatible"])

    def test_bulk_context_counter_matches_scalar_counter(self):
        contexts = ["ACGTAC", "AAAA", "GTACGT"]
        sequences = ("TTACGTACGGAAAAACGTAC",)
        self.assertEqual(
            exact_context_counts(contexts, sequences),
            [exact_context_count(context, sequences) for context in contexts],
        )

    def test_sample_call_always_requires_coherent_abundance(self):
        candidates = []
        for order, abundance in enumerate((0.10, 0.11, 0.12)):
            row = toy_candidate(order)
            row["path_localization"] = {"compatible": True}
            row["path_evidence"] = {
                "event_count": 2,
                "event_span_bp": 30,
                "joint_phased_fragments": 5,
                "joint_mate_counts": {"1": 2, "2": 3},
                "joint_orientation_counts": {},
                "fragment_ratio_abundance": abundance,
                "left_alternate_fragments": 5,
                "right_alternate_fragments": 5,
                "side_fraction_difference": 0.01,
                "mass_residual": 0.1,
                "log10_haplotype_vs_error": 10.0,
            }
            candidates.append(row)
        result = evaluate_path_configuration(
            candidates, PathConfig(True, True, True, True), callable_mb=1.0
        )
        self.assertTrue(result["sample_call"])
        self.assertIsNotNone(result["abundance_cv"])
        candidates[2]["path_evidence"]["fragment_ratio_abundance"] = 0.30
        result = evaluate_path_configuration(
            candidates, PathConfig(True, True, True, True), callable_mb=1.0
        )
        self.assertFalse(result["sample_call"])

    def test_phase_permutation_preserves_marginals_and_breaks_diversity(self):
        candidate = toy_candidate()
        reads = reads_for(candidate["alternate_path"], 8, "F")
        reads += reads_for(candidate["dominant_path"], 16, "D")
        candidate["path_localization"] = {"compatible": True}
        annotate_path_evidence(candidate, reads, error_rate=0.002)
        before = {
            key: len(value)
            for key, value in candidate["path_evidence"]["event_fragment_ids"].items()
        }
        permuted = permute_candidate_phasing(candidate, seed=19)
        after = {
            key: len(value)
            for key, value in permuted["path_evidence"]["event_fragment_ids"].items()
        }
        self.assertEqual(before, after)
        self.assertEqual(permuted["path_evidence"]["joint_mate_counts"], {})


if __name__ == "__main__":
    unittest.main()
