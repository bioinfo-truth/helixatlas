import unittest

import numpy as np

from branch_identifiability import (
    FACTORIAL_CONFIGS,
    IdentifiabilityConfig,
    annotate_copy_compatibility,
    configuration_by_name,
    evaluate_configuration,
    fit_shared_abundance,
    marker_model_from_sequences,
    discover_branch_candidates,
)
from test_unitig_bubble import make_tiled_reads
from unitig_bubble_validation import BubbleConfig, best_graph_bubble


def candidate(
    *,
    chunk_id: int,
    order: int,
    abundance: float,
    copy_compatible: bool = True,
) -> dict:
    return {
        "chunk_id": chunk_id,
        "chunk_group": 0,
        "chunk_order": order,
        "base_called": True,
        "matched_truth": [f"truth_{chunk_id}"],
        "copy_number": {"compatible": copy_compatible},
        "left_flank_marker": "A" * 21,
        "right_flank_marker": "C" * 21,
        "alternate_marker_count": 3,
        "alternate_fragments": 5,
        "alternate_mate_counts": {"1": 2, "2": 3},
        "alternate_orientation_counts": {"canonical": 2, "reverse": 3},
        "maximum_marker_fraction": 0.6,
        "fragment_ratio_abundance": abundance,
        "evidence": {
            "score": 5.0,
            "path_length": 40,
        },
    }


class BranchIdentifiabilityTests(unittest.TestCase):
    def test_factorial_has_all_sixteen_unique_configurations(self):
        self.assertEqual(len(FACTORIAL_CONFIGS), 16)
        self.assertEqual(len({row.name for row in FACTORIAL_CONFIGS}), 16)
        self.assertEqual(configuration_by_name("UFEC").enabled_modules, 4)
        self.assertEqual(configuration_by_name("baseline").enabled_modules, 0)

    def test_exact_sequence_model_detects_copy_number(self):
        unique = "ACGTGCACTGATCGTAGCTAA"
        sequence = unique + "TTTTT" + unique
        model = marker_model_from_sequences(
            [sequence],
            kmer=21,
            source="external_pangenome",
        )
        self.assertEqual(model.support(unique), 2)
        row = candidate(chunk_id=0, order=0, abundance=0.2)
        row["left_flank_marker"] = unique
        row["right_flank_marker"] = unique
        annotate_copy_compatibility(row, model)
        self.assertFalse(row["copy_number"]["compatible"])

    def test_deduplication_respects_neighbourhood_not_candidate_count(self):
        rows = [
            candidate(chunk_id=0, order=0, abundance=0.20),
            candidate(chunk_id=1, order=1, abundance=0.21),
            candidate(chunk_id=2, order=4, abundance=0.19),
        ]
        result = evaluate_configuration(
            rows,
            IdentifiabilityConfig(False, False, False, False),
            callable_mb=2.0,
        )
        self.assertEqual(result["deduplicated_loci"], 2)
        self.assertEqual(result["branch_signatures_per_callable_mb"], 1.0)

    def test_filtering_cannot_split_one_frozen_locus_into_more_loci(self):
        rows = [
            candidate(
                chunk_id=0,
                order=0,
                abundance=0.20,
                copy_compatible=True,
            ),
            candidate(
                chunk_id=1,
                order=2,
                abundance=0.20,
                copy_compatible=False,
            ),
            candidate(
                chunk_id=2,
                order=4,
                abundance=0.20,
                copy_compatible=True,
            ),
        ]
        baseline = evaluate_configuration(
            rows,
            IdentifiabilityConfig(False, False, False, False),
            callable_mb=1.0,
        )
        filtered = evaluate_configuration(
            rows,
            IdentifiabilityConfig(True, False, False, False),
            callable_mb=1.0,
        )
        self.assertEqual(baseline["deduplicated_loci"], 1)
        self.assertEqual(filtered["deduplicated_loci"], 1)

    def test_shared_abundance_uses_coherent_subset(self):
        rows = [
            candidate(chunk_id=index, order=index * 3, abundance=value)
            for index, value in enumerate((0.19, 0.20, 0.21, 0.44))
        ]
        result = fit_shared_abundance(rows)
        self.assertTrue(result["sample_call"])
        self.assertEqual(result["supporting_loci"], 3)
        self.assertAlmostEqual(result["shared_fraction"], 0.20)
        self.assertLessEqual(result["abundance_cv"], 0.35)

    def test_each_enabled_module_can_reject(self):
        row = candidate(
            chunk_id=0,
            order=0,
            abundance=0.01,
            copy_compatible=False,
        )
        row["alternate_mate_counts"] = {"1": 4}
        row["alternate_orientation_counts"] = {"canonical": 4}
        row["maximum_marker_fraction"] = 1.0
        result = evaluate_configuration(
            [row],
            IdentifiabilityConfig(True, True, True, True),
            callable_mb=1.0,
        )
        self.assertEqual(result["deduplicated_loci"], 0)
        self.assertEqual(
            set(result["rejection_counts"]),
            {"copy_compatibility", "two_flank_linkage", "error_consistency"},
        )
        self.assertTrue(result["sample_abstain"])

    def test_discovery_preserves_v3_single_best_candidate_boundary(self):
        rng = np.random.default_rng(91)
        major = "".join(rng.choice(list("ACGT"), size=500))
        minor = (
            major[:220]
            + "".join(
                {"A": "C", "C": "G", "G": "T", "T": "A"}[base]
                for base in major[220:250]
            )
            + major[250:]
        )
        config = BubbleConfig("test", 21, 2, 3)
        reads = make_tiled_reads(major, minor)
        expected, _ = best_graph_bubble(reads, config)
        records, diagnostics = discover_branch_candidates(
            reads, config, score_threshold=0.0
        )
        self.assertEqual(len(records), 1)
        self.assertGreaterEqual(diagnostics["candidate_bubbles"], 1)
        self.assertAlmostEqual(records[0]["evidence"]["score"], expected.score)


if __name__ == "__main__":
    unittest.main()
