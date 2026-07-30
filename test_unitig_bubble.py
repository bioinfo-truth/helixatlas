import unittest
from dataclasses import replace

import numpy as np

from pilot import ReadRecord, reverse_complement
from summarize_unitig_bubble import library_call, wilson_interval
from unitig_bubble_validation import (
    BubbleConfig,
    best_graph_bubble,
    build_debruijn_graph,
    coordinate_oracle_bubble,
    map_reads_to_reference,
)


def make_tiled_reads(major: str, minor: str | None = None):
    reads = []
    for strain, sequence, copies in (
        (0, major, 3),
        *(([(1, minor, 1)] if minor is not None else [])),
    ):
        for copy in range(copies):
            for index, start in enumerate(range(0, len(sequence) - 149, 10)):
                reads.append(
                    ReadRecord(
                        name=f"s{strain}c{copy}p{index}/1",
                        sequence=sequence[start : start + 150],
                        strain=strain,
                        start=start,
                        midpoint=start + 75,
                        mate=1,
                        overlaps_variant=False,
                    )
                )
    return reads


class UnitigBubbleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(101)
        cls.major = "".join(rng.choice(list("ACGT"), size=500))
        cls.minor = (
            cls.major[:220]
            + "".join(
                {"A": "C", "C": "G", "G": "T", "T": "A"}[base]
                for base in cls.major[220:250]
            )
            + cls.major[250:]
        )
        cls.config = BubbleConfig("test", 21, 2, 3)

    def test_debruijn_graph_contains_supported_rejoining_bubble(self):
        reads = make_tiled_reads(self.major, self.minor)
        evidence, diagnostics = best_graph_bubble(reads, self.config)
        self.assertGreater(diagnostics["candidate_bubbles"], 0)
        self.assertGreaterEqual(evidence.independent_fragments, 3)
        self.assertTrue(evidence.left_rejoin)
        self.assertTrue(evidence.right_rejoin)
        self.assertGreaterEqual(evidence.continuity, 0.8)
        self.assertIsNone(evidence.abstain_reason)

    def test_single_sequence_has_no_bubble(self):
        reads = make_tiled_reads(self.major)
        evidence, diagnostics = best_graph_bubble(reads, self.config)
        self.assertEqual(diagnostics["candidate_bubbles"], 0)
        self.assertEqual(evidence.abstain_reason, "no_rejoining_bubble")

    def test_reference_mapping_handles_reverse_complement(self):
        read = ReadRecord(
            name="pair0/2",
            sequence=reverse_complement(self.major[100:250]),
            strain=0,
            start=100,
            midpoint=175,
            mate=2,
            overlaps_variant=False,
        )
        mapped = map_reads_to_reference([read], self.major)
        self.assertEqual(len(mapped), 1)
        self.assertEqual(mapped[0][1], 100)
        self.assertEqual(mapped[0][2], self.major[100:250])

    def test_oracle_pileup_detects_local_second_path(self):
        reads = make_tiled_reads(self.major, self.minor)
        evidence = coordinate_oracle_bubble(
            reads,
            self.major,
            self.minor,
            self.config,
        )
        self.assertGreaterEqual(evidence.independent_fragments, 3)
        self.assertTrue(evidence.left_rejoin and evidence.right_rejoin)
        self.assertAlmostEqual(evidence.alternate_fraction, 0.25)

    def test_oracle_contains_self_unitig_evidence_channel(self):
        reads = make_tiled_reads(self.major, self.minor)
        self_evidence, _ = best_graph_bubble(reads, self.config)
        oracle = coordinate_oracle_bubble(
            reads,
            self.major,
            self.minor,
            self.config,
        )
        self.assertIsNone(oracle.abstain_reason)
        self.assertGreaterEqual(oracle.score, self_evidence.score)

    def test_graph_and_evidence_are_strain_label_blind(self):
        reads = make_tiled_reads(self.major, self.minor)
        relabeled = [replace(read, strain=9 - read.strain) for read in reads]
        original_graph = build_debruijn_graph(reads, self.config)
        relabeled_graph = build_debruijn_graph(relabeled, self.config)
        self.assertEqual(
            sorted(original_graph.graph.edges),
            sorted(relabeled_graph.graph.edges),
        )
        original, _ = best_graph_bubble(reads, self.config)
        changed, _ = best_graph_bubble(relabeled, self.config)
        self.assertEqual(original, changed)

    def test_wilson_interval_is_bounded_and_non_degenerate(self):
        lower, upper = wilson_interval(6, 6)
        self.assertGreater(lower, 0)
        self.assertLess(lower, 1)
        self.assertAlmostEqual(upper, 1)

    def test_library_call_requires_three_consistent_local_bubbles(self):
        rows = [
            {
                "call": True,
                "stratum": "low",
                "evidence": {"alternate_fraction": fraction},
            }
            for fraction in (0.20, 0.22, 0.24)
        ]
        record = library_call(rows)
        self.assertTrue(record["sample_call"])
        self.assertEqual(record["called_nonconserved_windows"], 3)

        rows[-1]["evidence"]["alternate_fraction"] = 0.90
        self.assertFalse(library_call(rows)["sample_call"])


if __name__ == "__main__":
    unittest.main()
