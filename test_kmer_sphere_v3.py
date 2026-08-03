import unittest
import numpy as np

from kmer_sphere_v3_validation import (
    CALL_CONFIG,
    CALL_THRESHOLD,
    Chunk,
    FragmentOrigin,
    FrontendIndex,
    assign_pair,
    build_external_index,
    build_training_unitig_index,
    compact_library_row,
    iter_whole_genome_pairs,
    normalize_call_loci,
    ordered_minimizers,
)
from pilot import ReadRecord, reverse_complement
from whole_genome_benchmark import Assembly, PanelEntry


def toy_assembly(sequence: str, isolate: str = "toy") -> Assembly:
    entry = PanelEntry(
        accession="TEST",
        isolate=isolate,
        role="target",
        assembly_level="Complete Genome",
        assembly_name="toy",
        expected_length=len(sequence),
        expected_sha256="",
        path=None,  # type: ignore[arg-type]
    )
    return Assembly(
        entry=entry,
        contig_ids=("toy_contig",),
        contigs=(sequence,),
        sha256="test",
    )


def random_dna(length: int, seed: int = 1) -> str:
    rng = np.random.default_rng(seed)
    return "".join(rng.choice(list("ACGT"), size=length))


def make_pair(left: str, right: str) -> tuple[ReadRecord, ReadRecord]:
    common = dict(
        strain=-1,
        start=-1,
        midpoint=-1.0,
        overlaps_variant=False,
    )
    return (
        ReadRecord(name="pair/1", sequence=left, mate=1, **common),
        ReadRecord(name="pair/2", sequence=right, mate=2, **common),
    )


class KmerSphereV3Tests(unittest.TestCase):
    def test_ordered_minimizer_set_is_reverse_complement_invariant(self):
        sequence = random_dna(300)
        forward = {value for value, _ in ordered_minimizers(sequence)}
        reverse = {
            value
            for value, _ in ordered_minimizers(reverse_complement(sequence))
        }
        self.assertEqual(forward, reverse)

    def test_external_index_assigns_pair_to_local_overlapping_chunks(self):
        sequence = random_dna(5_000, seed=3)
        assembly = toy_assembly(sequence)
        index = build_external_index(assembly)
        pair = make_pair(
            sequence[1_200:1_350],
            reverse_complement(sequence[1_400:1_550]),
        )
        assignment = assign_pair(pair, index)
        self.assertIsNone(assignment.reason)
        self.assertTrue(assignment.chunks)
        for chunk_id in assignment.chunks:
            chunk = index.chunks[chunk_id]
            self.assertLess(chunk.start, 1_550)
            self.assertGreater(chunk.end, 1_200)

    def test_whole_genome_generator_hides_origin_from_read_records(self):
        sequence = random_dna(3_000, seed=5)
        assembly = toy_assembly(sequence)
        rows = list(
            iter_whole_genome_pairs(
                assembly,
                strain=1,
                coverage=1,
                error_rate=0.0,
                rng=np.random.default_rng(9),
                prefix="heldout",
            )
        )
        self.assertEqual(len(rows), round(len(sequence) / 300))
        reads, origin = rows[0]
        self.assertIsInstance(origin, FragmentOrigin)
        self.assertEqual(origin.strain, 1)
        self.assertTrue(
            all(read.strain == -1 and read.start == -1 for read in reads)
        )
        self.assertEqual(
            reads[0].name.rsplit("/", 1)[0],
            reads[1].name.rsplit("/", 1)[0],
        )

    def test_training_index_reassigns_an_unseen_pair(self):
        sequence = random_dna(6_000, seed=11)
        assembly = toy_assembly(sequence)
        index = build_training_unitig_index(assembly, coverage=8, seed=17)
        self.assertGreater(index.diagnostics["retained_transitions"], 0)
        self.assertGreater(index.diagnostics["unitigs"], 0)
        self.assertTrue(index.chunks)
        pair = make_pair(
            sequence[2_000:2_150],
            reverse_complement(sequence[2_220:2_370]),
        )
        assignment = assign_pair(pair, index)
        self.assertIsNone(assignment.reason)
        self.assertTrue(assignment.chunks)

    def test_mates_can_bridge_at_most_one_missing_chunk(self):
        left = random_dna(150, seed=31)
        right = random_dna(150, seed=37)
        pair = make_pair(left, right)
        left_values = {value for value, _ in ordered_minimizers(left)}
        right_values = {value for value, _ in ordered_minimizers(right)}
        chunks = {
            order: Chunk(
                chunk_id=order,
                source="test",
                contig=None,
                start=None,
                end=None,
                group=0,
                order=order,
                minimizers=(),
            )
            for order in range(3)
        }
        inverted = {
            value: (0,) for value in left_values - right_values
        } | {
            value: (2,) for value in right_values - left_values
        }
        index = FrontendIndex(
            name="test",
            chunks=chunks,
            inverted=inverted,
            chunk_by_group_order={(0, order): order for order in range(3)},
            diagnostics={},
        )
        assignment = assign_pair(pair, index)
        self.assertIsNone(assignment.reason)
        self.assertTrue(assignment.bounded_gap_bridge)
        self.assertEqual(assignment.chunks, (0, 1, 2))

    def test_overlapping_called_chunks_are_deduplicated_within_2kb(self):
        chunks = {
            order: Chunk(
                chunk_id=order,
                source="test",
                contig=0,
                start=order * 1_000,
                end=order * 1_000 + 2_000,
                group=0,
                order=order,
                minimizers=(),
            )
            for order in (0, 1, 2, 7)
        }
        index = FrontendIndex(
            name="test",
            chunks=chunks,
            inverted={},
            chunk_by_group_order={(0, order): order for order in chunks},
            diagnostics={},
        )
        row = {
            "minor_coverage": 0,
            "callable_mb": 4.0,
            "candidate_calls": [
                {"chunk_id": order, "called": True} for order in chunks
            ],
        }
        normalize_call_loci(row, index)
        self.assertEqual(row["raw_called_chunks"], 4)
        self.assertEqual(row["deduplicated_called_loci"], 2)
        self.assertEqual(row["false_calls"], 2)
        self.assertEqual(row["false_bubbles_per_mb"], 0.5)

    def test_compact_result_keeps_locus_calls_but_drops_full_graphs(self):
        row = {
            "library_id": "test",
            "loci": [{"window_id": "w0", "frontend_called": True}],
            "candidate_calls": [
                {
                    "chunk_id": 3,
                    "reads": 40,
                    "called": True,
                    "matched_truth": ["w0"],
                    "evidence": {
                        "score": 4.0,
                        "independent_fragments": 4,
                        "alternate_fraction": 0.2,
                        "support_cv": 0.1,
                        "path_length": 30,
                    },
                }
            ],
        }
        compact = compact_library_row(row)
        self.assertNotIn("candidate_calls", compact)
        self.assertEqual(compact["loci"], row["loci"])
        self.assertEqual(compact["called_candidate_examples"][0]["chunk_id"], 3)

    def test_frozen_caller_configuration_is_v2_selection(self):
        self.assertEqual(CALL_CONFIG.name, "k21_c2_f4")
        self.assertEqual(
            (
                CALL_CONFIG.kmer,
                CALL_CONFIG.min_count,
                CALL_CONFIG.min_fragments,
            ),
            (21, 2, 4),
        )
        self.assertEqual(CALL_THRESHOLD, 2.05)


if __name__ == "__main__":
    unittest.main()
