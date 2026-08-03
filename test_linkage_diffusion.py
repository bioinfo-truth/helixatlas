import unittest
from dataclasses import replace

import numpy as np

from linkage_diffusion_validation import (
    adaptive_knn_edges,
    build_linkage_graph,
    diffusion_coordinates,
    diffusion_system,
    minimizer_overlap_edges,
    read_minimizers,
)
from pilot import ReadRecord, reverse_complement


def make_read(name, sequence, strain=0, start=0, mate=1):
    return ReadRecord(
        name=name,
        sequence=sequence,
        strain=strain,
        start=start,
        midpoint=start + 75,
        mate=mate,
        overlaps_variant=False,
    )


class LinkageDiffusionTests(unittest.TestCase):
    def test_minimizers_are_reverse_complement_invariant(self):
        rng = np.random.default_rng(3)
        sequence = "".join(rng.choice(list("ACGT"), size=150))
        self.assertEqual(
            read_minimizers(sequence),
            read_minimizers(reverse_complement(sequence)),
        )

    def test_overlap_graph_prefers_overlapping_reads(self):
        rng = np.random.default_rng(5)
        template = "".join(rng.choice(list("ACGT"), size=260))
        unrelated = "".join(rng.choice(list("ACGT"), size=150))
        reads = [
            make_read("a/1", template[:150]),
            make_read("b/1", template[60:210]),
            make_read("c/1", unrelated),
        ]
        edges, _ = minimizer_overlap_edges(reads)
        self.assertIn((0, 1), edges)
        self.assertNotIn((0, 2), edges)

    def test_fragment_nodes_connect_mates(self):
        rng = np.random.default_rng(7)
        reads = [
            make_read("p0/1", "".join(rng.choice(list("ACGT"), size=150)), mate=1),
            make_read("p0/2", "".join(rng.choice(list("ACGT"), size=150)), mate=2),
            make_read("p1/1", "".join(rng.choice(list("ACGT"), size=150)), mate=1),
            make_read("p1/2", "".join(rng.choice(list("ACGT"), size=150)), mate=2),
        ]
        projected = rng.normal(size=(4, 16))
        graph = build_linkage_graph(projected, reads, "linkage")
        self.assertEqual(graph.fragment_nodes, 2)
        self.assertEqual(graph.adjacency.shape, (6, 6))
        self.assertGreater(graph.adjacency[0, 4], 0)
        self.assertGreater(graph.adjacency[1, 4], 0)

    def test_embedding_is_finite_deterministic_and_label_blind(self):
        rng = np.random.default_rng(11)
        template = "".join(rng.choice(list("ACGT"), size=500))
        reads = [
            make_read(
                f"p{index // 2}/{index % 2 + 1}",
                template[start : start + 150],
                strain=index % 2,
                start=start,
                mate=index % 2 + 1,
            )
            for index, start in enumerate(range(0, 320, 40))
        ]
        projected = rng.normal(size=(len(reads), 32))
        graph = build_linkage_graph(projected, reads, "linkage")
        system = diffusion_system(graph, reads, 6, 13)
        first = diffusion_coordinates(
            system,
            len(reads),
            4,
            2,
            projected,
            13,
        )

        relabeled = [replace(read, strain=1 - read.strain) for read in reads]
        relabeled_graph = build_linkage_graph(projected, relabeled, "linkage")
        relabeled_system = diffusion_system(
            relabeled_graph,
            relabeled,
            6,
            13,
        )
        second = diffusion_coordinates(
            relabeled_system,
            len(relabeled),
            4,
            2,
            projected,
            13,
        )
        self.assertTrue(np.all(np.isfinite(first)))
        np.testing.assert_allclose(
            np.abs(first),
            np.abs(second),
            atol=1e-6,
        )

    def test_adaptive_edges_are_symmetric_pairs(self):
        rng = np.random.default_rng(17)
        vectors = rng.normal(size=(20, 8))
        edges = adaptive_knn_edges(vectors, neighbors=5)
        self.assertTrue(edges)
        self.assertTrue(all(left < right for left, right in edges))
        self.assertTrue(all(0 < weight <= 1 for weight in edges.values()))

    def test_linkage_diffusion_pulls_mates_closer(self):
        rng = np.random.default_rng(19)
        reads = []
        for pair_index in range(8):
            reads.extend(
                [
                    make_read(
                        f"p{pair_index}/1",
                        "".join(rng.choice(list("ACGT"), size=150)),
                        mate=1,
                    ),
                    make_read(
                        f"p{pair_index}/2",
                        "".join(rng.choice(list("ACGT"), size=150)),
                        mate=2,
                    ),
                ]
            )
        projected = rng.normal(size=(len(reads), 32))
        projected /= np.linalg.norm(projected, axis=1, keepdims=True)
        graph = build_linkage_graph(projected, reads, "linkage")
        system = diffusion_system(graph, reads, 8, 23)
        embedded = diffusion_coordinates(
            system,
            len(reads),
            32,
            1,
            projected,
            23,
        )
        before = np.mean(
            [
                1.0 - np.dot(projected[index], projected[index + 1])
                for index in range(0, len(reads), 2)
            ]
        )
        after = np.mean(
            [
                1.0 - np.dot(embedded[index], embedded[index + 1])
                for index in range(0, len(reads), 2)
            ]
        )
        self.assertLess(after, before)


if __name__ == "__main__":
    unittest.main()
