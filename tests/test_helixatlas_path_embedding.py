from __future__ import annotations

import random
import unittest

import numpy as np

from helixatlas_path import (
    PairObservation,
    build_fragment_pathlet_embedding,
    build_sphere_pathlet_graph,
    candidate_fragment_similarity,
    candidate_pathlet_diagnostics,
    factor_candidate_similarity,
    factor_path_continuity,
    factorize_fragment_pathlets,
    factorize_sphere_paths,
    project_sphere_branch_neighborhood,
)
from pilot import reverse_complement


class FragmentPathletEmbeddingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        rng = random.Random(2026081605)
        cls.major = "".join(rng.choice("ACGT") for _ in range(420))
        replacement = cls.major[185:235].translate(str.maketrans("ACGT", "CGTA"))
        cls.alternate = cls.major[:185] + replacement + cls.major[235:]

    @staticmethod
    def fragments(sequence: str, label: str, starts: list[int]) -> list[PairObservation]:
        return [
            PairObservation(
                f"{label}:{index}",
                sequence[start : start + 150],
                reverse_complement(sequence[start + 180 : start + 330]),
            )
            for index, start in enumerate(starts)
        ]

    def test_singleton_error_pathlets_do_not_become_replicated_votes(self) -> None:
        pairs = self.fragments(self.major, "major", [0, 10, 20, 30])
        error_position = 150
        error = (
            self.major[:error_position]
            + ("A" if self.major[error_position] != "A" else "C")
            + self.major[error_position + 1 :]
        )
        pairs += self.fragments(error, "error", [60])
        embedding = build_fragment_pathlet_embedding(pairs, pathlet_bases=41, minimum_fragment_support=2)
        major = candidate_pathlet_diagnostics(self.major, embedding)
        erroneous = candidate_pathlet_diagnostics(error, embedding)
        self.assertGreater(major["replicated_pathlet_fraction"], erroneous["replicated_pathlet_fraction"])
        corrupted = {
            error[start : start + 41]
            for start in range(error_position - 40, error_position + 1)
        }
        self.assertTrue(all(embedding.document_frequency[token] == 1 for token in corrupted))
        self.assertTrue(corrupted.isdisjoint(embedding.vocabulary))

    def test_both_mates_share_one_fragment_embedding_row(self) -> None:
        pair = self.fragments(self.major, "major", [0])[0]
        embedding = build_fragment_pathlet_embedding(
            [pair], pathlet_bases=41, minimum_fragment_support=1, deduplicate_observations=False
        )
        r1_token = pair.r1[:41]
        r2_token = reverse_complement(pair.r2)[:41]
        self.assertIn(r1_token, embedding.vocabulary)
        self.assertIn(r2_token, embedding.vocabulary)
        row = embedding.matrix.getrow(0)
        self.assertGreater(row[0, embedding.vocabulary.index(r1_token)], 0)
        self.assertGreater(row[0, embedding.vocabulary.index(r2_token)], 0)

    def test_fragment_votes_prefer_their_source_path(self) -> None:
        major = self.fragments(self.major, "major", [0, 10, 20, 30])
        alternate = self.fragments(self.alternate, "alternate", [0, 10, 20, 30])
        embedding = build_fragment_pathlet_embedding(
            major + alternate,
            pathlet_bases=41,
            minimum_fragment_support=2,
            maximum_fragment_fraction=0.8,
        )
        major_votes = candidate_fragment_similarity(self.major, embedding)
        alternate_votes = candidate_fragment_similarity(self.alternate, embedding)
        self.assertGreater(np.mean(major_votes[:4]), np.mean(alternate_votes[:4]))
        self.assertGreater(np.mean(alternate_votes[4:]), np.mean(major_votes[4:]))

    def test_factors_are_deterministic_and_decode_to_source_paths(self) -> None:
        major = self.fragments(self.major, "major", [0, 10, 20, 30, 40])
        alternate = self.fragments(self.alternate, "alternate", [0, 10, 20, 30, 40])
        embedding = build_fragment_pathlet_embedding(
            major + alternate,
            pathlet_bases=41,
            minimum_fragment_support=2,
            maximum_fragment_fraction=0.5,
        )
        first = factorize_fragment_pathlets(embedding, components=2)
        second = factorize_fragment_pathlets(embedding, components=2)
        np.testing.assert_allclose(first.fragment_membership, second.fragment_membership)
        major_similarity = factor_candidate_similarity(self.major, embedding, first)
        alternate_similarity = factor_candidate_similarity(self.alternate, embedding, first)
        self.assertNotEqual(int(np.argmax(major_similarity)), int(np.argmax(alternate_similarity)))

    def test_sphere_pathlet_graph_contains_only_observed_forward_shifts(self) -> None:
        pair = PairObservation("walk:0", "AACCGGTT", reverse_complement("AACCGGTT"))
        embedding = build_fragment_pathlet_embedding(
            [pair],
            pathlet_bases=5,
            minimum_fragment_support=1,
            deduplicate_observations=False,
        )
        graph = build_sphere_pathlet_graph(embedding)
        index = {token: column for column, token in enumerate(embedding.vocabulary)}
        self.assertEqual(graph.adjacency[index["AACCG"], index["ACCGG"]], 1.0)
        self.assertEqual(graph.adjacency[index["ACCGG"], index["AACCG"]], 0.0)
        self.assertGreaterEqual(graph.edges, 3)
        self.assertEqual(graph.weakly_connected_components, 1)

    def test_sphere_path_factorization_is_deterministic_and_contiguous(self) -> None:
        major = self.fragments(self.major, "major", [0, 10, 20, 30, 40])
        alternate = self.fragments(self.alternate, "alternate", [0, 10, 20, 30, 40])
        embedding = build_fragment_pathlet_embedding(
            major + alternate,
            pathlet_bases=41,
            minimum_fragment_support=2,
            maximum_fragment_fraction=0.8,
        )
        graph = build_sphere_pathlet_graph(embedding)
        first = factorize_sphere_paths(
            embedding, graph, components=2, graph_weight=0.1, maximum_iterations=100
        )
        second = factorize_sphere_paths(
            embedding, graph, components=2, graph_weight=0.1, maximum_iterations=100
        )
        np.testing.assert_allclose(first.fragment_membership, second.fragment_membership)
        np.testing.assert_allclose(first.pathlet_weight, second.pathlet_weight)
        continuity = factor_path_continuity(first, graph, top_fraction=0.2)
        self.assertEqual(len(continuity), 2)
        self.assertTrue(all(row["directed_shift_edges"] > 0 for row in continuity))
        self.assertTrue(all(0 < row["largest_component_fraction"] <= 1 for row in continuity))

    def test_candidate_free_branch_projection_recovers_source_paths(self) -> None:
        major = self.fragments(self.major, "major", [0, 10, 20, 30, 40])
        alternate = self.fragments(self.alternate, "alternate", [0, 10, 20, 30, 40])
        embedding = build_fragment_pathlet_embedding(
            major + alternate,
            pathlet_bases=41,
            minimum_fragment_support=2,
            maximum_fragment_fraction=1.0,
        )
        projection = project_sphere_branch_neighborhood(embedding, radius=10)
        self.assertGreater(len(projection.original_branch_columns), 0)
        self.assertGreater(projection.graph.edges, 0)
        factors = factorize_sphere_paths(
            projection.embedding,
            projection.graph,
            components=2,
            graph_weight=0.1,
            maximum_iterations=100,
        )
        assignments = np.argmax(factors.fragment_membership, axis=1)
        direct = 0.5 * (np.mean(assignments[:5] == 0) + np.mean(assignments[5:] == 1))
        swapped = 0.5 * (np.mean(assignments[:5] == 1) + np.mean(assignments[5:] == 0))
        self.assertEqual(max(direct, swapped), 1.0)
        major_similarity = factor_candidate_similarity(self.major, projection.embedding, factors)
        alternate_similarity = factor_candidate_similarity(self.alternate, projection.embedding, factors)
        self.assertNotEqual(int(np.argmax(major_similarity)), int(np.argmax(alternate_similarity)))

    def test_branch_projection_is_empty_for_one_unbranched_walk(self) -> None:
        pairs = self.fragments(self.major, "major", [0, 10, 20, 30, 40])
        embedding = build_fragment_pathlet_embedding(
            pairs,
            pathlet_bases=41,
            minimum_fragment_support=2,
            maximum_fragment_fraction=1.0,
        )
        projection = project_sphere_branch_neighborhood(embedding, radius=10)
        self.assertEqual(projection.embedding.matrix.shape[1], 0)
        self.assertEqual(projection.graph.edges, 0)


if __name__ == "__main__":
    unittest.main()
