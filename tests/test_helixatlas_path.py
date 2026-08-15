from __future__ import annotations

import tempfile
import unittest
import random
from pathlib import Path

from helixatlas_path import (
    CandidatePathSet,
    PairObservation,
    SolverConfig,
    generate_candidate_paths,
    observations_from_store,
    paired_path_constraints,
    reconstruct_secondary_path,
    score_secondary_candidates,
)
from helixatlas_sphere.store import encode_fastq
from pilot import reverse_complement


def tiled(sequence: str, prefix: str, copies: int) -> list[PairObservation]:
    output = []
    for copy in range(copies):
        for index, start in enumerate(range(0, len(sequence) - 149, 10)):
            read = sequence[start : start + 150]
            output.append(PairObservation(f"{prefix}:{copy}:{index}", read, reverse_complement(read)))
    return output


class LocalPathSolverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        rng = random.Random(20260815)
        cls.major = "".join(rng.choice("ACGT") for _ in range(600))
        replacement = cls.major[285:315].translate(str.maketrans("ACGT", "CGTA"))
        cls.minor = cls.major[:285] + replacement + cls.major[315:]
        cls.entrance = cls.major[260:280]
        cls.exit = cls.major[340:360]

    def test_exact_secondary_path_is_reconstructed(self) -> None:
        pairs = tiled(self.major, "major", 3) + tiled(self.minor, "minor", 1)
        result = reconstruct_secondary_path(pairs, self.entrance, self.exit, SolverConfig(beam_width=64))
        self.assertEqual(result["status"], "reconstructed")
        self.assertEqual(result["sequence"], self.minor[260:360])
        self.assertEqual(result["unsupported_edge_fraction"], 0.0)

    def test_single_path_abstains(self) -> None:
        result = reconstruct_secondary_path(tiled(self.major, "major", 3), self.entrance, self.exit, SolverConfig())
        self.assertEqual(result["status"], "non_identifiable")
        self.assertIsNone(result["sequence"])

    def test_candidate_generation_and_scoring_are_separate_and_equivalent(self) -> None:
        pairs = tiled(self.major, "major", 3) + tiled(self.minor, "minor", 1)
        config = SolverConfig(beam_width=64)
        candidates = generate_candidate_paths(pairs, self.entrance, self.exit, config)
        scored = score_secondary_candidates(candidates, config)
        wrapped = reconstruct_secondary_path(pairs, self.entrance, self.exit, config)
        self.assertGreaterEqual(len(candidates.candidates), 2)
        self.assertEqual(scored, wrapped)
        self.assertEqual(scored["hypotheses"]["major_only_or_error"], 0.0)
        self.assertIn("alternate", scored["hypotheses"])

    def test_repeat_aware_search_recovers_copy_number(self) -> None:
        motif = self.major[245:255]
        repeated = self.major[:275] + motif * 5 + self.major[325:]
        entrance = self.major[250:270]
        exit_node = self.major[330:350]
        pairs = tiled(self.major, "major", 10) + tiled(repeated, "minor", 3)
        simple = reconstruct_secondary_path(pairs, entrance, exit_node, SolverConfig(beam_width=128))
        repeat_aware = reconstruct_secondary_path(
            pairs,
            entrance,
            exit_node,
            SolverConfig(
                beam_width=128,
                maximum_node_visits=6,
                maximum_edge_visits=5,
                maximum_repeat_edges=60,
                repeat_copy_penalty_weight=3.0,
            ),
        )
        self.assertNotEqual(simple.get("sequence"), repeated[250:350])
        self.assertEqual(repeat_aware["status"], "reconstructed")
        self.assertEqual(repeat_aware["sequence"], repeated[250:350])
        self.assertEqual(repeat_aware["repeat_edges"], 20)

    def test_repeat_budget_bounds_a_self_loop(self) -> None:
        major = "C" * 250 + "G" * 20 + "A" * 50 + "T" * 20 + "C" * 260
        minor = "C" * 250 + "G" * 20 + "A" * 70 + "T" * 20 + "C" * 240
        pairs = tiled(major, "major", 4) + tiled(minor, "minor", 2)
        result = reconstruct_secondary_path(
            pairs,
            "G" * 20,
            "T" * 20,
            SolverConfig(
                beam_width=128,
                maximum_path_edges=120,
                maximum_node_visits=80,
                maximum_edge_visits=80,
                maximum_repeat_edges=60,
                repeat_copy_penalty_weight=3.0,
            ),
        )
        self.assertLessEqual(result["candidate_count"], 128)
        if result["status"] == "reconstructed":
            self.assertLessEqual(result["path_edges"], 120)
            self.assertLessEqual(result["repeat_edges"], 60)

    def test_orientation_and_labels_are_deterministic(self) -> None:
        pairs = tiled(self.major, "major", 3) + tiled(self.minor, "minor", 1)
        first = reconstruct_secondary_path(pairs, self.entrance, self.exit, SolverConfig(beam_width=64))
        renamed = [PairObservation(f"renamed:{i}", row.r1, row.r2) for i, row in enumerate(pairs)]
        second = reconstruct_secondary_path(renamed, self.entrance, self.exit, SolverConfig(beam_width=64))
        self.assertEqual(first["sequence"], second["sequence"])

    def test_v20r_store_integration_preserves_pairs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            r1, r2 = root / "R1.fastq", root / "R2.fastq"
            pairs = tiled(self.major, "major", 1)[:3]
            r1.write_text("".join(f"@{p.pair_id}/1\n{p.r1}\n+\n{'I'*150}\n" for p in pairs))
            r2.write_text("".join(f"@{p.pair_id}/2\n{p.r2}\n+\n{'I'*150}\n" for p in pairs))
            store = root / "store"
            encode_fastq(r1, r2, store, k=21)
            observed = observations_from_store(store)
            self.assertEqual([(p.pair_id, p.r1, p.r2) for p in observed], [(p.pair_id, p.r1, p.r2) for p in pairs])
            self.assertEqual([(p.q1, p.q2) for p in observed], [("I" * 150, "I" * 150) for _ in pairs])

    def test_quality_likelihood_rejects_one_low_quality_error_branch(self) -> None:
        mutant = self.major[:300] + ("A" if self.major[300] != "A" else "C") + self.major[301:]
        error_read = mutant[230:380]
        pairs = tiled(self.major, "major", 3)
        pairs.append(
            PairObservation(
                "single-error",
                error_read,
                reverse_complement(error_read),
                "#" * 150,
                "#" * 150,
            )
        )
        entrance, exit_node = self.major[260:280], self.major[340:360]
        raw = reconstruct_secondary_path(pairs, entrance, exit_node, SolverConfig(beam_width=128))
        filtered = reconstruct_secondary_path(
            pairs,
            entrance,
            exit_node,
            SolverConfig(
                beam_width=128,
                use_base_qualities=True,
                quality_score_weight=0.05,
                minimum_quality_log_odds=0.0,
            ),
        )
        self.assertEqual(raw["status"], "reconstructed")
        self.assertEqual(filtered["status"], "non_identifiable")
        self.assertEqual(filtered["reason"], "insufficient_quality_likelihood")

    def test_quality_likelihood_keeps_independent_high_quality_branch(self) -> None:
        pairs = tiled(self.major, "major", 3) + tiled(self.minor, "minor", 1)
        result = reconstruct_secondary_path(
            pairs,
            self.entrance,
            self.exit,
            SolverConfig(
                beam_width=128,
                use_base_qualities=True,
                quality_score_weight=0.05,
                minimum_quality_log_odds=0.0,
            ),
        )
        self.assertEqual(result["status"], "reconstructed")
        self.assertEqual(result["sequence"], self.minor[260:360])
        self.assertGreater(result["quality_log_odds"], 0.0)

    def test_pair_geometry_rejects_an_impossible_mate(self) -> None:
        correct = PairObservation(
            "alternate-fragment",
            self.minor[220:370],
            reverse_complement(self.minor[290:440]),
            "I" * 150,
            "I" * 150,
        )
        impossible = PairObservation(
            "alternate-fragment",
            self.minor[220:370],
            reverse_complement(self.major[70:220]),
            "I" * 150,
            "I" * 150,
        )
        config = SolverConfig(
            beam_width=128,
            use_pair_geometry=True,
            expected_insert_mean=220,
            insert_sd=5,
            pair_geometry_weight=0.2,
            minimum_compatible_pairs=1,
        )
        major = tiled(self.major, "major", 3)
        linked = reconstruct_secondary_path(major + [correct], self.entrance, self.exit, config)
        broken = reconstruct_secondary_path(major + [impossible], self.entrance, self.exit, config)
        self.assertEqual(linked["sequence"], self.minor[260:360])
        self.assertEqual(linked["pair_geometry"]["compatible_pairs"], 1)
        self.assertEqual(broken["status"], "non_identifiable")
        self.assertEqual(broken["reason"], "insufficient_compatible_pairs")

    def test_multiple_pairs_compress_length_distinct_candidates(self) -> None:
        truth = self.major[100:460]
        dominant = truth[:170] + truth[170:190].translate(str.maketrans("ACGT", "CGTA")) + truth[190:]
        decoy = truth[:170] + "ACGT" * 5 + truth[170:]

        def candidate(sequence: str) -> dict:
            nodes = tuple(sequence[index : index + 20] for index in range(len(sequence) - 19))
            return {
                "sequence": sequence,
                "path": nodes,
                "edges": list(zip(nodes[:-1], nodes[1:], strict=True)),
                "depth_score": 1.0,
                "repeat_edges": 0,
            }

        pairs = []
        for index in range(8):
            second = index + 180
            pairs.append(
                PairObservation(
                    f"fragment:{index}",
                    truth[index : index + 150],
                    reverse_complement(truth[second : second + 150]),
                )
            )
        candidate_set = CandidatePathSet(
            pairs=pairs,
            graph={},
            candidates=[candidate(dominant), candidate(truth), candidate(decoy)],
        )
        config = SolverConfig(
            use_pair_geometry=True,
            expected_insert_mean=330,
            insert_sd=5,
            maximum_pair_z=2,
            pair_geometry_weight=0.2,
        )
        one = paired_path_constraints(candidate_set, config, pairs[:1])
        joint = paired_path_constraints(candidate_set, config, pairs)
        self.assertEqual(joint["top_sequence"], truth)
        self.assertLess(joint["effective_candidate_count"], one["effective_candidate_count"])
        self.assertLess(joint["effective_candidate_count"], 1.01)

    def test_duplicate_pairs_do_not_create_independent_geometry(self) -> None:
        truth = self.major[100:460]
        dominant = truth[:170] + truth[170:190].translate(str.maketrans("ACGT", "CGTA")) + truth[190:]
        decoy = truth[:170] + "ACGT" * 5 + truth[170:]

        def candidate(sequence: str) -> dict:
            nodes = tuple(sequence[index : index + 20] for index in range(len(sequence) - 19))
            return {
                "sequence": sequence,
                "path": nodes,
                "edges": list(zip(nodes[:-1], nodes[1:], strict=True)),
                "depth_score": 1.0,
                "repeat_edges": 0,
            }

        observation = PairObservation(
            "fragment:0",
            truth[:150],
            reverse_complement(truth[180:330]),
        )
        duplicates = [PairObservation(f"duplicate:{index}", observation.r1, observation.r2) for index in range(8)]
        candidate_set = CandidatePathSet(
            pairs=duplicates,
            graph={},
            candidates=[candidate(dominant), candidate(truth), candidate(decoy)],
        )
        config = SolverConfig(
            use_pair_geometry=True,
            expected_insert_mean=330,
            insert_sd=5,
            maximum_pair_z=2,
            pair_geometry_weight=0.2,
        )
        one = paired_path_constraints(candidate_set, config, duplicates[:1])
        repeated = paired_path_constraints(candidate_set, config, duplicates)
        self.assertEqual(repeated["unique_pair_observations"], 1)
        self.assertAlmostEqual(repeated["effective_candidate_count"], one["effective_candidate_count"])
        self.assertEqual(repeated["rows"][0]["duplicate_pairs"], 7)


if __name__ == "__main__":
    unittest.main()
