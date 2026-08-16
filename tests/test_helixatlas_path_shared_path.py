from __future__ import annotations

import random
import unittest

from helixatlas_path import (
    FragmentLikelihoodConfig,
    PairObservation,
    score_shared_path_chains,
)
from kmer_sphere_v21e_pair_geometry import _broken_links
from pilot import reverse_complement


class SharedPathChainTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        rng = random.Random(2026081701)
        cls.major = "".join(rng.choice("ACGT") for _ in range(620))
        first = cls.major[205:245].translate(str.maketrans("ACGT", "CGTA"))
        second = cls.major[380:420].translate(str.maketrans("ACGT", "GTAC"))
        cls.alternate = cls.major[:205] + first + cls.major[245:380] + second + cls.major[420:]
        decoy = cls.major[290:330].translate(str.maketrans("ACGT", "TACG"))
        cls.decoy = cls.major[:290] + decoy + cls.major[330:]

    @staticmethod
    def fragments(sequence: str, label: str, starts: list[int]) -> list[PairObservation]:
        return [
            PairObservation(
                f"{label}:{index}",
                sequence[start : start + 150],
                reverse_complement(sequence[start + 270 : start + 420]),
                "I" * 150,
                "I" * 150,
            )
            for index, start in enumerate(starts)
        ]

    def config(self) -> FragmentLikelihoodConfig:
        return FragmentLikelihoodConfig(
            expected_insert_mean=420,
            insert_sd=15,
            minimum_shared_fragment_support=2,
        )

    def test_shared_chain_prefers_supported_connected_path(self) -> None:
        pairs = self.fragments(self.major, "major", [0, 20, 40, 60])
        pairs += self.fragments(self.alternate, "alternate", [0, 25, 50, 75])
        result = score_shared_path_chains(
            pairs, [self.major, self.alternate, self.decoy], self.config()
        )
        self.assertEqual(result["status"], "ranked")
        self.assertEqual(result["sequence"], self.alternate)
        self.assertTrue(all(row["fragment_contributions"] == 8 for row in result["rows"]))
        winner = result["rows"][0]
        self.assertGreaterEqual(winner["supporting_fragments"], 2)
        self.assertGreaterEqual(winner["observed_specific_blocks"], 1)

    def test_broken_links_reduce_two_sided_chain_support(self) -> None:
        pairs = self.fragments(self.alternate, "alternate", [0, 25, 50, 75])
        correct = score_shared_path_chains(
            pairs, [self.major, self.alternate, self.decoy], self.config()
        )
        broken = score_shared_path_chains(
            _broken_links(pairs), [self.major, self.alternate, self.decoy], self.config()
        )
        correct_row = next(row for row in correct["rows"] if row["sequence"] == self.alternate)
        broken_row = next(row for row in broken["rows"] if row["sequence"] == self.alternate)
        self.assertGreater(correct_row["two_sided_fragments"], broken_row["two_sided_fragments"])
        self.assertGreater(correct_row["score"], broken_row["score"])

    def test_result_is_deterministic(self) -> None:
        pairs = self.fragments(self.alternate, "alternate", [0, 25, 50, 75])
        first = score_shared_path_chains(
            pairs, [self.major, self.alternate, self.decoy], self.config()
        )
        second = score_shared_path_chains(
            pairs, [self.major, self.alternate, self.decoy], self.config()
        )
        self.assertEqual(first, second)


if __name__ == "__main__":
    unittest.main()
