from __future__ import annotations

import random
import unittest

from helixatlas_path import (
    PairObservation,
    ResidualPathConfig,
    SphereCorridorConfig,
    rank_sphere_path_frontier,
)
from pilot import reverse_complement


def fragments(sequence: str, prefix: str, copies: int) -> list[PairObservation]:
    rows = []
    for copy in range(copies):
        for index, start in enumerate(range(20, 101, 10)):
            first = sequence[start : start + 80]
            second = sequence[start + 80 : start + 160]
            rows.append(
                PairObservation(
                    f"{prefix}:{copy}:{index}", first, reverse_complement(second),
                    "I" * 80, "I" * 80,
                )
            )
    return rows


class SphereCorridorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        rng = random.Random(20260818)
        cls.major = "".join(rng.choice("ACGT") for _ in range(280))
        values = list(cls.major)
        values[110] = next(base for base in "ACGT" if base != values[110])
        values[170] = next(base for base in "TGCA" if base != values[170])
        cls.alternate = "".join(values)
        cls.pairs = fragments(cls.major, "major", 3) + fragments(cls.alternate, "alternate", 2)
        cls.entrance = cls.major[60:80]
        cls.exit = cls.major[200:220]
        cls.residual = ResidualPathConfig(path_edges=140, beam_width=128)
        cls.corridor = SphereCorridorConfig(
            expected_insert_mean=160, insert_sd=3, read_length=80,
            scoring_flank_bases=60, maximum_paths=16,
        )

    def test_multiple_pairs_compress_recombinant_path_frontier(self) -> None:
        result = rank_sphere_path_frontier(
            self.pairs, self.entrance, self.exit, self.residual, self.corridor
        )
        truth = self.alternate[60:220]
        row = next(row for row in result["rows"] if row["sequence"] == truth)
        self.assertGreaterEqual(result["path_count"], 3)
        self.assertEqual(row["paired_rank"], 1)
        self.assertGreater(row["pair_log_bayes_factor"], 0)
        self.assertGreater(result["effective_path_compression"], 0)
        self.assertLess(
            result["paired_distribution"]["effective_paths"],
            result["edge_distribution"]["effective_paths"],
        )
        self.assertEqual(result["reference_candidate_count"], 0)

    def test_pair_prefix_accumulates_direct_path_evidence(self) -> None:
        alternate = [pair for pair in self.pairs if pair.pair_id.startswith("alternate")]
        one = rank_sphere_path_frontier(
            self.pairs, self.entrance, self.exit, self.residual, self.corridor,
            scoring_pairs=alternate[:1],
        )
        many = rank_sphere_path_frontier(
            self.pairs, self.entrance, self.exit, self.residual, self.corridor,
            scoring_pairs=alternate,
        )
        truth = self.alternate[60:220]
        one_row = next(row for row in one["rows"] if row["sequence"] == truth)
        many_row = next(row for row in many["rows"] if row["sequence"] == truth)
        self.assertGreater(many_row["pair_log_bayes_factor"], one_row["pair_log_bayes_factor"])


if __name__ == "__main__":
    unittest.main()
