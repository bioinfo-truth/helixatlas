from __future__ import annotations

import random
import unittest

from helixatlas_path import PairObservation, ResidualPathConfig, pursue_residual_path
from pilot import reverse_complement


def tiled(sequence: str, prefix: str, copies: int) -> list[PairObservation]:
    rows = []
    for copy in range(copies):
        for index, start in enumerate(range(0, len(sequence) - 79, 20)):
            read = sequence[start : start + 80]
            rows.append(
                PairObservation(
                    f"{prefix}:{copy}:{index}", read, reverse_complement(read), "I" * 80, "I" * 80
                )
            )
    return rows


class ResidualPathPursuitTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        rng = random.Random(20260817)
        cls.major = "".join(rng.choice("ACGT") for _ in range(240))
        changed = cls.major[112:128].translate(str.maketrans("ACGT", "CGTA"))
        cls.alternate = cls.major[:112] + changed + cls.major[128:]
        cls.entrance = cls.major[80:100]
        cls.exit = cls.major[140:160]
        cls.config = ResidualPathConfig(path_edges=60, beam_width=64)

    def test_repeated_residual_path_adds_h1_without_candidates(self) -> None:
        result = pursue_residual_path(
            tiled(self.major, "major", 4) + tiled(self.alternate, "alternate", 2),
            self.entrance,
            self.exit,
            self.config,
        )
        self.assertEqual(result["status"], "h1_added")
        self.assertEqual(result["major_path"], self.major[80:160])
        self.assertEqual(result["added_path"], self.alternate[80:160])
        self.assertEqual(result["reference_candidate_count"], 0)
        self.assertGreaterEqual(result["residual_fragments"], 2)
        self.assertGreater(result["net_gain"], 0)

    def test_major_only_is_explained_by_h0(self) -> None:
        result = pursue_residual_path(
            tiled(self.major, "major", 4), self.entrance, self.exit, self.config
        )
        self.assertEqual(result["status"], "h0_sufficient")
        self.assertIsNone(result["added_path"])

    def test_one_fragment_error_does_not_add_path(self) -> None:
        error = self.major[:118] + ("A" if self.major[118] != "A" else "C") + self.major[119:]
        result = pursue_residual_path(
            tiled(self.major, "major", 4) + tiled(error, "error", 1)[:1],
            self.entrance,
            self.exit,
            self.config,
        )
        self.assertEqual(result["status"], "h0_sufficient")

    def test_result_is_invariant_to_pair_labels(self) -> None:
        pairs = tiled(self.major, "major", 4) + tiled(self.alternate, "alternate", 2)
        first = pursue_residual_path(pairs, self.entrance, self.exit, self.config)
        renamed = [PairObservation(str(i), row.r1, row.r2, row.q1, row.q2) for i, row in enumerate(pairs)]
        second = pursue_residual_path(renamed, self.entrance, self.exit, self.config)
        self.assertEqual(first["major_path"], second["major_path"])
        self.assertEqual(first["added_path"], second["added_path"])
        self.assertAlmostEqual(first["net_gain"], second["net_gain"])


if __name__ == "__main__":
    unittest.main()
