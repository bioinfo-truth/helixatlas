from __future__ import annotations

import random
import unittest

from helixatlas_path import (
    PairObservation,
    PairedResidualConfig,
    ResidualPathConfig,
    pair_condition_residual_path,
)
from pilot import reverse_complement


def paired_tiles(sequence: str, prefix: str, copies: int) -> list[PairObservation]:
    rows = []
    read_length = 80
    insert = 200
    for copy in range(copies):
        for index, start in enumerate(range(0, len(sequence) - insert + 1, 10)):
            r1 = sequence[start : start + read_length]
            forward_r2 = sequence[start + insert - read_length : start + insert]
            rows.append(
                PairObservation(
                    f"{prefix}:{copy}:{index}",
                    r1,
                    reverse_complement(forward_r2),
                    "I" * read_length,
                    "I" * read_length,
                )
            )
    return rows


def broken_links(pairs: list[PairObservation]) -> list[PairObservation]:
    shift = 7
    return [
        PairObservation(
            row.pair_id,
            row.r1,
            pairs[(index + shift) % len(pairs)].r2,
            row.q1,
            pairs[(index + shift) % len(pairs)].q2,
        )
        for index, row in enumerate(pairs)
    ]


class PairConditionedResidualPathTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        rng = random.Random(20260818)
        cls.major = "".join(rng.choice("ACGT") for _ in range(400))
        replacement = cls.major[190:210].translate(str.maketrans("ACGT", "CGTA"))
        cls.alternate = cls.major[:190] + replacement + cls.major[210:]
        cls.entrance = cls.major[60:80]
        cls.exit = cls.major[320:340]
        cls.residual = ResidualPathConfig(path_edges=260, beam_width=64)
        cls.paired = PairedResidualConfig(
            expected_insert_mean=200,
            insert_sd=5,
            read_length=80,
            scoring_flank_bases=60,
        )

    def test_joint_pair_geometry_supports_the_same_edge_proposal(self) -> None:
        pairs = paired_tiles(self.major, "major", 4) + paired_tiles(
            self.alternate, "alternate", 2
        )
        correct = pair_condition_residual_path(
            pairs, self.entrance, self.exit, self.residual, self.paired
        )
        broken = pair_condition_residual_path(
            broken_links(pairs), self.entrance, self.exit, self.residual, self.paired
        )
        self.assertEqual(correct["major_path"], broken["major_path"])
        self.assertEqual(correct["added_path"], broken["added_path"])
        self.assertEqual(correct["added_path"], self.alternate[60:340])
        self.assertEqual(correct["net_gain"], broken["net_gain"])
        self.assertGreater(correct["pair_linkage_log_gain"], broken["pair_linkage_log_gain"])
        self.assertGreater(
            correct["pair_compatible_specific_fragments"],
            broken["pair_compatible_specific_fragments"],
        )
        self.assertEqual(correct["status"], "h1_added")

    def test_major_only_remains_h0(self) -> None:
        result = pair_condition_residual_path(
            paired_tiles(self.major, "major", 4),
            self.entrance,
            self.exit,
            self.residual,
            self.paired,
        )
        self.assertNotEqual(result["status"], "h1_added")
        self.assertIsNone(result["added_path"])


if __name__ == "__main__":
    unittest.main()
