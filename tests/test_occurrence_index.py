from __future__ import annotations

import unittest

from helixatlas_path.occurrence_index import (
    build_index,
    max_multiplicity,
    multiplicity,
    oriented_count,
    reverse_complement,
    segment_decomposition,
)


class OccurrenceIndexTests(unittest.TestCase):
    def test_reverse_complement(self) -> None:
        self.assertEqual(reverse_complement("ACGT"), "ACGT")
        self.assertEqual(reverse_complement("A"), "T")

    def test_build_index_counts_literal_occurrences(self) -> None:
        # "ACGTACGT" with k=3: ACG at 0,4; CGT at 1,5; GTA at 2 only.
        index = build_index(["ACGTACGT"], k=3)
        self.assertEqual(index["ACG"], 2)
        self.assertEqual(index["CGT"], 2)
        self.assertEqual(index["GTA"], 1)

    def test_multiplicity_and_segments(self) -> None:
        # "AAAACCCCAAAA", k=4: AAAA at 0,8 (mult 2); middle run mult 1.
        context = "AAAACCCCAAAA"
        index = build_index([context], k=4)
        mult = multiplicity(context, index, k=4)
        self.assertEqual(mult, [2, 1, 1, 1, 1, 1, 1, 1, 2])
        segments = segment_decomposition(context, index, k=4)
        self.assertEqual(segments, [(0, 0, 2), (1, 7, 1), (8, 8, 2)])

    def test_max_multiplicity_and_oriented_count(self) -> None:
        context = "AAAACCCCAAAA"
        index = build_index([context], k=4)
        self.assertEqual(max_multiplicity(context, index, k=4), 2)
        self.assertEqual(oriented_count("AAAA", index), index["AAAA"] + index["TTTT"])


if __name__ == "__main__":
    unittest.main()
