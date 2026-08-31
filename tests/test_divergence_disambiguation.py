from __future__ import annotations

import unittest

from helixatlas_path.divergence_disambiguation import (
    classify_read,
    is_placement_ambiguous,
)


class DivergenceDisambiguationTests(unittest.TestCase):
    def _index(self, major: str, k: int) -> dict:
        from collections import Counter

        counts: Counter = Counter()
        for i in range(len(major) - k + 1):
            counts[major[i : i + k]] += 1
        return counts

    def test_case1_unique_variant(self) -> None:
        k = 4
        major = "AAAACCCCAAAA"
        index = self._index(major, k)
        # read = major with one mutation in the unique CCCC region
        read = "AAAACTCCAAAA"
        expected = major[0:12]
        positions = list(range(len(read) - k + 1))
        windows = classify_read(read, expected, positions, major, index, k)
        self.assertEqual(len(windows), 1)
        self.assertEqual(windows[0].case, 1)
        self.assertEqual(windows[0].label(), "unique_coordinate_variant")

    def test_case3_multi_coordinate_variant(self) -> None:
        k = 4
        major = "AAAACCCCAAAA"
        index = self._index(major, k)
        # mutate inside the duplicated AAAA region (mult 2)
        read = "AAATCCCCAAAA"
        expected = major[0:12]
        positions = list(range(len(read) - k + 1))
        windows = classify_read(read, expected, positions, major, index, k)
        self.assertEqual(len(windows), 1)
        self.assertEqual(windows[0].case, 3)
        self.assertEqual(windows[0].label(), "multi_coordinate_variant")

    def test_no_divergence_and_placement_ambiguity(self) -> None:
        k = 4
        major = "AAAACCCCAAAA"
        index = self._index(major, k)
        read = major[0:12]  # exact match, no divergence
        positions = list(range(len(read) - k + 1))
        self.assertEqual(classify_read(read, major[0:12], positions, major, index, k), [])
        # the read overlaps duplicated k-mers -> placement ambiguous
        self.assertTrue(is_placement_ambiguous(read, positions, major, index, k))


if __name__ == "__main__":
    unittest.main()
