from __future__ import annotations

import unittest

from helixatlas_path.minimum_genome import attribut_by_flank_consistency, minimum_genome_attribution
from helixatlas_path.sphere_flow import SegmentInference


def _seg(m: int, m_hat: int, committed: bool) -> SegmentInference:
    return SegmentInference(0, 40, 60, m, float(m_hat), 0.1, m_hat, committed)


class MinimumGenomeTests(unittest.TestCase):
    def test_explained_segments_give_K1(self):
        segs = [_seg(2, 2, True), _seg(1, 1, True), _seg(3, 3, True)]
        self.assertEqual(minimum_genome_attribution(segs)["K"], 1)

    def test_committed_wrong_copy_number_gives_K2(self):
        segs = [_seg(2, 2, True), _seg(2, 3, True)]  # second commits to 3 != 2
        self.assertEqual(minimum_genome_attribution(segs)["K"], 2)

    def test_abstained_segment_is_not_a_residual(self):
        # an abstained (not committed) segment must not force a second genome
        segs = [_seg(2, 2, True), _seg(2, 3, False)]
        attr = minimum_genome_attribution(segs)
        self.assertEqual(attr["K"], 1)
        self.assertEqual(attr["coherent_residual_segments"], 0)
        self.assertEqual(attr["abstained_segments"], 1)

    def test_flank_consistency_attribution(self):
        self.assertEqual(attribut_by_flank_consistency(["AAA", "AAA"]), 1)
        self.assertEqual(attribut_by_flank_consistency(["AAA", "CCC"]), 2)


if __name__ == "__main__":
    unittest.main()
