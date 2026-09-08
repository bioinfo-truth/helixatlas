from __future__ import annotations

import unittest

from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_path.strain_calibration import read_hits


class StrainCalibrationTests(unittest.TestCase):
    def test_read_hits_forward_strand(self):
        probe = "ACGT" * 5  # 20-mer
        probes = {probe}
        # forward read contains the probe literally
        self.assertTrue(read_hits("TT" + probe + "GG", probes))

    def test_read_hits_reverse_strand(self):
        probe = "ACGT" * 5
        probes = {probe}
        # a reverse-strand read matches only through its reverse complement
        rc = reverse_complement(probe)
        read = "AA" + rc + "CC"
        self.assertNotIn(probe, [read[i : i + 20] for i in range(len(read) - 19)])
        self.assertTrue(read_hits(read, probes))

    def test_read_hits_absent(self):
        self.assertFalse(read_hits("A" * 40, {"ACGT" * 5}))


if __name__ == "__main__":
    unittest.main()
