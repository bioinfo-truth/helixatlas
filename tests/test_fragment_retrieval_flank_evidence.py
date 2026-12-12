from itertools import product
from random import Random
from unittest import TestCase

from scripts.fragment_retrieval_flank_evidence import K, read_word_range


class FlankCoordinates(TestCase):
    def test_signed_offset_against_every_literal_word(self):
        rng = Random(8125)
        raw = ''.join(rng.choices('ACGT',k=150))
        changed = raw[:65]+'T'+raw[66:100]+'A'+raw[101:]
        for a,b in product([raw, changed, 'A'*150, raw[23:]+raw[:23]],repeat=2):
            for shift in (-190,-112,-93,-23,0,23,93,112,190):
                poses = [i for i in range(len(a)-K+1) if 0<=i-shift<=len(b)-K and a[i:i+K]==b[i-shift:i-shift+K]]
                self.assertEqual(read_word_range(a,b,shift),
                                 (poses[0],poses[-1]) if poses else (None,None))
