"""ShardedReferenceSphere must reproduce single-sphere annotate() semantics."""
from __future__ import annotations

import random
import unittest

from helixatlas_path.reference_sphere import ReferenceSphere
from helixatlas_path.sharded_reference_sphere import ShardedReferenceSphere


def _rand_seq(n: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


class TestShardedReferenceSphere(unittest.TestCase):
    def test_matches_single_sphere(self):
        rng = random.Random(0)
        genomes = [(_rand_seq(2000, rng), f"g{i}") for i in range(6)]

        single = ReferenceSphere(20)
        for seq, name in genomes:
            single.add_genome(seq, name, 7)

        sharded = ShardedReferenceSphere(20)
        sharded.add_shard([(name, seq) for seq, name in genomes[:3]], 7)
        sharded.add_shard([(name, seq) for seq, name in genomes[3:]], 7)

        queries = [genomes[2][0][100:440], genomes[5][0][50:390], _rand_seq(340, rng)]
        for q in queries:
            enc = single.matched_encodings(q)
            s_match = len(enc)
            s_support = {}
            for e in enc:
                for g in single.owners(e):
                    s_support[g] = s_support.get(g, 0) + 1
            s_ov = [g for g, c in s_support.items() if c / s_match >= 0.95] if s_match else []
            s_ov.sort(key=lambda g: -s_support[g])

            m_match, m_support, m_ov = sharded.annotate(q, 0.95, 0)
            self.assertEqual(m_match, s_match)
            self.assertEqual(dict(m_support), {g: s_support[g] for g in sorted(s_support)})
            self.assertEqual(m_ov, s_ov)

    def test_cross_shard_shared_kmer_credits_both_owners(self):
        # Two genomes in different shards sharing one 20-mer: a query equal to
        # that k-mer must credit BOTH owners (overlap), not a singleton.
        shared = "ACGTTGCATGCTAGCTAGCT"  # 20 bp, non-palindromic
        g0 = ("G" * 100) + shared + ("C" * 100)
        g1 = ("T" * 100) + shared + ("A" * 100)
        sharded = ShardedReferenceSphere(20)
        sharded.add_shard([("g0", g0)], 1)
        sharded.add_shard([("g1", g1)], 1)

        matched, support, overlap = sharded.annotate(shared, 0.0, 0)
        self.assertEqual(matched, 1)
        self.assertEqual(dict(support), {0: 1, 1: 1})
        self.assertEqual(set(overlap), {0, 1})


if __name__ == "__main__":
    unittest.main()
