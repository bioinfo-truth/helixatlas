from __future__ import annotations

import gzip
import json
import random
import shutil
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import numpy as np

from helixatlas_sphere.codec import decode_sequence, encode_sequence, walk_segments
from helixatlas_sphere.errors import IntegrityError, ValidationError
from helixatlas_sphere.flow import build_flow, direct_oriented_codes, validate_flow
from helixatlas_sphere.store import decode_store, encode_fastq, sha256, validate_store


def record(header: str, sequence: str, quality: str | None = None, plus: str = "+") -> str:
    return f"{header}\n{sequence}\n{plus}\n{quality or 'I' * len(sequence)}\n"


def write_gzip(path: Path, text: str) -> None:
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed:
            compressed.write(text.encode("ascii"))


class SphereFlowTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def paired_fixture(self, *, gzip_input: bool = False) -> tuple[Path, Path, str, str]:
        r1_text = "".join(
            (
                record("@pairA/1 comment", "ACGTACGTNryacgt", "!" * 15, "+pairA"),
                record("@pairA/1 duplicate", "TTTTACGTACGT", "~" * 12),
                record("@instrument:1 1:N:0:TAG", "ACGTRYSWKMBDHVN"),
                record("@palindrome/1", "ACGTACGT"),
            )
        )
        r2_text = "".join(
            (
                record("@pairA/2 comment", "TGCATGCATGCATGC", "#" * 15, "+pairA"),
                record("@pairA/2 duplicate", "AAAATGCATGCA", "$" * 12),
                record("@instrument:1 2:N:0:TAG", "TGCATGCATGCATGC"),
                record("@palindrome/2", "TGCATGCA"),
            )
        )
        suffix = ".fastq.gz" if gzip_input else ".fastq"
        r1, r2 = self.root / f"R1{suffix}", self.root / f"R2{suffix}"
        if gzip_input:
            write_gzip(r1, r1_text)
            write_gzip(r2, r2_text)
        else:
            r1.write_text(r1_text)
            r2.write_text(r2_text)
        return r1, r2, r1_text, r2_text

    def test_sequence_codec_exact_and_rejects_non_iupac(self) -> None:
        for sequence in ("ACGT", "Nryacgt", "RYSWKMBDHVN", "A", "ACGTA"):
            self.assertEqual(decode_sequence(encode_sequence(sequence)), sequence)
        with self.assertRaises(ValidationError):
            encode_sequence("ACGT-")

    def test_oriented_walk_is_not_reverse_complement_canonicalized(self) -> None:
        self.assertEqual(walk_segments("AAACCC", 3), [[0, 6, 0, 21]])
        self.assertEqual(walk_segments("GGGTTT", 3), [[0, 6, 42, 63]])
        self.assertNotEqual(walk_segments("AAACCC", 3), walk_segments("GGGTTT", 3))
        self.assertEqual(walk_segments("AAAnaCCC", 3), [[0, 3, 0, 0], [5, 8, 21, 21]])

    def test_roundtrip_plain_and_gzip_preserves_all_fields(self) -> None:
        for compressed in (False, True):
            with self.subTest(compressed=compressed):
                r1, r2, expected1, expected2 = self.paired_fixture(gzip_input=compressed)
                store = self.root / f"store-{compressed}"
                manifest = encode_fastq(
                    r1,
                    r2,
                    store,
                    k=3,
                    library_orientation="FR",
                    insert_min=180,
                    insert_max=420,
                    insert_mean=300,
                )
                self.assertEqual(manifest["pair_count"], 4)
                self.assertEqual(manifest["pair_constraint"]["provenance"], "declared")
                self.assertTrue(validate_store(store)["valid"])
                out1 = self.root / f"decoded-{compressed}-1.fastq.gz"
                out2 = self.root / f"decoded-{compressed}-2.fastq.gz"
                decode_store(store, out1, out2)
                with gzip.open(out1, "rt") as handle:
                    self.assertEqual(handle.read(), expected1)
                with gzip.open(out2, "rt") as handle:
                    self.assertEqual(handle.read(), expected2)

    def test_deterministic_store_and_flow_are_batch_invariant(self) -> None:
        r1, r2, _, _ = self.paired_fixture()
        first, second = self.root / "store-a", self.root / "store-b"
        encode_fastq(r1, r2, first, k=3)
        encode_fastq(r1, r2, second, k=3)
        self.assertEqual(sha256(first / "observations.jsonl.gz"), sha256(second / "observations.jsonl.gz"))
        self.assertEqual(sha256(first / "manifest.json"), sha256(second / "manifest.json"))
        flow_a, flow_b = self.root / "flow-a", self.root / "flow-b"
        build_flow(first, flow_a, batch_pairs=1)
        build_flow(second, flow_b, batch_pairs=3)
        for name in ("node_ids.npy", "node_counts.npy", "edge_ids.npy", "edge_counts.npy", "pair_links.npy", "manifest.json"):
            self.assertEqual(sha256(flow_a / name), sha256(flow_b / name), name)

    def test_sparse_flow_matches_direct_oracle(self) -> None:
        r1, r2, text1, text2 = self.paired_fixture()
        store, flow = self.root / "store", self.root / "flow"
        encode_fastq(r1, r2, store, k=3)
        manifest = build_flow(store, flow, batch_pairs=2)
        self.assertTrue(validate_flow(flow, store)["valid"])
        sequences = []
        for text in (text1, text2):
            sequences.extend(text.splitlines()[offset] for offset in range(1, len(text.splitlines()), 4))
        node_oracle = Counter(code for seq in sequences for code in direct_oriented_codes(seq, 3))
        edge_oracle = Counter(code for seq in sequences for code in direct_oriented_codes(seq, 4))
        node_ids = np.load(flow / "node_ids.npy")
        node_counts = np.load(flow / "node_counts.npy")
        edge_ids = np.load(flow / "edge_ids.npy")
        edge_counts = np.load(flow / "edge_counts.npy")
        self.assertEqual(dict(zip(node_ids.tolist(), node_counts.tolist(), strict=True)), node_oracle)
        self.assertEqual(dict(zip(edge_ids.tolist(), edge_counts.tolist(), strict=True)), edge_oracle)
        self.assertEqual(manifest["counts"]["pair_links"], 4)

    def test_seeded_random_roundtrips(self) -> None:
        alphabet = "ACGTRYSWKMBDHVNacgt"
        for seed in (2026081401, 2026081402, 2026081403, 2026081404):
            rng = random.Random(seed)
            sequences = ["".join(rng.choice(alphabet) for _ in range(rng.randint(1, 200))) for _ in range(100)]
            self.assertEqual([decode_sequence(encode_sequence(seq)) for seq in sequences], sequences)

    def test_malformed_fastq_fails_closed(self) -> None:
        valid1 = record("@x/1", "ACGT")
        valid2 = record("@x/2", "TGCA")
        cases = {
            "truncated": ("@x/1\nACGT\n+\n", valid2),
            "length": (record("@x/1", "ACGT", "III"), valid2),
            "symbol": (record("@x/1", "AC-T"), valid2),
            "quality": (record("@x/1", "ACGT", "II I"), valid2),
            "id": (valid1, record("@y/2", "TGCA")),
            "mate": (record("@x/2", "ACGT"), valid2),
            "count": (valid1 + record("@z/1", "ACGT"), valid2),
        }
        for name, (left, right) in cases.items():
            with self.subTest(name=name):
                r1, r2, target = self.root / f"{name}-1.fq", self.root / f"{name}-2.fq", self.root / f"{name}-store"
                r1.write_text(left)
                r2.write_text(right)
                with self.assertRaises(ValidationError):
                    encode_fastq(r1, r2, target, k=3)
                self.assertFalse(target.exists())

    def test_corruption_and_existing_targets_fail_closed(self) -> None:
        r1, r2, _, _ = self.paired_fixture()
        store = self.root / "store"
        encode_fastq(r1, r2, store, k=3)
        with self.assertRaises(ValidationError):
            encode_fastq(r1, r2, store, k=3)
        corrupt = self.root / "corrupt"
        shutil.copytree(store, corrupt)
        payload = corrupt / "observations.jsonl.gz"
        data = bytearray(payload.read_bytes())
        data[len(data) // 2] ^= 1
        payload.write_bytes(data)
        with self.assertRaises(IntegrityError):
            validate_store(corrupt)
        flow = self.root / "flow"
        build_flow(store, flow, batch_pairs=2)
        counts = flow / "node_counts.npy"
        data = bytearray(counts.read_bytes())
        data[-1] ^= 1
        counts.write_bytes(data)
        with self.assertRaises(IntegrityError):
            validate_flow(flow, store)

    def test_validating_decode_is_deterministic_and_never_publishes_semantic_failure(self) -> None:
        r1, r2, _, _ = self.paired_fixture()
        store = self.root / "store"
        encode_fastq(r1, r2, store, k=3)
        first1, first2 = self.root / "first_R1.fastq.gz", self.root / "first_R2.fastq.gz"
        second1, second2 = self.root / "second_R1.fastq.gz", self.root / "second_R2.fastq.gz"
        decode_store(store, first1, first2)
        decode_store(store, second1, second2)
        self.assertEqual(sha256(first1), sha256(second1))
        self.assertEqual(sha256(first2), sha256(second2))

        corrupt = self.root / "semantic-corrupt"
        shutil.copytree(store, corrupt)
        manifest_path = corrupt / "manifest.json"
        manifest = json.loads(manifest_path.read_text())
        manifest["semantic_sha256"] = "0" * 64
        manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        failed1, failed2 = self.root / "failed_R1.fastq.gz", self.root / "failed_R2.fastq.gz"
        with self.assertRaises(IntegrityError):
            decode_store(corrupt, failed1, failed2)
        self.assertFalse(failed1.exists())
        self.assertFalse(failed2.exists())

    def test_prefix_selection_and_same_file_rejection(self) -> None:
        r1, r2, _, _ = self.paired_fixture()
        store = self.root / "prefix"
        self.assertEqual(encode_fastq(r1, r2, store, k=3, max_pairs=2)["pair_count"], 2)
        with self.assertRaises(ValidationError):
            encode_fastq(r1, r1, self.root / "same", k=3)


if __name__ == "__main__":
    unittest.main()
