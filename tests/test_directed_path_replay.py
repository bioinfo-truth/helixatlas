"""Public synthetic fixtures scored by direct literal slicing of the FASTQ input."""

import json
import subprocess
import sys
import tempfile
import unittest
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests" / "fixtures" / "directed_replay"
DNA = set("ACGT")
COMPLEMENT = str.maketrans("ACGTRYNacgtryn", "TGCAYRNtgcayrn")
DIGITS = str.maketrans("ACGT", "0123")


def _fixture(name):
    return [FIXTURES / f"{name}_R{mate}.fastq" for mate in (1, 2)]


def _run(paths, k, queries=(), reverse_mates="2"):
    command = [sys.executable, "-m", "helixatlas_sphere.replay", "--r1", str(paths[0]),
               "--r2", str(paths[1]), "--k", str(k), "--reverse-mates", reverse_mates]
    for query in queries:
        command.extend(("--segment", query))
    return subprocess.run(command, cwd=ROOT, capture_output=True, text=True)


def _records(path):
    lines = path.read_text(encoding="ascii").splitlines()
    return [(lines[i], lines[i + 1], lines[i + 3]) for i in range(0, len(lines), 4)]


def _code(word):
    return int(word.translate(DIGITS), 4)


def _offset_in_raw(seq, offset, width, reverse):
    return len(seq) - (offset + width) if reverse else offset


class DirectedPathReplayTests(unittest.TestCase):
    def _output(self, paths, k, queries=(), reverse_mates="2"):
        completed = _run(paths, k, queries, reverse_mates)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        return json.loads(completed.stdout)

    def _assert_views(self, name, document, k, queries=(), reverse_mates="2"):
        self.assertEqual(document["k"], k)
        self.assertEqual(document["reverse_mates"], list(map(int, reverse_mates)))
        self.assertEqual(set(document["views"]), {"raw", "comparison"})
        reads = [record for pair in zip(*map(_records, _fixture(name)), strict=True) for record in pair]
        self.assertEqual(document["fragments"], [
            {"fragment_id": header[1:].split("/")[0], "input_ordinals": [index]}
            for index, (header, _, _) in enumerate(reads[::2])
        ])
        for view_name, view in document["views"].items():
            with self.subTest(view=view_name):
                self._assert_view(view, reads, k, queries, reverse_mates if view_name == "comparison" else "")

    def _assert_view(self, view, records, k, queries, reverse_mates):
        truth = defaultdict(list)
        projected_reads = []
        for read_index, (header, raw_sequence, raw_quality) in enumerate(records):
            read_id = header[1:].split()[0]
            fragment, mate_text = read_id.split("/")
            reverse = mate_text in reverse_mates
            sequence = raw_sequence.translate(COMPLEMENT)[::-1] if reverse else raw_sequence
            quality = raw_quality[::-1] if reverse else raw_quality
            projected_reads.append((fragment, int(mate_text), read_id, header, sequence, quality, reverse))
            # Enumerate every substring independently of any index, edge or shared prefix.
            for start in range(len(sequence)):
                for end in range(start + k, len(sequence) + 1):
                    literal = sequence[start:end]
                    if set(literal) <= DNA:
                        original = _offset_in_raw(sequence, start, end - start, reverse)
                        truth[literal].append({
                            "read_index": read_index, "fragment_id": fragment, "mate": int(mate_text),
                            "read_id": read_id, "interval": [start, end],
                            "original_interval": [original, original + end - start],
                        })

        segments = view["segments"]
        emitted = {literal for literal, locations in truth.items() if len(literal) <= k + 1 or len(locations) >= 2}
        self.assertEqual(set(segments), emitted | set(queries))
        starts = defaultdict(list)
        for literal, actual in sorted(segments.items()):
            placements = truth[literal]
            self.assertEqual(actual["placements"], placements, literal)
            fragments = sorted({p["fragment_id"] for p in placements})
            self.assertEqual(actual["fragment_ids"], fragments, literal)
            self.assertEqual(actual["visit_count"], len(placements), literal)
            self.assertEqual(actual["read_count"], len({p["read_index"] for p in placements}), literal)
            self.assertEqual(actual["fragment_count"], len(fragments), literal)
            if len(literal) == k:
                self.assertEqual(actual["state"], _code(literal))
                self.assertEqual(actual["legal_successors"], [
                    {"target": _code((literal + base)[1:]), "segment": literal + base,
                     "observed_visits": len(truth[literal + base])}
                    for base in "ACGT"
                ])
            for p in placements:
                starts[p["read_index"], p["interval"][0]].append(literal)

        for read_index, (actual, expected) in enumerate(zip(view["reads"], projected_reads, strict=True)):
            fragment, mate, read_id, header, sequence, quality, reverse = expected
            self.assertEqual(actual["fragment_id"], fragment)
            self.assertEqual(actual["mate"], mate)
            self.assertEqual(actual["read_id"], read_id)
            self.assertEqual(actual["header"], header)
            self.assertEqual(actual["strand"], "-" if reverse else "+")
            self.assertEqual(actual["sequence"], sequence)
            self.assertEqual(actual["quality"], quality)
            windows = [(offset, sequence[offset:offset + k]) for offset in range(len(sequence) - k + 1)]
            self.assertEqual(actual["positions"], [
                {"offset": offset, "original_offset": _offset_in_raw(sequence, offset, k, reverse),
                 "state": _code(word), "segment_starts": starts[read_index, offset]}
                for offset, word in windows if set(word) <= DNA
            ])
            self.assertEqual(actual["transitions"], [
                {"offset": offset, "original_offset": _offset_in_raw(sequence, offset, k + 1, reverse),
                 "source": _code(edge[:-1]), "target": _code(edge[1:]), "segment": edge}
                for offset in range(len(sequence) - k)
                if set(edge := sequence[offset:offset + k + 1]) <= DNA
            ])

    def test_pe150_and_ambiguity_match_each_literal_window_in_both_views(self):
        output = self._output(_fixture("pe150"), 31)
        self._assert_views("pe150", output, 31)
        for view in output["views"].values():
            for read in view["reads"][:2]:
                self.assertEqual(len(read["positions"]), 120)
                self.assertEqual(len(read["transitions"]), 119)
        for view_name, expected_second, expected_transition in [
            ("raw", [0, 33, 34], 33),
            ("comparison", [1, 2, 35], 1),
        ]:
            read1, read2 = output["views"][view_name]["reads"][2:]
            self.assertEqual([p["offset"] for p in read1["positions"]], [0, 1, 33])
            self.assertEqual([p["offset"] for p in read2["positions"]], expected_second)
            self.assertEqual([p["offset"] for p in read1["transitions"]], [0])
            self.assertEqual([p["offset"] for p in read2["transitions"]], [expected_transition])

    def test_repeat_visits_mates_and_original_offsets(self):
        output = self._output(_fixture("repeat"), 3)
        self._assert_views("repeat", output, 3)
        atg = output["views"]["comparison"]["segments"]["ATG"]
        self.assertEqual((atg["visit_count"], atg["read_count"], atg["fragment_count"]), (3, 2, 1))
        self.assertEqual([(p["mate"], p["interval"][0], p["original_interval"][0])
                          for p in atg["placements"]], [(1, 0, 0), (1, 3, 3), (2, 2, 1)])

    def test_identical_replay_preserves_counts_and_conflicting_identity_fails(self):
        paths = _fixture("repeat")
        original = self._output(paths, 3)
        with tempfile.TemporaryDirectory() as temp:
            copies = [Path(temp) / path.name for path in paths]
            for source, dest in zip(paths, copies, strict=True):
                dest.write_bytes(source.read_bytes() * 2)
            replayed = self._output(copies, 3)
            self.assertEqual(replayed["views"], original["views"])
            self.assertEqual(replayed["fragments"], [{"fragment_id": "repeat", "input_ordinals": [0, 1]}])
            copies[0].write_bytes(paths[0].read_bytes() + paths[0].read_bytes().replace(b"ATGATG", b"ATGATA"))
            conflict = _run(copies, 3)
            self.assertEqual(conflict.returncode, 2)
            self.assertIn("conflicting records for pair identifier 'repeat'", conflict.stderr)
            self.assertEqual(conflict.stdout, "")

    def test_exhaustive_overlap_fork_rejoin_cycle_and_zero_observation_edge(self):
        queries = ("ATGC", "AACTGGA", "CTGGATC")
        output = self._output(_fixture("topology"), 3, queries)
        self._assert_views("topology", output, 3, queries)
        segments = output["views"]["comparison"]["segments"]
        self.assertEqual([(p["fragment_id"], p["mate"], p["interval"])
                          for p in segments["CTGGA"]["placements"]],
                         [("overlap", 2, [0, 5]), ("fork", 1, [0, 5])])
        self.assertEqual(segments["AACTGGA"]["visit_count"], 0)
        for edge in ("AACT", "ACTG", "CTGG", "TGGA", "GGAT", "GATC", "CTGC",
                     "TGCA", "GCAA", "CAAT", "AATC", "ATCC", "GATG", "ATGA", "TGAT"):
            self.assertGreater(segments[edge]["visit_count"], 0, edge)
        repeated = segments["GATG"]
        self.assertEqual([p["interval"] for p in repeated["placements"]], [[0, 4], [3, 7]])
        self.assertEqual((repeated["visit_count"], repeated["read_count"], repeated["fragment_count"]), (2, 1, 1))
        self.assertGreater(segments["ATG"]["visit_count"], 0)
        self.assertGreater(segments["TGC"]["visit_count"], 0)
        self.assertEqual(segments["ATGC"]["visit_count"], 0)
        self.assertIn({"target": 57, "segment": "ATGC", "observed_visits": 0}, segments["ATG"]["legal_successors"])
