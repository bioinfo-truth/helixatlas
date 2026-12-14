"""Synthetic development/transfer checks; no unseen libraries are test inputs."""
from dataclasses import replace
import json
from pathlib import Path
from random import Random
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from zlib import crc32

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_stage4_distant_templates import (
    canonical, complex_word, core_relative_starts, file_sha, learn, select, _native, _read_matches, repeat_families,
)


def dna(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


def identifier(prefix):
    return next(f"{prefix}-{i}" for i in range(100) if crc32(f"{prefix}-{i}".encode()) % 8)


def fixture():
    rng = Random(20261129)
    core = canonical(dna(rng, 38))
    sequences = {side: dna(rng, 200)+core+dna(rng, 362) for side in ("A", "B", "C")}
    tags = {side: canonical(seq[160:215]) for side, seq in sequences.items()}
    family = dict(id="family0", shared_word=core,
                  sides=[dict(private_words=[tags[side]]) for side in ("A", "B")])
    observations = []
    for side in ("A", "B"):
        for i, start in enumerate((148, 150)):
            seq = sequences[side]
            observations.append(PairObservation(identifier(f"{side}{i}"), seq[start:start+150],
                reverse_complement(seq[start+70:start+220]), "I"*150, "I"*150))
    return core, sequences, family, observations


@unittest.skipUnless(shutil.which("c++") or shutil.which("clang++") or shutil.which("g++"), "native exact word matcher unavailable")
class DistantTemplateTests(unittest.TestCase):
    def setUp(self):
        self.temporary = TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.core, self.sequences, self.family, self.rows = fixture()

    def material(self, rows):
        paths = [self.root/"R1.fastq", self.root/"R2.fastq"]
        for mate, path in enumerate(paths):
            with path.open("w") as handle:
                for row in rows:
                    seq, quality = (row.r1, row.q1) if mate == 0 else (row.r2, row.q2)
                    handle.write(f"@{row.pair_id}\n{seq}\n+\n{quality}\n")
        manifest = self.root/"freeze.json"
        manifest.write_text(json.dumps(dict(run="synthetic", files=list(map(str, paths)),
            file_sha256={str(p):file_sha(p) for p in paths},
            geometry=dict(overlap=38, minimum_insert=150, maximum_insert=302))))
        return manifest, paths

    def catalog(self, families=None):
        path = self.root/"catalog.json"
        path.write_text(json.dumps(dict(schema="helixatlas.distant-38-templates.v1", core_width=38,
                                       private_width=55, families=families or [self.family])))
        return path

    def test_complexity_rejects_periodic_but_retains_genuine_word(self):
        self.assertTrue(complex_word(self.core))
        self.assertFalse(complex_word("ACGT"*9+"AC"))
        self.assertFalse(complex_word("A"*38))
        self.assertFalse(complex_word("ACGN"*9+"AC"))

    def test_transfer_has_both_sides_and_natural_starts_without_reference(self):
        manifest, _ = self.material(self.rows)
        result = select(manifest, self.catalog())
        self.assertFalse(result["reference_used"])
        self.assertEqual(len(result["selected"]), 1)
        self.assertEqual(result["selected"][0]["template"], "family0")
        self.assertEqual(result["family_counts"][0]["independent_start_counts"], [2, 2])
        self.assertEqual(result["selected"][0]["seeds"], [min(r.pair_id for r in self.rows[:2]), min(r.pair_id for r in self.rows[2:])])

    def test_no_one_sided_reference_only_success(self):
        manifest, _ = self.material(self.rows[:2])
        result = select(manifest, self.catalog())
        self.assertEqual(result["selected"], [])
        self.assertEqual(result["family_counts"][0]["independent_start_counts"], [2, 0])

    def test_duplicate_depth_is_not_independent_start_support(self):
        rows = [replace(self.rows[0], pair_id=identifier(f"Acopy{i}")) for i in range(8)]
        rows += [replace(self.rows[2], pair_id=identifier(f"Bcopy{i}")) for i in range(8)]
        manifest, _ = self.material(rows)
        result = select(manifest, self.catalog())
        self.assertEqual(result["selected"], [])
        self.assertEqual(result["family_counts"][0]["independent_start_counts"], [1, 1])
        self.assertEqual(result["family_counts"][0]["distinct_sequences"], [1, 1])

    def test_reverse_library_orientation_preserves_geometric_start(self):
        row = self.rows[0]
        reverse_row = PairObservation(identifier("reverse"), row.r2, row.r1, row.q2, row.q1)
        self.assertEqual(core_relative_starts(row, self.core, 70), core_relative_starts(reverse_row, self.core, 70))

    def test_native_core_and_private_match_agree_with_direct_string_search(self):
        _, paths = self.material(self.rows)
        output = list(_read_matches(paths, [self.family]))
        self.assertEqual(len(output), 4)
        self.assertEqual({row.pair_id:flags for _,flags,row in output},
                         {row.pair_id:(1 if row in self.rows[:2] else 2) for row in self.rows})

    def test_quality_and_shared_private_ambiguity_do_not_nominate(self):
        bad = [replace(row, q1="!"*150, q2="!"*150) for row in self.rows]
        manifest, _ = self.material(bad)
        self.assertEqual(select(manifest, self.catalog())["selected"], [])
        with self.assertRaises(ValueError):
            select(manifest, self.catalog(), max_families=9)

    def test_overlapping_sources_form_one_family_and_transfer_uses_it_once(self):
        rng = Random(881)
        templates = []
        for i, at in enumerate((100, 200, 1000)):
            templates.append(dict(id=str(i), shared_word=canonical(dna(rng,38)),
                sides=[dict(locus=dict(contig="A|1", positions=[at])),
                       dict(locus=dict(contig="B|1", positions=[at+5000]))]))
        grouped = repeat_families(templates)
        self.assertEqual(grouped[0]["repeat_family"], grouped[1]["repeat_family"])
        self.assertNotEqual(grouped[0]["repeat_family"], grouped[2]["repeat_family"])
        first = dict(self.family, repeat_family="one-repeat")
        second = dict(self.family, id="another-template", repeat_family="one-repeat")
        manifest, _ = self.material(self.rows)
        result = select(manifest, self.catalog([first, second]))
        self.assertEqual(len(result["selected"]), 1)
        self.assertEqual(result["templates_considered"], 2)
        self.assertEqual(result["families_considered"], 1)

    def test_duplicate_physical_ids_do_not_inflate_counts(self):
        manifest, _ = self.material([*self.rows, *self.rows])
        result = select(manifest, self.catalog())
        self.assertEqual(result["family_counts"][0]["core_matched_physical_fragments"], 4)
        self.assertEqual(result["family_counts"][0]["independent_start_counts"], [2, 2])

    def test_physical_pair_with_both_private_sides_is_explicitly_ambiguous(self):
        sequence = self.family["sides"][0]["private_words"][0]+self.core+self.family["sides"][1]["private_words"][0]+"AC"
        row = PairObservation(identifier("ambiguous"), sequence, self.rows[0].r2, "I"*150, "I"*150)
        _, paths = self.material([row])
        found = list(_read_matches(paths,[self.family]))
        self.assertEqual(found[0][1], 3)

    def test_reference_locate_finds_all_copies_including_reverse_complement(self):
        panel = self.root/"reference.fa"
        panel.write_text(">A|1\n"+self.sequences["A"]+"\n>B|1\n"+reverse_complement(self.sequences["B"])+"\n")
        words = self.root/"cores.txt"
        words.write_text(self.core+"\n")
        binary, _ = _native()
        result = subprocess.run([str(binary), "locate", str(panel), str(words)], capture_output=True, check=True, text=True)
        rows = [line.split() for line in result.stdout.splitlines()]
        self.assertEqual({(r[1],int(r[2])) for r in rows}, {("A|1", 200), ("B|1", 600-200-38)})

    def test_learning_keeps_actual_both_side_witnesses_not_reference_only_locus(self):
        manifest, _ = self.material(self.rows)
        panel = self.root/"reference.fa"
        panel.write_text("".join(f">{side}|1\n{sequence}\n" for side,sequence in self.sequences.items()))
        by_id = {row.pair_id: ("A" if row in self.rows[:2] else "B", 148 if row in (self.rows[0], self.rows[2]) else 150) for row in self.rows}
        def mapped(panel, paths, threads):
            for row in self.rows:
                side, start = by_id[row.pair_id]
                sequence = self.sequences[side]
                first = [row.pair_id,"99",side+"|1",str(start+1),"60","150M","=",str(start+71),"220",sequence[start:start+150],"I"*150]
                second = [row.pair_id,"147",side+"|1",str(start+71),"60","150M","=",str(start+1),"-220",sequence[start+70:start+220],"I"*150]
                yield row.pair_id, first, second, 220
        # Sparse reference proposals are deliberately mocked; actual occurrence
        # recovery, SAM/raw orientation, private words, and start counts are real.
        def proposals(panel, cache, maximum):
            Path(cache).write_text("synthetic proposal index\n")
            return [(self.core, [(side+"|1", 200) for side in ("A","B","C")])]
        with patch("scripts.fragment_stage4_distant_templates._reference_groups", side_effect=proposals), \
             patch.dict(sys.modules, {"mock_reference_calibration":SimpleNamespace(mapped_pairs=mapped)}):
            learned = learn(self.root, panel, [manifest], self.root/"learned.json")
        self.assertEqual(len(learned["families"]), 1)
        sides = learned["families"][0]["sides"]
        self.assertEqual({s["locus"]["contig"] for s in sides}, {"A|1","B|1"})
        self.assertTrue(all(s["independent_start_count"] == 2 for s in sides))
        self.assertEqual(set(learned["observations"]), set(by_id))
        self.assertTrue(all(min(v["independent_start_count"] for v in s["word_support"].values()) >= 2 for s in sides))


if __name__ == "__main__":
    unittest.main()
