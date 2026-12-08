"""Exact-result optimization tests over synthetic marker hits and raw pairs."""
from itertools import combinations
import json
from pathlib import Path
import random
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zlib import crc32

from scripts.fragment_stage4_enrichment import load_markers, marginals, select as old_select
from scripts.fragment_stage4_fast_markers import rank_markers, choose_markers, select


def reference_rank(markers, pairs):
    ranked = []
    for left, right in sorted(pairs):
        x, y = markers[left], markers[right]
        common = x.keys() & y.keys()
        mx, my = marginals(x, common), marginals(y, common)
        if len(mx) != 2 or len(my) != 2:
            continue
        weakest = min(len(v) for group in (mx, my) for v in group.values())
        if weakest < 2:
            continue
        linked = {(x[n][0], y[n][0]) for n in common}
        if not all(a in mx and b in my for a, b in linked):
            continue
        if len({a for a, b in linked}) != len(linked) or len({b for a, b in linked}) != len(linked):
            continue
        ranked.append((-weakest, -len(common), left, right))
    return sorted(ranked)


def reference_choose(markers, ranked, eligible):
    chosen, used, used_ids = [], set(), set()
    for weak, count, left, right in sorted(ranked):
        if {left, right} & used:
            continue
        x, y = markers[left], markers[right]
        common = x.keys() & y.keys()
        if used_ids.intersection(x.keys() | y.keys()):
            continue
        a, b = sorted((x.keys() - common) & eligible), sorted((y.keys() - common) & eligible)
        if not a or not b:
            continue
        chosen.append(dict(seeds=[a[0], b[0]], markers=[left, right], weakest_offsets=-weak,
                           raw_candidates_spanning=-count))
        used.update((left, right))
        used_ids.update(x.keys() | y.keys())
        if len(chosen) == 4:
            break
    return chosen


def fixture_markers():
    markers = {key: {} for key in range(8)}
    for first in range(0, 8, 2):
        a, b = markers[first], markers[first + 1]
        for allele in (0, 1):
            for offset in (5, 15):
                a[f"left{first}-{allele}-{offset}"] = allele, (offset,)
                b[f"right{first}-{allele}-{offset}"] = allele, (offset,)
            a[f"bridge{first}-{allele}"] = allele, (30,)
            b[f"bridge{first}-{allele}"] = allele, (35,)
    return markers


@unittest.skipUnless(shutil.which("c++") or shutil.which("g++") or shutil.which("clang++"), "optional C++ compiler unavailable")
class FastMarkerTests(unittest.TestCase):
    def test_exact_ranking_and_greedy_seed_selection(self):
        markers = fixture_markers()
        pairs = {(a, b) for a, b in combinations(markers, 2) if markers[a].keys() & markers[b].keys()}
        ranked = rank_markers(markers, pairs)
        self.assertEqual(ranked, reference_rank(markers, pairs))
        eligible = {n for group in markers.values() for n in group}
        self.assertEqual(choose_markers(markers, ranked, eligible), reference_choose(markers, ranked, eligible))
        self.assertEqual(len(choose_markers(markers, ranked, eligible)), 4)

    def test_ambiguous_alleles_offsets_common_removal_and_bijection(self):
        for mode in ("shared_signature_survives", "signature_removed", "non_bijection", "three_exclusive_alleles"):
            markers = fixture_markers()
            if mode == "shared_signature_survives":
                markers[0]["bridge0-0"] = (0, (5,))
            elif mode == "signature_removed":
                markers[0]["left0-0-5"] = (0, (30,))
                markers[1]["left0-0-5"] = (0, (30,))
            elif mode == "non_bijection":
                markers[0]["nonbij"] = (0, (10,))
                markers[1]["nonbij"] = (1, (10,))
            else:
                markers[0]["third"] = (2, (20,))
            self.assertEqual(rank_markers(markers, {(0, 1)}), reference_rank(markers, {(0, 1)}))

    def test_randomized_exact_oracle(self):
        rng = random.Random(20261129)
        for iteration in range(35):
            markers = {i: {} for i in range(rng.randint(2, 9))}
            for group in markers.values():
                for i in range(45):
                    if rng.random() < 0.6:
                        allele = rng.randrange(3 if iteration % 4 == 0 else 2)
                        signature = tuple(sorted({rng.randrange(5), rng.randrange(5)}))
                        group[f"physical-{i}"] = allele, signature
            pairs = set(combinations(markers, 2))
            ranked = rank_markers(markers, pairs)
            self.assertEqual(ranked, reference_rank(markers, pairs))
            eligible = {f"physical-{i}" for i in range(45) if rng.random() < 0.6}
            self.assertEqual(choose_markers(markers, ranked, eligible), reference_choose(markers, ranked, eligible))

    def test_increasing_coverage_counts_physical_bridges_not_offset_votes(self):
        base = fixture_markers()
        pairs = {(a, b) for a, b in combinations(base, 2) if base[a].keys() & base[b].keys()}
        for depth in (1, 25):
            markers = {key: {f"{name}/copy-{i}": value for name, value in group.items()
                             for i in range(depth)} for key, group in base.items()}
            ranked = rank_markers(markers, pairs)
            self.assertEqual(ranked, reference_rank(markers, pairs))
            self.assertTrue(all(weak == -2 and common == -2 * depth for weak, common, _, _ in ranked))

    def test_used_physical_ids_and_marker_reuse_are_preserved(self):
        markers = fixture_markers()
        markers[2]["left0-0-5"] = (0, (42,))
        eligible = {n for group in markers.values() for n in group}
        ranked = rank_markers(markers, set(combinations(markers, 2)))
        chosen = choose_markers(markers, ranked, eligible)
        self.assertEqual(chosen, reference_choose(markers, ranked, eligible))
        self.assertNotIn([2, 3], [row["markers"] for row in chosen])
        self.assertEqual(choose_markers(markers, ranked, set()), [])

    def test_load_hits_reverse_offsets_duplicates_and_ambiguous_read(self):
        with TemporaryDirectory() as tmp:
            hits = Path(tmp) / "hits.tsv"
            hits.write_text("p 10 0 0 20 0\np 10 0 1 129 1\np 11 1 0 23 0\np 11 0 1 25 0\n"
                            "q 10 0 0 10 0\nq 11 1 0 12 0\n")
            markers, pairs = load_markers(hits)
            self.assertEqual(markers[10]["p"], (0, (20,)))
            self.assertNotIn("p", markers[11])
            self.assertEqual(rank_markers(markers, pairs), reference_rank(markers, pairs))

    def test_full_select_json_and_original_hashes_are_identical(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            markers = fixture_markers()
            names = sorted({name for group in markers.values() for name in group})
            # Stable raw-owner names retained by the original crc32 split.
            renamed = {n: next(f"{n}_{i}" for i in range(100) if crc32(f"{n}_{i}".encode()) % 8) for n in names}
            names = sorted(renamed.values())
            reads = [root / "R1.fastq", root / "R2.fastq"]
            for path in reads:
                with path.open("w") as handle:
                    for name in names:
                        handle.write(f"@{name}\n" + "ACGT" * 37 + "AC\n+\n" + "I" * 150 + "\n")
            lines = "".join(f"{renamed[name]} {key} {allele} 0 {signature[0]} 0\n"
                            for key, group in markers.items() for name, (allele, signature) in group.items())
            scanner = root / "scanner"
            scanner.write_text("#!/usr/bin/env python3\nimport sys\nsys.stdout.write(" + repr(lines) + ")\n")
            scanner.chmod(0o755)
            folders = [root / "old", root / "fast"]
            for folder in folders:
                folder.mkdir()
                (folder / "freeze.json").write_text(json.dumps(dict(files=list(map(str, reads)),
                    geometry=dict(overlap=38, minimum_insert=150, maximum_insert=400))))
            bad = names[0]
            with patch("scripts.fragment_stage4_enrichment.seed_offset", return_value=50), \
                 patch("scripts.fragment_stage4_fast_markers.seed_offset", return_value=50), \
                 patch("scripts.fragment_stage4_enrichment.admissible_seed_quality", side_effect=lambda row, *args: row.pair_id != bad), \
                 patch("scripts.fragment_stage4_fast_markers.admissible_seed_quality", side_effect=lambda row, *args: row.pair_id != bad):
                old_select(folders[0], scanner)
                select(folders[1], scanner)
            original, fast = (json.loads((folder / "phase-screen.json").read_text()) for folder in folders)
            self.assertEqual(original, fast)
            for name in ("eligible-marker-input.tsv", "marker-hits.tsv", "phase-screen.json"):
                self.assertEqual((folders[0] / name).read_bytes(), (folders[1] / name).read_bytes())


if __name__ == "__main__":
    unittest.main()
