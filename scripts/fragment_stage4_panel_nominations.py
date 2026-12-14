"""Build a combined panel using only observed fragments and prior development flanks."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from zlib import crc32

from pilot import reverse_complement
from scripts.fragment_real_fastq import admissible_seed_quality, fastq_pairs, seed_offset
from scripts.fragment_stage3_acceptance import read_json, sha, write_json
from scripts.fragment_stage4_crossing_panel import crossing_words, nominate, select
from scripts.fragment_stage4_transfer import select as select_flanks


def divergent_pairs(manifest):
    frozen = read_json(manifest)
    cfg = frozen["geometry"]
    buckets = defaultdict(list)
    frequent = set()
    for row in fastq_pairs(*map(Path, frozen["files"])):
        if not crc32(row.pair_id.encode()) % 8 or len(row.r1) != 150 or len(row.r2) != 150:
            continue
        offset = seed_offset(row, cfg["overlap"])
        if (offset is None or not cfg["minimum_insert"] <= offset + 150 <= cfg["maximum_insert"]
                or not admissible_seed_quality(row, cfg["overlap"], True)):
            continue
        for seq, qual in ((row.r1, row.q1), (row.r2, row.q2)):
            # Reverse reads use the same canonical orientation and anchor.
            rev = reverse_complement(seq)
            if rev < seq:
                seq, qual = rev, qual[::-1]
            pos = min(range(30, 91), key=lambda i: seq[i:i+31])
            word = seq[pos:pos+31]
            if word in frequent or min(qual[pos-12:pos+43]) < "5":
                continue
            region = seq[pos-12:pos+43]
            if set(region) - set("ACGT") or len({word[j:j+3] for j in range(29)}) < 16:
                continue
            bucket = buckets[word]
            if len(bucket) == 12:
                frequent.add(word)
                del buckets[word]
            else:
                bucket.append((row.pair_id, region[:12], region[-12:]))
    cases = []
    for word, owners in buckets.items():
        for (a, left, right), (b, other_left, other_right) in combinations(owners, 2):
            x = sum(i != j for i, j in zip(left, other_left))
            y = sum(i != j for i, j in zip(right, other_right))
            if a != b and min(x, y) >= 2:
                cases.append((-min(x, y), -x-y, word, *sorted((a, b))))
    chosen, used, words = [], set(), set()
    for _, _, word, a, b in sorted(cases):
        if word in words or used.intersection((a, b)):
            continue
        chosen.append([a, b])
        words.add(word)
        used.update((a, b))
        if len(chosen) == 4:
            break
    return chosen


def screen(folder, archives):
    manifest = folder / "freeze.json"
    # Use the established screening functions unmodified in a staging folder.
    with TemporaryDirectory(dir=folder) as tmp:
        # select() resolves input/ from the parent of the blind folder.
        scratch_root = Path(tmp)
        mirror = scratch_root / "blind" / folder.name
        mirror.mkdir(parents=True)
        (mirror / "freeze.json").symlink_to(manifest.resolve())
        (scratch_root / "input").symlink_to((folder.parent.parent / "input").resolve())
        select(mirror, archives / "stage4_pe150_v1/blind/1/freeze.json",
               ["ERR14788618.600202", "ERR14788618.401661"],
               archives / "stage4_pe150_v2/dev/marker-scan")
        panel = read_json(mirror / "phase-screen.json")
        (mirror / "long-screen.json").rename(folder / "long-screen.json")
        (mirror / "short-panel").rename(folder / "short-panel")
        alias = folder / "short-panel/freeze.json"
        alias.unlink()
        alias.symlink_to(manifest.resolve())
    extra = folder / "second-screen.json"
    select_flanks(manifest, folder.parent.parent / "input/second-flanks.json", extra)
    known = archives / "stage4_pe150_crossing_holdout/blind/2/freeze.json"
    shared, private = crossing_words(known, ["ERR14788593.4200688", "ERR14788593.3657205"])
    # Some naturally nominated pairs have no long exact word directly between the seeds.
    distant = nominate(manifest, shared, private) if len(next(iter(shared))) >= 25 else {"pairs": []}
    families = {tuple(sorted(x["seeds"])):x for x in panel["selected"]}
    for label, pairs in (("second_flanks", [x["seeds"] for x in read_json(extra)["selected"]]),
                         ("prior_distant", distant["pairs"]), ("divergent_flanks", divergent_pairs(manifest))):
        for pair in pairs:
            key = tuple(sorted(pair))
            families.setdefault(key, dict(seeds=list(pair), strata=[]))["strata"].append(label)
    write_json(folder / "phase-screen.json", panel | dict(selected=list(families.values()),
               prior_distant=distant, prior_distant_word_length=len(next(iter(shared))),
               second_screen_sha=sha(extra)))
