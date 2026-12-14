"""Select a mixed blind panel with a physical distant-crossing control."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import product
from pathlib import Path
from zlib import crc32

from pilot import reverse_complement
from scripts.fragment_real_fastq import admissible_seed_quality, fastq_pairs, seed_offset
from scripts.fragment_stage3_acceptance import read_json, sha, write_json
from scripts.fragment_stage4_enrichment import select as short_panel
from scripts.fragment_stage4_transfer import select as long_panel


def words(arms, width):
    return {seq[i:i+width] for arm in arms for seq in (arm,reverse_complement(arm))
            for i in range(len(seq)-width+1)}


def crossing_words(manifest, owners):
    material = read_json(manifest)
    reads = {r.pair_id:(r.r1,r.r2) for r in fastq_pairs(*map(Path,material["files"])) if r.pair_id in owners}
    arms = [reads[n] for n in owners]
    for width in range(150,0,-1):
        common = words(arms[0],width) & words(arms[1],width)
        if common:
            break
    left, right = (words(pair,38) for pair in arms)
    return common, (left-right, right-left)


def nominate(manifest, shared, private):
    material = read_json(manifest)
    config = material["geometry"]
    pools = [{}, {}]
    raw_counts = [0,0]
    for row in fastq_pairs(*map(Path,material["files"])):
        arms = row.r1, row.r2
        if (crc32(row.pair_id.encode()) % 8 == 0 or any(len(s)!=150 for s in arms) or
                not any(w in s for w in shared for s in arms) or set(row.r1+row.r2)-set("ACGT")):
            continue
        kmers = words(arms,38)
        subjects = [side for side in range(2) if private[side] & kmers]
        if len(subjects)!=1 or not admissible_seed_quality(row,config["overlap"],True):
            continue
        offset = seed_offset(row,config["overlap"])
        if offset is None or not config["minimum_insert"]<=150+offset<=config["maximum_insert"]:
            continue
        side, = subjects
        raw_counts[side] += 1
        pools[side][arms] = min(row.pair_id, pools[side].get(arms,row.pair_id))
    selected = [sorted(pool.values())[:4] for pool in pools]
    return dict(raw_counts=raw_counts, distinct_pairs=[len(p) for p in pools], selected_per_side=selected,
                pairs=list(product(*selected)))


def select(folder, development_manifest, owners, scanner):
    manifest = folder / "freeze.json"
    template = folder.parent.parent / "input/observed-flanks.json"
    long_path = folder / "long-screen.json"
    long_panel(manifest,template,long_path)
    short = folder / "short-panel"
    short.mkdir()
    (short/"freeze.json").symlink_to(manifest.resolve())
    short_panel(short,scanner)
    shared, private = crossing_words(development_manifest,owners)
    crossing = nominate(manifest,shared,private)
    long = read_json(long_path)
    short_path = short / "phase-screen.json"
    families = defaultdict(list)
    for label, cases in (("long_flanks", [r["seeds"] for r in long["selected"]]),
                         ("short_markers", [r["seeds"] for r in read_json(short_path)["selected"]]),
                         ("shared_crossing", crossing["pairs"])):
        for case in cases:
            key = next((k for k in (tuple(case),tuple(reversed(case))) if k in families),tuple(case))
            families[key].append(label)
    write_json(folder/"phase-screen.json", long | dict(
        short_screen_sha=sha(short_path), long_screen_sha=sha(long_path), development_manifest_sha=sha(development_manifest),
        development_owners=owners, common_width=len(next(iter(shared))), shared_sequences=len(shared),
        crossing=crossing, selected=[dict(seeds=k, strata=v) for k,v in families.items()]))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for field in ("folder","development_manifest","scanner"):
        parser.add_argument(field,type=Path)
    parser.add_argument("owners", nargs=2)
    args = parser.parse_args()
    select(**vars(args))
