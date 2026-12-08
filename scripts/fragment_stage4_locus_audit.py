"""Score the preregistered cross-library locus using sealed predictions and raw pairs."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zlib import crc32

from scripts.fragment_adapter_qc_validation import record_alignment_input
from scripts.fragment_stage3_acceptance import read_json, sha, write_json
from scripts.fragment_stage4_opportunity import calls_from_sam
from scripts.fragment_stage4_score import reference_pose


def reference_sites(anchor, sites):
    first = anchor[0]
    reverse = bool(int(first[1]) & 16)
    origin = int(first[3]) + 149 * reverse
    return first[2], [origin - i if reverse else origin + i for i in sites]


def surviving_paths(anchor, phase):
    _, sites = reference_sites(anchor, phase["sites"])
    order = sorted(range(len(sites)), key=sites.__getitem__)
    complement = str.maketrans("ACGT", "TGCA")
    reverse = bool(int(anchor[0][1]) & 16)
    return sorted(sorted("".join(path[i].translate(complement) if reverse else path[i] for i in order)
                         for path in option["paths"])
                  for option in phase["options"] if not option["contradicted_by"])


def seed_positions(mapped_pairs, panel, manifest, names, tmp):
    material = read_json(manifest)
    paths = tuple(map(Path, material["files"]))
    mates = record_alignment_input(paths, tmp, set(names))
    return {name: (a,b,length) for name,a,b,length in mapped_pairs(panel, mates, 2)}


def opportunities(local, seeds, expected_paths):
    all_starts = [defaultdict(set), defaultdict(set)]
    unlinked_starts = [defaultdict(set), defaultdict(set)]
    witnesses = {}
    for name, (starts, calls) in local.items():
        spans = all(calls)
        if spans:
            witnesses[name] = "".join(calls)
        for site, base in enumerate(calls):
            if base:
                all_starts[site][base].add(starts)
                if not spans:
                    unlinked_starts[site][base].add(starts)
    def counts(raw):
        return [{base:len(starts) for base, starts in sorted(end.items())} for end in raw]
    expected_bases = [{path[i] for path in expected_paths} for i in range(2)]
    enough = all(len(unlinked_starts[i][base]) >= 2 for i,bases in enumerate(expected_bases) for base in bases)
    return dict(all_start_counts=counts(all_starts), unlinked_start_counts=counts(unlinked_starts),
                witness_calls=witnesses, seed_is_witness=bool(set(seeds).intersection(witnesses)),
                expected_marginals_after_removal=enough,
                expected_phase_has_witness=bool(witnesses) and set(witnesses.values()) <= set(expected_paths))


def audit(stage, development_manifest, development_replay, folder, panel):
    sealed = folder.parent / "sealed-predictions.sha256"
    hashes = {Path(path):digest for digest,path in (line.split(maxsplit=1) for line in sealed.read_text().splitlines())}
    for name in ("discovery.json", "target-ablation.json", "ablation.json"):
        if hashes.get(folder / name) != sha(folder / name):
            raise ValueError(f"unsealed prediction {name}")
    score = read_json(folder / "score.json")
    if score["discovery_sha256"] != hashes[folder / "discovery.json"]:
        raise ValueError("score belongs to a different discovery")
    sys.path.insert(0, str(stage / "metadata"))
    from mock_reference_calibration import mapped_pairs
    old = read_json(development_replay)
    template = read_json(folder.parent.parent / "input/observed-flanks.json")
    if template["ablation_sha"] != sha(development_replay) or old["status"] != "contraction_replayed":
        raise ValueError("development replay differs from the frozen assay")
    screen = read_json(folder / "phase-screen.json")
    discovery = read_json(folder / "discovery.json")
    if discovery["screen_sha"] != sha(folder / "phase-screen.json"):
        raise ValueError("screen belongs to a different discovery")
    old_seed = old["seeds"][0]
    with TemporaryDirectory(dir=folder) as tmp:
        origin = seed_positions(mapped_pairs, panel, development_manifest, [old_seed], Path(tmp))[old_seed]
        anchors = seed_positions(mapped_pairs, panel, folder / "freeze.json", screen["nominees"], Path(tmp))
    contig, old_sites = reference_sites(origin, old["sites"])
    sites = sorted(old_sites)
    expected_paths, = surviving_paths(origin, old["restored_phase"][0])
    matches = {}
    for name, nominee in screen["nominees"].items():
        if name not in anchors:
            matches[name] = None
            continue
        ref, bases = reference_sites(anchors[name], nominee["sites"])
        matches[name] = (ref == contig and sorted(bases) == sites)
    material = read_json(folder / "freeze.json")
    config = material["geometry"]
    region = {name:{} for name, hit in matches.items() if hit}
    for name,a,b,length in mapped_pairs(panel, tuple(map(Path,material["files"])), 3):
        if (a[2] != contig or crc32(name.encode()) % 8 == 0 or
                not config["minimum_insert"] <= length <= config["maximum_insert"] or
                min(int(a[3]),int(b[3])) > sites[1] or max(int(a[3]),int(b[3]))+149 < sites[0] or
                set(a[9]+b[9]) - set("ACGT")):
            continue
        bases = calls_from_sam(a,b)
        calls = tuple(bases.get(site) for site in sites)
        if not any(calls):
            continue
        starts = tuple(sorted((int(a[3]),int(b[3]))))
        for seed, members in region.items():
            offsets, _ = reference_pose(anchors[seed], (a,b,length))
            if config["minimum_start"] <= offsets[0] <= offsets[1] <= config["maximum_start"]:
                members[name] = (starts, calls)
    scores = {tuple(s["seeds"]):s for s in score["results"] if s["kind"] == "phase_screen"}
    trials = []
    for item in discovery["joins"]:
        if item["kind"] != "phase_screen":
            continue
        left, right = item["seeds"]
        trial = dict(seeds=[left,right], frame=scores[left,right]["status"], local=item["local_status"])
        if matches.get(left) and matches.get(right):
            trial["raw"] = opportunities(region[left] | region[right], [left,right], expected_paths)
            desired = screen["nominees"][left]["sites"]
            trial["predicted_paths"] = [surviving_paths(anchors[left], ph) for alloc in item["allocations"]
                                        for ph in alloc["phases"] if ph["sites"] == desired]
        trials.append(trial)
    replay = read_json(folder / "target-ablation.json")
    replayed_paths = None
    if (replay.get("seeds") and replay["seeds"][0] in anchors):
        first = anchors[replay["seeds"][0]]
        ref, coords = reference_sites(first, replay["sites"])
        if ref == contig and sorted(coords) == sites:
            replayed_paths = [surviving_paths(first, ph) for ph in replay["restored_phase"]]
    return dict(development_sha=sha(development_replay), discovery_sha=score["discovery_sha256"],
                reference_contig=contig, reference_sites_1based=sites, development_paths=expected_paths,
                exact_locus_per_seed=matches, reference_frames=dict(Counter(t["frame"] for t in trials)),
                targeted_replay=replay["status"], replayed_paths_at_exact_locus=replayed_paths, trials=trials)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for argument in ("stage", "development_manifest", "development_replay", "folder", "panel"):
        parser.add_argument(argument, type=Path)
    args = parser.parse_args()
    write_json(args.folder / "locus-audit.json", audit(**vars(args)))
