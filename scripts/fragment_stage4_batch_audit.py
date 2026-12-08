"""Audit sealed Stage 4 replays with one shared reference stream per slice.

This is a read-only replacement for repeated ``phase_audit.audit`` calls. It
does not select predictions, remove molecules, run inference, or change gates.
Each returned value has exactly the legacy audit dictionary schema.
"""
from argparse import ArgumentParser
from collections import defaultdict
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zlib import crc32

from scripts.fragment_adapter_qc_validation import record_alignment_input
from scripts.fragment_stage3_acceptance import read_json, sha
from scripts.fragment_stage3_branch_validation import load_ready
from scripts.fragment_stage4_opportunity import calls_from_sam
from scripts.fragment_stage4_score import reference_pose


def _verify_predictions(folder, files, ledger):
    """Require the requested predictions to belong to an intact sealed deck."""
    ledger = Path(ledger) if ledger is not None else folder.parent / "sealed-predictions.sha256"
    sealed = {}
    for line in ledger.read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        path = Path(name)
        path = (path if path.is_absolute() else ledger.parent / path).resolve()
        if path in sealed:
            raise ValueError("duplicate prediction ledger path")
        if sha(path) != digest:
            raise ValueError(f"changed sealed prediction: {path}")
        sealed[path] = digest
    if not {path.resolve() for path in files} <= sealed.keys():
        raise ValueError("requested audit is absent from the prediction seal")


def _individual(before, ab, phase, rows, cache):
    from scripts.fragment_stage4_join import confirmed, phase_at, phase_evidence, scenarios, start_evidence, transform
    frame, = ab["restored_frames"]
    result = {}
    for ix, seed in enumerate(ab["seeds"]):
        key = seed, tuple(frame) if ix else None
        if key not in cache:
            compiled = []
            for placement in scenarios(before["windows"][seed]):
                known = {n: transform(p, frame) for n, p in placement.items()} if ix else placement
                evidence, _ = start_evidence(known, rows)
                compiled.append((evidence, phase_evidence(known, rows)))
            cache[key] = compiled
        assignments = []
        for evidence, signatures in cache[key]:
            alleles = [confirmed(evidence[i]) for i in phase["sites"]]
            calls = phase_at(signatures, phase["sites"], phase["alleles"])
            assignments.append(dict(confirmed=alleles, bridge_ids=calls["bridge_ids"],
                identifiable_phase=calls["remaining"] if alleles == phase["alleles"] else None))
        result[seed] = assignments
    return result


def audit_batch(stage, folder, panel, ablation_files=None, *, threads=4, prediction_ledger=None):
    """Return ``{replay_filename: legacy_audit_dict}`` without writing outputs.

    ``prediction_ledger`` defaults to the panel's sealed-predictions.sha256.
    It may name a separately sealed supplemental deck. All ledger entries are
    hash-checked before reference access. The caller must first score the deck;
    the legacy score/discovery receipt is checked as well. ``ablation_files``
    accepts arbitrary relative replay names, including supplementary series.
    """
    stage, folder, panel = map(Path, (stage, folder, panel))
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    if ablation_files is None:
        ablation_files = ["ablation.json", "target-ablation.json", *(
            p.name for p in sorted(folder.glob("replay-*.json")))]
    names = [str(name) for name in ablation_files]
    if len(names) != len(set(names)):
        raise ValueError("duplicate replay filename")
    disc = folder / "discovery.json"
    paths = [folder / name for name in names]
    _verify_predictions(folder, [disc, *paths], prediction_ledger)
    score = read_json(folder / "score.json")
    discovery_sha = sha(disc)
    if discovery_sha != score["discovery_sha256"]:
        raise ValueError("Reference audit requires scored, sealed discovery")
    ablations = {name: read_json(path) for name, path in zip(names, paths, strict=True)}
    result = {name: dict(status="no_replayed_contraction") for name in names}
    active = [name for name in names if ablations[name]["status"] == "contraction_replayed"]
    if not active:
        return result

    before = read_json(disc)
    material = read_json(folder / "freeze.json")
    raw_paths = tuple(map(Path, material["files"]))
    # Legacy individual_windows verifies input hashes through inputs().
    if any(sha(p) != material["file_sha256"][str(p)] for p in raw_paths):
        raise ValueError("frozen FASTQ changed")
    seed_ids = {seed for name in active for seed in ablations[name]["seeds"]}
    from scripts.fragment_stage4_join import scenarios
    needed = set(seed_ids)
    for seed in seed_ids:
        for placement in scenarios(before["windows"][seed]):
            needed.update(placement)
    sys.path.insert(0, str(stage / "metadata"))
    from mock_reference_calibration import mapped_pairs
    with TemporaryDirectory() as temporary:
        mates = record_alignment_input(raw_paths, Path(temporary), needed)
        anchors = {n: (a, b, length) for n, a, b, length in mapped_pairs(panel, mates, 3) if n in seed_ids}
        rows = {row.pair_id: row for row in load_ready(mates)}

    cases = []
    # A small coordinate-bin index avoids a raw-read x all-cases scan. A wide
    # case uses the fallback list rather than allocating an unbounded bin range.
    bins, wide = defaultdict(list), defaultdict(list)
    width = 1024
    for name in active:
        ab = ablations[name]
        if not set(ab["seeds"]) <= anchors.keys():
            result[name] = dict(status="reference_unresolved", seed_count=len(set(ab["seeds"]) & anchors.keys()))
            continue
        roots = [anchors[n] for n in ab["seeds"]]
        first = roots[0][0]
        reverse = bool(int(first[1]) & 16)
        origin = int(first[3]) + 149 * reverse
        sites = [origin - i if reverse else origin + i for i in ab["sites"]]
        case = dict(name=name, ab=ab, roots=roots, first=first, reverse=reverse,
                    sites=sites, low=min(sites), high=max(sites), links={},
                    marginal=[defaultdict(set), defaultdict(set)])
        ix = len(cases)
        cases.append(case)
        lo, hi = case["low"] // width, case["high"] // width
        if hi - lo > 4096:
            wide[first[2]].append(ix)
        else:
            for bucket in range(lo, hi + 1):
                bins[first[2], bucket].append(ix)
    cfg = material["geometry"]
    comp = str.maketrans("ACGT", "TGCA")
    if cases:
        for name, a, b, length in mapped_pairs(panel, raw_paths, threads):
            if crc32(name.encode()) % 8 == 0 or not cfg["minimum_insert"] <= length <= cfg["maximum_insert"]:
                continue
            low, high = min(int(a[3]), int(b[3])), max(int(a[3]), int(b[3])) + 149
            indices = set(wide.get(a[2], ()))
            for bucket in range(low // width, high // width + 1):
                indices.update(bins.get((a[2], bucket), ()))
            calls = None
            for ix in sorted(indices):
                case = cases[ix]
                if high < case["low"] or low > case["high"]:
                    continue
                roots = case["roots"]
                if not any(cfg["minimum_start"] <= starts[0] <= starts[1] <= cfg["maximum_start"]
                           for root in roots if (pose := reference_pose(root, (a, b, length))) is not None
                           for starts in [pose[0]]):
                    continue
                if calls is None:
                    calls = calls_from_sam(a, b)
                sites = case["sites"]
                bases = [calls[i].translate(comp) if case["reverse"] else calls[i] for i in sites if i in calls]
                starts, _ = reference_pose(roots[0], (a, b, length))
                if len(bases) == 2:
                    case["links"][name] = bases
                elif bases:
                    case["marginal"][0 if sites[0] in calls else 1][bases[0]].add(tuple(starts))

    cache = {}
    for case in cases:
        name, ab = case["name"], case["ab"]
        phase = ab["restored_phase"][0]
        links, marginal = case["links"], case["marginal"]
        remaining = [o["paths"] for o in phase["options"] if not o["contradicted_by"]]
        consistent = bool(len(remaining) == 1 and links and all(bs in remaining[0] for bs in links.values()))
        removed = set(ab["removed"])
        missing = sorted(links.keys() - removed)
        supported = all(len(marginal[j][base]) >= 2 for j in (0, 1) for base in phase["alleles"][j])
        result[name] = dict(status="raw_witnesses_verified" if consistent and supported and not missing else "partial_or_discordant",
            discovery_sha=discovery_sha, ablation_sha=sha(folder / name), seeds=ab["seeds"], sites=ab["sites"],
            independently_placed_bridges=links, unremoved_reference_bridge_ids=missing,
            removed_without_reference_bridge=sorted(removed - links.keys()), reference_agrees=consistent,
            individual_windows=_individual(before, ab, phase, rows, cache),
            marginals_still_supported=supported,
            remaining_start_counts=[{base: len(starts) for base, starts in rec.items()} for rec in marginal])
    return result


def audit_filename(replay):
    """Preserve existing audit filenames; also support arbitrary supplemental names."""
    name = Path(replay).name
    if "ablation" in name or name.startswith("replay-"):
        return name.replace("ablation", "raw-phase-audit").replace("replay-", "audit-")
    return Path(name).stem + ".audit.json"


def main():
    parser = ArgumentParser(description=__doc__)
    for name in ("stage", "folder", "panel"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--ablation", action="append")
    parser.add_argument("--prediction-ledger", type=Path)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    result = audit_batch(args.stage, args.folder, args.panel, args.ablation,
                         threads=args.threads, prediction_ledger=args.prediction_ledger)
    if args.output_dir is None:
        print(json.dumps(result, indent=2))
    else:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        for name, value in result.items():
            path = args.output_dir / audit_filename(name)
            if path.exists():
                if read_json(path) != value:
                    raise ValueError(f"refusing to replace a different audit: {path}")
            else:
                with path.open("x") as handle:
                    json.dump(value, handle, indent=2)


if __name__ == "__main__":
    main()
