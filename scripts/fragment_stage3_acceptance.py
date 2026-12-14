"""Freeze raw-only stage 3 cases, discover layouts, then independently score them."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from dataclasses import asdict, replace
import gzip
import hashlib
from itertools import islice
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
from zlib import crc32

from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_frontier_context import audit_context
from scripts.fragment_frontier_postings import PackedTargetPostings
from scripts.fragment_pair_frontier import PairedFrontier, Walk, WalkIndex
from scripts.fragment_placed_quality import audit_placed_quality
from scripts.fragment_real_fastq import admissible_seed_quality, fastq_pairs, quantiles, run, seed_offset
from scripts.fragment_raster import BASE, strands


RUNS = ("SRR12324252", "SRR12324253", "ERR14788580")
DEPTH, START = 360_000, 1_200_000
VIEWS = ("contiguous",)


def write_json(path, value):
    with path.open("x") as handle:
        json.dump(value, handle, indent=2)
        handle.write("\n")


def read_json(path):
    return json.loads(path.read_text())


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def files(root, name):
    return tuple(root / f"{name}_{mate}.fastq.gz" for mate in (1, 2))


def calibrated(stage, name):
    suffix = "independent_zymo_calibration" if name.startswith("SRR123242") else "independent_mock_calibration"
    return read_json(stage / "validation" / f"{name}.{suffix}.json")


def pool_and_geometry(paths, calibration):
    valid, training = [], []
    ordinal = 0
    for ordinal, row in enumerate(islice(fastq_pairs(*paths), DEPTH), 1):
        if len(row.r1) != 150 or len(row.r2) != 150 or set(row.r1 + row.r2) - BASE.keys():
            continue
        if crc32(row.pair_id.encode()) % 8 == 0:
            if (offset := seed_offset(row, CONFIG.overlap)) is not None:
                training.append(offset + 150)
        else:
            valid.append((ordinal, row))
    if ordinal != DEPTH:
        raise ValueError("the frozen FASTQ slice is incomplete")
    low, _, high = calibration["insert_p05_p50_p95"]
    bounds = [(max(150, low - 10), high + 10)]
    if training:
        low, _, high = quantiles(training)
        bounds.append((max(150, low - 10), min(300 - CONFIG.overlap, high + 10)))
    return valid, replace(CONFIG, minimum_start=-350, maximum_start=400,
                          minimum_insert=min(a for a, _ in bounds), maximum_insert=max(b for _, b in bounds))


def archived_seeds(stage, name):
    def extract(value):
        if isinstance(value, list):
            for item in value:
                yield from extract(item)
        elif isinstance(value, dict):
            for key, val in value.items():
                if key in ("seed", "seed_id") and isinstance(val, str) and val.startswith(name + "."):
                    yield val
                elif key in ("seed_ids", "requested_seed_ids") and isinstance(val, list):
                    yield from (item for item in val if isinstance(item, str) and item.startswith(name + "."))
                else:
                    yield from extract(val)

    return set(seed for path in (stage / "validation").glob(f"{name}.*.json") for seed in extract(read_json(path)))


def prepare_slice(stage, output, name, *, start=START):
    dest = output / name
    dest.mkdir()
    raw = stage / "reads" / "sra_mirror" / name
    paths = files(dest, name)
    count = 0
    with gzip.open(paths[0], "xt", compresslevel=1) as first, gzip.open(paths[1], "xt", compresslevel=1) as second:
        for row in islice(fastq_pairs(*files(raw, name)), start, start + DEPTH):
            if name == "ERR14788580" and len(row.r1) == len(row.r2) == 151:
                row = replace(row, r1=row.r1[:150], r2=row.r2[:150], q1=row.q1[:150], q2=row.q2[:150])
            for stream, seq, quality, mate in ((first, row.r1, row.q1, 1), (second, row.r2, row.q2, 2)):
                stream.write(f"@{row.pair_id}/{mate}\n{seq}\n+\n{quality}\n")
            count += 1
    if count != DEPTH:
        raise ValueError(f"expected {DEPTH} input pairs, got {count} in {name}")
    return paths


def seed_screen(graph, postings, row, offset):
    root = (row.r1, row.r2)
    sources = tuple((Walk(-1, False, mate, start), raw)
                    for mate, (start, raw) in enumerate(zip((0, offset), strands(root), strict=True)))
    index = WalkIndex(sources, VIEWS)
    mates, repeat = defaultdict(set), 0
    cfg = graph.config
    for group, direction, mate, raw in graph._target_walks(postings.targets(sources)[0]):
        if graph.pairs[group] == root:
            continue
        locations = index.find(raw, group, cfg.minimum_start, cfg.maximum_start)
        if locations:
            repeat += len(locations) > 1
            mates[group, direction].add(mate)
    return repeat, sum(len(ends) == 1 for ends in mates.values()), sum(len(ends) == 2 for ends in mates.values())


def freeze(stage, output, name):
    if name == RUNS[0]:
        paths = files(stage / "reads" / "sra_mirror" / name, name)
        old_seeds = (stage / "metadata/SRR12324252.context_end_to_end_holdout_seed_ids.txt").read_text().split()
        selected = [{"seed": item, "stratum": "frozen_regression"} for item in old_seeds]
        screen, skip = (), 0
        identity = (paths[0].parent / "checksums.sha256").read_text()
    else:
        paths = prepare_slice(stage, output, name)
        population, config = pool_and_geometry(paths, calibrated(stage, name))
        old_ids = archived_seeds(stage, name)
        seeds = []
        for ordinal, row in population:
            if ordinal <= 240_000 or row.pair_id in old_ids or not admissible_seed_quality(row, config.overlap, True):
                continue
            offset = seed_offset(row, config.overlap)
            if offset is not None and config.minimum_insert <= offset + 150 <= config.maximum_insert:
                seeds.append((ordinal, row, offset))
                if len(seeds) == 96:
                    break
        if len(seeds) != 96:
            raise ValueError(f"only {len(seeds)} eligible freeze candidates in {name}")
        _, anchor, offset = seeds[0]
        graph = PairedFrontier(anchor, offset, (row for _, row in population), config)
        index = PackedTargetPostings(graph, VIEWS)
        screen = []
        for ordinal, row, offset in seeds:
            repeat, one_side, two_sides = seed_screen(graph, index, row, offset)
            screen.append({"seed": row.pair_id, "ordinal": ordinal + START, "repeat": repeat,
                           "one_end": one_side, "two_ends": two_sides})
        selected, used = [], set()
        for stratum, metric, sign in (("repeat", "repeat", -1), ("one_end", "one_end", -1), ("sparse", "two_ends", 1)):
            candidate = sorted((item for item in screen if item["seed"] not in used),
                               key=lambda item: (sign * item[metric], item["ordinal"]))[:4]
            for item in candidate:
                used.add(item["seed"])
                selected.append(item | {"stratum": stratum})
        skip = START
        identity = {str(item): sha(item) for item in paths}
    write_json(output / f"{name}.freeze.json", {"run": name, "input_pairs": DEPTH, "skip_pairs": skip,
                                               "input_identity": identity, "files": list(map(str, paths)),
                                               "all_raw_screening": screen, "seeds": selected})


def encode_layouts(layouts, graph):
    return [{"ids": graph.members[key], "options": [asdict(option) for option in options]}
            for key, options in layouts.items()]


def discover(stage, output, name):
    frozen = read_json(output / f"{name}.freeze.json")
    paths = tuple(Path(path) for path in frozen["files"])
    if isinstance(frozen["input_identity"], dict) and any(sha(path) != frozen["input_identity"][str(path)] for path in paths):
        raise ValueError("a frozen FASTQ slice has changed")
    requested = {item["seed"]: item for item in frozen["seeds"]}
    calibration = calibrated(stage, name)
    started = perf_counter()
    population, config = pool_and_geometry(paths, calibration)
    read_seconds = perf_counter() - started
    baseline = run(*paths, max_pairs=DEPTH, seeds=12, seed_ids=set(requested), seed_is_observation=True,
                   path_state="constraints", group_identical_neighbors=True, early_contexts=True,
                   early_reuse_index=True, insert_calibration=calibration, audit_search_cost=True)
    write_json(output / f"{name}.baseline.json", baseline)
    if baseline.get("growth", {}).get("insert_interval") != [config.minimum_insert, config.maximum_insert]:
        raise ValueError("discovery and baseline geometry differ")
    windows = []
    for _, seed in population:
        if seed.pair_id not in requested:
            continue
        started = perf_counter()
        graph = PairedFrontier(seed, seed_offset(seed, config.overlap), (row for _, row in population), config)
        index_started = perf_counter()
        postings = PackedTargetPostings(graph, VIEWS)
        indexed = perf_counter()
        frontier = graph.extend(VIEWS, target_postings=postings)
        found = perf_counter()
        audit = audit_context(frontier, recognition_only=False)
        complete = perf_counter()
        fit = audit.fit
        local = fit.inference
        quality = audit_placed_quality(fit) if local.growth.proofs else {"allele_support": []}
        languages = sorted({(entry.fit.sites, entry.fit.ordered_histories) for entry in local.explanations
                            if entry.fit.minimum_paths == local.minimum_paths})
        windows.append({"seed": seed.pair_id, "stratum": requested[seed.pair_id]["stratum"],
                        "seed_insert": graph.seed_start + 150, "status": local.status,
                        "rooted_placement_status": local.growth.status, "resource_stage": fit.resource_stage,
                        "min_paths": local.minimum_paths, "minimum_language_summaries": languages,
                        "graph_seconds": index_started - started, "index_seconds": indexed - index_started,
                        "index_bytes": postings.nbytes, "search_seconds": found - indexed,
                        "verification_seconds": complete - found, "geometry_seconds": fit.recognize_seconds,
                        "path_solve_seconds": fit.solve_seconds, "rounds": frontier.rounds,
                        "frontier_exhausted": frontier.frontier_exhausted, "open_mate_options": len(frontier.pending),
                        "candidates": encode_layouts(frontier.placements, graph),
                        "supported": encode_layouts(audit.supported, graph),
                        "additional_locations": encode_layouts(audit.competing, graph),
                        "orientation_competing_groups": audit.unresolved_orientation_groups,
                        "local_scope": audit.admitted_physical_ids, "allele_support": quality["allele_support"]})
        print(name, seed.pair_id, local.status, file=sys.stderr, flush=True)
    if {item["seed"] for item in windows} != set(requested):
        raise ValueError("not all frozen seeds were processed")
    write_json(output / f"{name}.discovery.json", {"run": name, "read_seconds": read_seconds, "windows": windows,
                                                   "scanned_pairs": DEPTH, "source": frozen, "geometry": asdict(config)})


def options(rows):
    result = defaultdict(set)
    for group in rows:
        for name in group["ids"]:
            result[name].update((tuple(item["starts"]), item["reversed"]) for item in group["options"])
    return result


def baseline_options(window):
    result = defaultdict(set)
    provisional = set(window.get("early_contexts", {}).get("provisional_seed_context_ids", ()))
    for group in window.get("placement_groups", ()):
        switched = set(group["mate_order_swapped_ids"])
        for name in group["physical_ids"]:
            if name not in provisional:
                result[name].update((tuple(starts), name in switched) for starts in group["locally_proved_starts"])
    return result


def score_options(candidates, positions, window):
    root = positions.get(window["seed"])
    sign = -1 if root is not None and int(root[0][1]) & 16 else 1
    can_score = root is not None and root[2] == window["seed_insert"]
    report = {}
    for name, candidate_options in candidates.items():
        if name == window["seed"]:
            continue
        alignment = positions.get(name)
        truth = None
        if not can_score or alignment is None:
            label = "reference_unresolved"
        else:
            first, second, _ = alignment
            swapped = bool(int(first[1]) & 16) != (sign == -1)
            if swapped:
                first, second = second, first
            if first[2] != root[0][2]:
                label = "other_contig"
            else:
                delta = tuple(sign * (int(item[3]) - int(root[0][3])) for item in (first, second))
                truth = delta, swapped
                if truth in candidate_options:
                    label = "correct" if len(candidate_options) == 1 else "truth_retained_in_alternatives"
                else:
                    label = "different_coordinate" if any(rev == swapped for _, rev in candidate_options) else "different_direction"
        report[name] = {"status": label, "alternatives": sorted(candidate_options), "truth": truth}
    return report, can_score


def score(stage, output, name):
    sys.path.insert(0, str(stage / "metadata"))
    from mock_reference_calibration import mapped_pairs, panel_selection, read_panel
    from verify_mock_layouts import subset_pairs

    current = read_json(output / f"{name}.discovery.json")
    baseline = read_json(output / f"{name}.baseline.json")
    old = {row["seed"]: row for row in baseline["windows"]}
    fields = ("candidates", "supported", "additional_locations")
    target = {row["seed"] for row in current["windows"]}
    target.update(name for row in current["windows"] for field in fields for group in row[field] for name in group["ids"])
    target.update(name for row in old.values() for name in baseline_options(row))
    with TemporaryDirectory(dir=output, prefix=f"{name}_score_") as temporary:
        work = Path(temporary)
        panel = work / "independent_panel.fasta"
        amounts, materials = panel_selection(name)
        read_panel(panel, amounts, **materials)
        reads = Path(current["source"]["files"][0]).parent
        mats = subset_pairs(reads, name, work, target, DEPTH)
        positions = {tag: (first, second, insert) for tag, first, second, insert in mapped_pairs(panel, mats, 4)}
    qualified = {"correct", "truth_retained_in_alternatives"}
    windows = []
    for current_window in current["windows"]:
        seed = current_window["seed"]
        previous = old.get(seed, {"seed": seed, "seed_insert": current_window["seed_insert"], "status": "missing"})
        check_sets = {field: options(current_window[field]) for field in fields}
        check_sets["baseline"] = baseline_options(previous)
        scored = {kind: score_options(group, positions, current_window)[0] for kind, group in check_sets.items()}
        good_before = {tag for tag, detail in scored["baseline"].items() if detail["status"] in qualified}
        good_after = {tag for tag, detail in scored["supported"].items() if detail["status"] in qualified}
        good_in_candidates = {tag for tag, detail in scored["candidates"].items() if detail["status"] in qualified}
        _, seed_scored = score_options({}, positions, current_window)
        summary = {key: dict(Counter(item["status"] for item in val.values())) for key, val in scored.items()}
        windows.append({"seed": seed, "stratum": current_window["stratum"], "seed_reference_scored": seed_scored,
                        "status": current_window["status"], "baseline_status": previous["status"],
                        "score": summary, "old_correct_stays": len(good_before & good_after),
                        "old_correct_unsupported": sorted(good_before - good_after),
                        "old_correct_not_proposed": sorted(good_before - good_in_candidates),
                        "branch_sites_with_two_independent_starts_per_allele": [entry["site"] for entry in current_window["allele_support"]
                              if sum(len(starts) >= 2 for starts in entry["high_quality_paired_starts"].values()) >= 2],
                        "scored_placements": scored})
    write_json(output / f"{name}.score.json", {"run": name, "independent_mapped_ids": len(positions),
                                               "input_discovery_sha256": sha(output / f"{name}.discovery.json"),
                                               "windows": windows})


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("freeze", "discover", "score"))
    parser.add_argument("run", choices=RUNS)
    parser.add_argument("stage", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    globals()[args.action](args.stage, args.output, args.run)
