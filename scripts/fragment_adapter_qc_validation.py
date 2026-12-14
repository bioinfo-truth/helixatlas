"""Replay the frozen Treichel window set on adapter-cleaned PE150 data."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import asdict
import gzip
import json
from pathlib import Path
from random import Random
import signal
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
from zlib import crc32

from scripts.fragment_adapter_qc import TRUSEQ, clean_pe150, mate_paths, pair_records, write_mate
from scripts.fragment_frontier_context import audit_context
from scripts.fragment_frontier_postings import PackedTargetPostings
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_pair_frontier import PairedFrontier
from scripts.fragment_raster import BASE
from scripts.fragment_real_fastq import fastq_pairs, seed_offset
from scripts.fragment_stage3_acceptance import encode_layouts, options, read_json, score_options, sha, write_json


RUN = "ERR14788580"
VIEWS = ("contiguous",)
TIMEOUT = 90


class WindowTimedOut(Exception):
    pass


def alarm_expired(_, _frame):
    raise WindowTimedOut


def synthetic(cutadapt):
    with TemporaryDirectory(prefix="pe150_adapter_check_") as location:
        base = Path(location)
        original = base / "r1.fastq", base / "r2.fastq"
        rng = Random(19)
        left, right = ("".join(rng.choices("ACGT", k=151)) for _ in range(2))
        mismatch = next(base for base in "ACGT" if base != TRUSEQ[1][14])
        altered_adapter = TRUSEQ[1][:14] + mismatch + TRUSEQ[1][15:]
        altered_tail = TRUSEQ[0][:25] + "".join(next(base for base in "ACGT" if base != expected)
                                               for expected in TRUSEQ[0][25:])
        cases = (("clean", left, right), ("left", left[:93] + TRUSEQ[0], right),
                 ("right", left, right[:111] + altered_adapter), ("empty", TRUSEQ[0], right),
                 ("divergent_tail", left[:70] + altered_tail + right[102:], right))
        for mate, path in enumerate(original, 1):
            with path.open("w") as handle:
                for name, *pair in cases:
                    raw = pair[mate - 1]
                    write_mate(handle, (f"{name}/{mate}", raw, "J" * len(raw)))
        result = clean_pe150(original, base / "output", cutadapt=cutadapt)
        retained = dict(pair_records(mate_paths(base / "output" / "pe150")))
        short = dict(pair_records(mate_paths(base / "output" / "short")))
        assert list(retained) == ["clean"]
        assert [(part[1], part[2]) for part in retained["clean"]] == [(left[:150], "J" * 150), (right[:150], "J" * 150)]
        expected = {"left": (left[:93], right), "right": (left, right[:111]), "empty": ("", right),
                    "divergent_tail": (left[:70], right)}
        assert list(short) == list(expected)
        assert all([(part[1], part[2]) for part in short[tag]] == [(seq, "J" * len(seq)) for seq in mates]
                   for tag, mates in expected.items())
        assert result["counts"]["exact_prefix_fallback_r1"] == 1
        return {"counts": result["counts"], "matched_trimmed_length_and_quality": True,
                "short_mate_lengths": {tag: list(map(len, mates)) for tag, mates in expected.items()}}


def frozen_dir(stage):
    return stage / "validation/stage3_final_acceptance"


def discover(stage, output):
    original = frozen_dir(stage)
    reference = read_json(original / f"{RUN}.discovery.json")
    adjudicated = original / f"{RUN}.freeze.json"
    selected = read_json(adjudicated)
    geometry = dict(reference["geometry"])
    geometry["allowed_inserts"] = tuple(geometry["allowed_inserts"])
    config = GrowthConfig(**geometry)
    paths = mate_paths(output / "cleaned" / "pe150")
    raw_qc = read_json(output / "cleaned" / "adapter_qc.json")
    served, population = set(), []
    started = perf_counter()
    for row in fastq_pairs(*paths):
        served.add(row.pair_id)
        if crc32(row.pair_id.encode()) % 8 != 0 and not set(row.r1 + row.r2) - BASE.keys():
            population.append(row)
    read_seconds = perf_counter() - started
    desired = {item["seed"] for item in selected["seeds"]}
    seeds = {row.pair_id: row for row in population if row.pair_id in desired}
    prepared = []
    previous_handler = signal.signal(signal.SIGALRM, alarm_expired)
    try:
        for entry in sorted(selected["seeds"], key=lambda record: record["ordinal"]):
            name = entry["seed"]
            record = {"seed": name, "stratum": entry["stratum"], "pe150_eligible": name in served,
                      "supported": [], "candidates": [], "additional_locations": []}
            root = seeds.get(name)
            offset = None if root is None else seed_offset(root, config.overlap)
            if root is None or offset is None:
                record["status"] = "seed_outside_clean_pe150" if name not in served else "seed_geometry_unresolved"
            else:
                record["seed_insert"] = offset + 150
                stage_start = perf_counter()
                phase = "build"
                signal.setitimer(signal.ITIMER_REAL, TIMEOUT)
                try:
                    graph = PairedFrontier(root, offset, population, config)
                    postings = PackedTargetPostings(graph, VIEWS)
                    indexed = perf_counter()
                    phase = "search"
                    frontier = graph.extend(VIEWS, target_postings=postings)
                    found = perf_counter()
                    phase = "verify"
                    audit = audit_context(frontier, recognition_only=False)
                    inference = audit.fit.inference
                    record.update(status=inference.status, resource_stage=audit.fit.resource_stage,
                                  minimum_paths=inference.minimum_paths, index_bytes=postings.nbytes,
                                  build_seconds=indexed - stage_start, search_seconds=found - indexed,
                                  verification_seconds=perf_counter() - found, rounds=frontier.rounds,
                                  candidates=encode_layouts(frontier.placements, graph),
                                  supported=encode_layouts(audit.supported, graph),
                                  additional_locations=encode_layouts(audit.competing, graph))
                except WindowTimedOut:
                    record.update(status="operational_unfinished", resource_stage=phase,
                                  operational_elapsed_seconds=perf_counter() - stage_start)
                finally:
                    signal.setitimer(signal.ITIMER_REAL, 0)
            print(name, record["status"], file=sys.stderr, flush=True)
            prepared.append(record)
    finally:
        signal.signal(signal.SIGALRM, previous_handler)
    write_json(output / "cleaned_discovery.json", {"run": RUN, "config": asdict(config), "qc": raw_qc,
               "fixed_input_seed_freeze_sha256": sha(adjudicated), "post_qc_pairs": len(served),
               "post_qc_discovery_pairs": len(population), "read_seconds": read_seconds, "windows": prepared})


def record_alignment_input(paths, destination, targets):
    paired = destination / "r1.fastq", destination / "r2.fastq"
    seen = set()
    with paired[0].open("w") as left, paired[1].open("w") as right:
        for tag, mates in pair_records(paths):
            if tag in targets:
                for handle, row in zip((left, right), mates, strict=True):
                    write_mate(handle, row)
                seen.add(tag)
    if seen != targets:
        raise ValueError(f"missing {len(targets - seen)} scored physical IDs")
    return paired


def dropped_lengths(ledger, ids):
    with gzip.open(ledger, "rt") as handle:
        next(handle)
        return {tag: tuple(map(int, fields)) for tag, *fields in (row.rstrip("\n").split("\t") for row in handle)
                if tag in ids}


def score(stage, output):
    sys.path.insert(0, str(stage / "metadata"))
    from mock_reference_calibration import mapped_pairs, panel_selection, read_panel

    before = read_json(frozen_dir(stage) / f"{RUN}.score.json")
    report_file = output / "cleaned_discovery.json"
    after = read_json(report_file)
    fields = ("supported", "candidates", "additional_locations")
    targets = {window["seed"] for window in after["windows"] if window["pe150_eligible"]}
    targets.update(name for window in after["windows"] for field in fields for group in window[field] for name in group["ids"])
    with TemporaryDirectory(dir=output, prefix=".independent_mapping_") as location:
        folder = Path(location)
        panel = folder / "reference.fasta"
        amounts, inputs = panel_selection(RUN)
        read_panel(panel, amounts, **inputs)
        mates = record_alignment_input(mate_paths(output / "cleaned" / "pe150"), folder, targets)
        positions = {name: (first, second, length) for name, first, second, length in mapped_pairs(panel, mates, 4)}
    before_by_seed = {window["seed"]: window for window in before["windows"]}
    good = {"correct", "truth_retained_in_alternatives"}
    old_expected = {name for row in before["windows"] for name, placement in row["scored_placements"]["baseline"].items()
                    if placement["status"] in good}
    dropped = dropped_lengths(output / "cleaned" / "short_fragments.tsv.gz", old_expected | before_by_seed.keys())
    scores = []
    for window in after["windows"]:
        earlier = before_by_seed[window["seed"]]
        score_by_mode = {key: score_options(options(window[key]), positions, window)[0] if "seed_insert" in window else {}
                         for key in fields}
        observed = score_by_mode["supported"]
        cohort = []
        for name, placement in earlier["scored_placements"]["baseline"].items():
            if placement["status"] not in good:
                continue
            status = observed.get(name, {}).get("status", "not_supported")
            cohort.append({"id": name, "reference": placement["truth"], "status": status,
                           "trimmed_lengths": dropped.get(name), "previous_support": earlier["scored_placements"]["supported"].get(name) is not None})
        scores.append({"seed": window["seed"], "status": window["status"], "seed_trimmed_lengths": dropped.get(window["seed"]),
                       "old_baseline_truth": cohort, "scored_placements": score_by_mode,
                       "score": {mode: dict(Counter(item["status"] for item in scored.values()))
                                 for mode, scored in score_by_mode.items()}})
    write_json(output / "cleaned_score.json", {"run": RUN, "source_sha256": sha(report_file), "windows": scores,
                                               "independent_mapped_physical_ids": len(positions)})


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("synthetic", "discover", "score"))
    parser.add_argument("--cutadapt", default="cutadapt")
    parser.add_argument("--stage", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.action == "synthetic":
        print(json.dumps(synthetic(args.cutadapt), indent=2))
    else:
        if args.stage is None or args.output is None:
            parser.error("--stage and --output are required for Treichel replay")
        globals()[args.action](args.stage, args.output)
