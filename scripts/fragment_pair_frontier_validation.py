"""Controlled and BL020 replay of paired edges with uncertain coordinates."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from dataclasses import asdict, replace
from itertools import islice
import json
from pathlib import Path
import sys
from time import perf_counter
from types import SimpleNamespace
from zlib import crc32

from scripts.fragment_context_end_to_end_synthetic import PHASES, SEEDS, cases
from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_pair_frontier import PairedFrontier, Walk, WalkIndex
from scripts.fragment_raster import BASE, Projection
from scripts.fragment_raster_validation import independently_score_projections
from scripts.fragment_real_fastq import fastq_pairs, reference_validation, seed_offset
from scripts.fragment_trajectory_validation import exact_minimum_audit


MODES = {"contiguous": ("contiguous",), "spaced": ("spaced",), "combined": ("contiguous", "spaced")}


def phase_controls(number):
    outcomes = {}
    for label, seed, rows, expected_paths, expected_phases in cases(number):
        if not expected_phases:
            continue
        result = PairedFrontier(seed, 80, rows, CONFIG).extend(MODES["combined"])
        included = tuple(row for row in rows if (row.r1, row.r2) in result.placements)
        assert included == rows
        fit = infer_occurrences(seed, included, CONFIG, compress_allocations=True, seed_mate_offset=80,
                                seed_is_observation=True, path_state="constraints")
        exact_minimum_audit(fit.inference)
        phases = tuple(item for item in PHASES if fit.inference.accepts_minimum(item))
        assert fit.inference.minimum_paths == expected_paths and phases == expected_phases
        outcomes[label] = {"covered_fragments": len(included), "minimum_paths": expected_paths, "phases": phases}
    return outcomes


def partial_control():
    template, _ = sequence_fixture(SEEDS[0])
    template += template[:120]
    seed = paired(template, "seed", (100, 180))
    bridge = paired(template, "bridge", (200, 420))
    outside = paired(template, "outside", (425, 490))
    connector = paired(template, "connector", (295, 365))
    graph = PairedFrontier(seed, 80, (bridge, outside, bridge), CONFIG)
    result = graph.extend(MODES["combined"])
    bridge_group = graph.pairs.index((bridge.r1, bridge.r2))
    outer_group = graph.pairs.index((outside.r1, outside.r2))
    open_mate, = [item for item in result.pending if item.anchored.group == bridge_group]
    assert open_mate.anchored.start == 100 and open_mate.partner[0] <= 320 <= open_mate.partner[1]
    assert len(graph.rows) == 3 and (bridge.r1, bridge.r2) not in result.placements
    links = [link for link in result.relative_overlaps() if link.group == outer_group and link.mate == 0
             and link.source == open_mate and link.shift == 5 and link.positions[0] <= 325 <= link.positions[1]]
    assert links
    extended = PairedFrontier(seed, 80, (bridge, outside, connector), CONFIG).extend(MODES["combined"])
    assert Projection((100, 320)) in extended.placements[bridge.r1, bridge.r2]
    return {"pending": asdict(open_mate), "remote_relative_link": asdict(links[0]),
            "after_connector": [asdict(option) for option in extended.placements[bridge.r1, bridge.r2]]}


def repeat_and_projection_controls():
    template, foreign = sequence_fixture(SEEDS[1])
    repeat = template[:40] * 12
    seed, row = paired(repeat, "seed", (0, 80)), paired(repeat, "repeat", (40, 120))
    config = replace(CONFIG, minimum_start=0, maximum_start=120, allowed_inserts=(230,))
    graph = PairedFrontier(seed, 80, (row, row), config)
    result = graph.extend(MODES["combined"])
    assert len(graph.rows) == 2 and result.placements[row.r1, row.r2] == (
        Projection((0, 80)), Projection((40, 120)))

    anchor = template[:150]
    true_end = anchor[-21:] + foreign[:129]
    changed = "".join(next(b for b in "ACGT" if b != a) for a in true_end[9:12])
    collision = true_end[:9] + changed + true_end[12:]
    index = WalkIndex(((Walk(-1, False, 0, 0), anchor),), MODES["combined"])
    assert {witness.view for witness in index.find(true_end, 0, -350, 400)[129].values()} == {"spaced"}
    assert 129 not in index.find(collision, 0, -350, 400)
    return {"repeat_placements": [asdict(option) for option in result.placements[row.r1, row.r2]],
            "correct_short_overlap_view": "spaced", "spaced_signature_collision_rejected": True}


def audit_real(result, seed, mapper, previous):
    graph = result.graph
    placed = {pair: graph.members[pair] for pair in result.placements}
    scope = SimpleNamespace(members=placed, rows=graph.rows, placements=result.placements)
    pending = defaultdict(list)
    for item in result.pending:
        pending[graph.pairs[item.anchored.group]].append(item)
    old_wrong = previous["old_wrong"]
    cases_out, counts = {}, Counter()
    for name, record in previous["cases"].items():
        row = graph.rows[name]
        pair = row.r1, row.r2
        truth = Projection(tuple(record["reference"]["starts"]), record["reference"]["reversed"])
        options = result.placements.get(pair, ())
        supported = truth in options
        status = ("reference_unique" if len(options) == 1 else "reference_among_alternatives") if supported else (
            "other_pair_candidates" if options else "one_end_only" if pending[pair] else "unreached")
        target = "old_misplaced" if name in old_wrong else "previously_missed"
        repeats_misplacement = any(item.starts in old_wrong.get(name, ()) for item in options)
        counts[target, status] += 1
        cases_out[name] = {"reference": asdict(truth), "status": status,
                           "pair_options": [asdict(item) for item in options],
                           "open_mates": [asdict(item) for item in pending[pair]],
                           "repeats_old_misplacement": repeats_misplacement}
    evidence_views = Counter()
    for ends in result.observations.values():
        for starts in ends.values():
            for occurrences in starts.values():
                evidence_views["+".join(sorted(occurrences))] += 1
    return {"rounds": result.rounds, "frontier_exhausted": result.frontier_exhausted,
            "anchored_end_positions_by_views": dict(evidence_views),
            "groups_with_pair_candidates": len(placed), "fragments_with_pair_candidates": sum(map(len, placed.values())),
            "groups_with_open_mates": len(pending), "fragments_with_open_mates": sum(len(graph.members[pair]) for pair in pending),
            "exact_reference_score": independently_score_projections(scope, seed, mapper),
            "known_cases": cases_out, "known_summary": {"-".join(key): value for key, value in counts.items()}}


def replay_bl020(stage, depths, *, progress=False):
    run = "SRR37693802"
    path = stage / "reads" / "sra_mirror" / run
    archive = json.loads((stage / "validation/fragment_raster_pe150_scored.json").read_text())
    old = json.loads((stage / "validation" / (run + ".grouped_recruitment_180000_grouped.json")).read_text())
    cases_in = archive["bl020"]["360000"]["exploratory_layer"]["placement_checks"]
    prior = {"cases": {name: item for name, item in cases_in.items() if item["outcome"] == "unprojected"},
             "old_wrong": {name: tuple(map(tuple, group["locally_proved_starts"]))
                           for group in old["windows"][0]["placement_groups"]
                           if "reference_starts" in group and group["reference_starts"] not in group["locally_proved_starts"]
                           for name in group["physical_ids"]}}
    assert len(prior["cases"]) == 13 and len(prior["old_wrong"]) == 2
    config = replace(CONFIG, minimum_start=-350, maximum_start=400, minimum_insert=150, maximum_insert=446)
    mapper, _, _ = reference_validation(stage / "reference/JBWDMS010000001.1.fna", ())
    conditions = {}
    for depth in depths:
        start = perf_counter()
        rows = [row for row in islice(fastq_pairs(path / f"{run}_1.fastq.gz", path / f"{run}_2.fastq.gz"), depth)
                if len(row.r1) == len(row.r2) == 150 and not set(row.r1 + row.r2) - BASE.keys()
                and crc32(row.pair_id.encode()) % 8 != 0]
        seed, = (row for row in rows if row.pair_id == run + ".80")
        read_time = perf_counter() - start
        start = perf_counter()
        graph = PairedFrontier(seed, seed_offset(seed, config.overlap), rows, config)
        record = {"read_seconds": read_time, "graph_seconds": perf_counter() - start,
                  "physical_edges": len(graph.rows), "distinct_sequence_groups": len(graph.pairs), "modes": {}}
        for name, views in MODES.items():
            result = graph.extend(views)
            summary = audit_real(result, seed, mapper, prior)
            if progress:
                print(f"{depth} {name} {summary['known_summary']}", file=sys.stderr, flush=True)
            if name == "combined":
                start = perf_counter()
                targets = set()
                count = 0
                for link in result.relative_overlaps():
                    targets.add(link.group)
                    count += 1
                summary.update(remote_search_seconds=perf_counter() - start, remote_links=count,
                               remote_target_groups=len(targets),
                               remote_new_target_groups=len(targets - result.observations.keys()))
            record["modes"][name] = summary
        conditions[depth] = record
    return conditions


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--bl020-stage", type=Path)
    parser.add_argument("--depth", choices=(180000, 360000), type=int, action="append")
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    report = {"partial": partial_control(), "repeat_and_projection": repeat_and_projection_controls(),
              "phase_controls": {seed: phase_controls(seed) for seed in SEEDS}}
    if args.bl020_stage:
        report["bl020"] = replay_bl020(args.bl020_stage, args.depth or (180000, 360000), progress=args.progress)
    print(json.dumps(report, indent=2))
