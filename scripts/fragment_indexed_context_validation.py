"""Replay indexed frontier parity and paired context verification on frozen data."""

from argparse import ArgumentParser
from dataclasses import asdict, replace
from itertools import islice
import json
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace
from zlib import crc32

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_context_end_to_end_synthetic import PHASES, SEEDS, cases
from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_frontier_context import audit_context
from scripts.fragment_frontier_postings import PackedTargetPostings
from scripts.fragment_pair_frontier import PairedFrontier
from scripts.fragment_pair_frontier_validation import MODES, partial_control, repeat_and_projection_controls
from scripts.fragment_placed_quality import audit_placed_quality
from scripts.fragment_raster import BASE, Projection
from scripts.fragment_raster_validation import independently_score_projections
from scripts.fragment_real_fastq import fastq_pairs, reference_validation, seed_offset
from scripts.fragment_trajectory_validation import exact_minimum_audit


def compare(graph, views, *, relative=False, verify_relative=False):
    scan = graph.extend(views)
    started = perf_counter()
    postings = PackedTargetPostings(graph, views)
    built = perf_counter() - started
    indexed = graph.extend(views, target_postings=postings)
    for field in ("observations", "placements", "pending", "frontier_exhausted"):
        assert getattr(scan, field) == getattr(indexed, field), field
    costs = {"build_seconds": built, "posting_bytes": postings.nbytes,
             "scan_rounds": scan.rounds, "indexed_rounds": indexed.rounds}
    if verify_relative:
        assert tuple(scan.relative_overlaps()) == tuple(indexed.relative_overlaps(target_postings=postings))
    if relative:
        started = perf_counter()
        costs["conditional_overlap_links"] = sum(1 for _ in indexed.relative_overlaps(target_postings=postings))
        costs["conditional_overlap_seconds"] = perf_counter() - started
    return indexed, costs


def phase_controls(number):
    out = {}
    for label, seed, rows, minimum, phases in cases(number):
        if not phases:
            continue
        graph = PairedFrontier(seed, 80, rows, CONFIG)
        indexed, _ = compare(graph, MODES["combined"])
        audit = audit_context(indexed, recognition_only=False)
        inference = audit.fit.inference
        assert inference.status == "bounded_complete"
        exact_minimum_audit(inference)
        actual = tuple(phase for phase in PHASES if inference.accepts_minimum(phase))
        assert (inference.minimum_paths, actual) == (minimum, phases)
        assert all((row.r1, row.r2) in audit.supported for row in rows)
        out[label] = {"minimum_paths": minimum, "equivalent_phases": actual,
                      "verified_fragments": len(audit.admitted_physical_ids)}
    return out


def decoy_control():
    original, foreign = sequence_fixture(SEEDS[0])
    seed = paired(original, "seed", (0, 80))
    correct = paired(original, "near", (30, 100))
    arms = original[:25] + foreign[:125], original[160:185] + foreign[90:215]
    decoy = PairObservation("decoy", arms[0], reverse_complement(arms[1]), "D" * 150, "D" * 150)
    frontier, _ = compare(PairedFrontier(seed, 80, (correct, decoy), CONFIG), MODES["contiguous"])
    audit = audit_context(frontier)
    assert Projection((0, 160)) in frontier.placements[decoy.r1, decoy.r2]
    assert (decoy.r1, decoy.r2) not in audit.supported
    assert audit.supported[correct.r1, correct.r2] == (Projection((30, 100)),)
    return {"short_seed_contact_remains_provisional": True, "compatible_paired_context_supported": True}


def repeat_control():
    template, _ = sequence_fixture(SEEDS[1])
    repeat = template[:40] * 12
    seed = paired(repeat, "seed", (0, 80))
    row = paired(repeat, "repeated", (40, 120))
    config = replace(CONFIG, minimum_start=0, maximum_start=120, allowed_inserts=(230,))
    graph = PairedFrontier(seed, 80, (row, row), config)
    frontier, _ = compare(graph, MODES["combined"])
    audit = audit_context(frontier)
    options = (Projection((0, 80)), Projection((40, 120)))
    assert frontier.placements[row.r1, row.r2] == audit.supported[row.r1, row.r2] == options
    assert len(audit.admitted_physical_ids) == 1
    return [asdict(item) for item in options]


def sparse_control(number):
    _, seed, rows, minimum, _ = next(case for case in cases(number) if case[0] == "sparse")
    main, rare = rows[:4], rows[4:]
    expanded = tuple(replace(row, pair_id=f"{row.pair_id}_{i:02d}") for row in main for i in range(32)) + rare
    frontier, _ = compare(PairedFrontier(seed, 80, expanded, CONFIG), MODES["combined"])
    audit = audit_context(frontier, recognition_only=False)
    assert audit.fit.inference.minimum_paths == minimum
    exact_minimum_audit(audit.fit.inference)
    site, = [item for item in audit_placed_quality(audit.fit)["allele_support"] if item["site"] == 50]
    assert all((raw.r1, raw.r2) in audit.supported for raw in rare)
    assert len(site["confirmed"]) == 2
    assert any(site["fixed_physical_molecules"][base] == 2 and
               set(site["high_quality_paired_starts"][base]) == {(12, 82), (20, 90)} for base in site["confirmed"])
    return {"minimum_paths": minimum, "verified_rare_starts": ((12, 82), (20, 90)), "physical_fragments": len(expanded)}


def relative_control():
    template, _ = sequence_fixture(SEEDS[0])
    template += template[:120]
    seed = paired(template, "seed", (100, 180))
    rows = (paired(template, "bridge", (200, 420)), paired(template, "outside", (425, 490)))
    _, costs = compare(PairedFrontier(seed, 80, rows, CONFIG), MODES["combined"], relative=True, verify_relative=True)
    assert costs["conditional_overlap_links"] > 0
    return {"links": costs["conditional_overlap_links"], "indexed_equals_scan": True}


def score(placements, graph, mapper):
    members = {key: graph.members[key] for key in placements}
    return independently_score_projections(SimpleNamespace(rows=graph.rows, members=members, placements=placements),
                                           graph.seed, mapper)


def replay_bl020(stage, depth):
    run = "SRR37693802"
    path = stage / "reads" / "sra_mirror" / run
    archived = json.loads((stage / "validation" / f"fragment_pair_frontier_bl020_{depth}.json").read_text())
    prior = archived["bl020"][str(depth)]["modes"]["contiguous"]
    config = replace(CONFIG, minimum_start=-350, maximum_start=400, minimum_insert=150, maximum_insert=446)
    started = perf_counter()
    pool = [row for row in islice(fastq_pairs(path / f"{run}_1.fastq.gz", path / f"{run}_2.fastq.gz"), depth)
            if len(row.r1) == len(row.r2) == 150 and not set(row.r1 + row.r2) - BASE.keys()
            and crc32(row.pair_id.encode()) % 8 != 0]
    read_seconds = perf_counter() - started
    seed, = (row for row in pool if row.pair_id == run + ".80")
    graph = PairedFrontier(seed, seed_offset(seed, config.overlap), pool, config)
    frontier, costs = compare(graph, MODES["contiguous"], relative=True)
    started = perf_counter()
    context = audit_context(frontier)
    context_seconds = perf_counter() - started

    mapper, _, _ = reference_validation(stage / "reference/JBWDMS010000001.1.fna", ())
    proposal_score = score(frontier.placements, graph, mapper)
    assert proposal_score == prior["exact_reference_score"]
    context_score = score(context.supported, graph, mapper)
    checks = {}
    for name, original in prior["known_cases"].items():
        raw = graph.rows[name]
        key = raw.r1, raw.r2
        expected = original["reference"]
        truth = Projection(tuple(expected["starts"]), expected["reversed"])
        options = frontier.placements.get(key, ())
        assert [asdict(item) | {"starts": list(item.starts)} for item in options] == original["pair_options"]
        checks[name] = {"reference": expected, "proposed": truth in options,
                        "context_supported": truth in context.supported.get(key, ()),
                        "candidate_retained": bool(options),
                        "additional_context_options": [asdict(item) for item in context.competing.get(key, ())]}
    return {"read_seconds": read_seconds, "physical_pairs": len(graph.rows), "costs": costs,
            "candidate_reference_score": proposal_score, "context_reference_score": context_score,
            "context_seconds": context_seconds, "context_status": context.fit.inference.status,
            "context_scope": len(context.admitted_physical_ids), "context_operations": context.fit.inference.growth.operations,
            "orientation_competing_groups": context.unresolved_orientation_groups,
            "additional_context_location_groups": len(context.competing), "known_cases": checks}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--bl020-stage", type=Path)
    parser.add_argument("--depth", choices=(180000, 360000), type=int, action="append")
    args = parser.parse_args()
    result = {"decoy": decoy_control(), "repeat": repeat_control(), "partial": partial_control(),
              "short_overlap": repeat_and_projection_controls(), "conditional_overlap": relative_control(),
              "phases": {number: phase_controls(number) for number in SEEDS},
              "sparse_branches": {number: sparse_control(number) for number in SEEDS}}
    if args.bl020_stage:
        result["bl020"] = {depth: replay_bl020(args.bl020_stage, depth) for depth in (args.depth or (180000, 360000))}
    print(json.dumps(result, indent=2))
