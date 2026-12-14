"""Audit proposed contacts from one seed in raw PE150 input."""

from __future__ import annotations

from argparse import ArgumentParser
from dataclasses import asdict
from itertools import islice
import json
from pathlib import Path
from time import perf_counter
from zlib import crc32

from scripts.fragment_context_morphology import compare_context_frames, find_context_contacts
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_multi_seed import _swap
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_real_fastq import fastq_pairs, make_index, recruit, seed_offset


CONFIG = GrowthConfig(overlap=38, minimum_insert=150, maximum_insert=446,
                      minimum_start=-350, maximum_start=400, maximum_hops=12, budget=300_000)
PATHLET_SCALES = (25, CONFIG.overlap, 57)


def recognize(seed, pool, postings):
    offset = seed_offset(seed, CONFIG.overlap)
    if offset is None:
        return None, (), "paired_seed_frame_unresolved", frozenset()
    context, swapped, _, status = recruit(seed, pool, postings, 25, CONFIG.overlap, 1000, seed_is_observation=True)
    if status != "bounded":
        return None, context, status, swapped
    fit = infer_occurrences(seed, context, CONFIG, recognition_only=True, compress_allocations=True,
                            seed_mate_offset=offset, seed_is_observation=True)
    return fit, context, fit.inference.growth.status, swapped


def report_context(fit, context, status, swapped, root_id):
    groups = [] if fit is None else [
        {"representative": layout.molecule, "physical_ids": fit.owners[layout.molecule],
         "mate_order_swapped_ids": sorted(swapped.intersection(fit.owners[layout.molecule])),
         "starts": layout.starts}
        for layout in sorted(fit.inference.growth.proofs) if layout.molecule != root_id
    ]
    return {"seed": root_id, "status": status,
            "recruited_physical_ids": sorted(row.pair_id for row in context),
            "placement_groups": groups,
            "geometry_operations": 0 if fit is None else fit.inference.growth.operations}


def replay_contact(seed, contact, fit, pool):
    observations = {row.pair_id: row for row in fit.inference.growth.observations}
    choices = [layout.molecule for layout in contact.continuation
               if seed_offset(observations[layout.molecule], CONFIG.overlap) == layout.starts[1] - layout.starts[0]]
    bridge_ids = {name for layout in contact.bridge for name in fit.owners[layout.molecule]}
    result = asdict(contact) | {"bridge_physical_ids": sorted(bridge_ids), "connection": "unresolved",
                                "candidate_explanations": ("placed_in_seed_context", "separate_context")}
    if not choices:
        return result | {"status": "distal_seed_frame_unresolved"}

    # Counterfactual exploration occurs only after unmodified input produced
    # the contact. The original evidence remains available to both hypotheses.
    distal_id = min(choices)
    distal = next(row for row in pool if row.pair_id == distal_id)
    remainder = tuple(row for row in pool if row.pair_id not in bridge_ids)
    postings = make_index(remainder, 25, 10)
    main = report_context(*recognize(seed, remainder, postings), seed.pair_id)
    other = report_context(*recognize(distal, remainder, postings), distal.pair_id)
    shared = set(main["recruited_physical_ids"]) & set(other["recruited_physical_ids"])
    status, frames = compare_context_frames(main, other, length=len(seed.r1))
    proposed_frames = set()
    for layout in contact.continuation:
        if layout.molecule != distal_id:
            continue
        observed = observations[distal_id]
        if observed == distal:
            proposed_frames.add((1, layout.starts[0]))
        if observed == _swap(distal):
            proposed_frames.add((-1, layout.starts[1] + len(distal.r1) - 1))
    if status == "paired_frame_witnessed":
        frame = frames[0]
        result["provisional_seed_placement_supported"] = (frame.direction, frame.offset) in proposed_frames
    return result | {"status": "two_contexts_probed", "near": main, "alternate": other,
                     "connection": status, "shared_frame_candidates": tuple(map(asdict, frames)),
                     "proposed_seed_relative_frames": sorted(proposed_frames),
                     "shared_recruited_physical_ids": sorted(shared)}


def audit(seed, pool):
    time_before_index = perf_counter()
    postings = make_index(pool, 25, 10)
    time_after_index = perf_counter()
    fit, context, status, swapped = recognize(seed, pool, postings)
    baseline = report_context(fit, context, status, swapped, seed.pair_id)
    report = {"baseline": baseline, "physical_pairs": len(pool),
              "index_seconds": time_after_index - time_before_index,
              "geometry_seconds": perf_counter() - time_after_index}
    if fit is None:
        return report | {"status": status}
    before_shape = perf_counter()
    shapes = {scale: find_context_contacts(fit, seed.pair_id, overlap=scale, maximum_hops=CONFIG.maximum_hops)
              for scale in PATHLET_SCALES}
    shape = shapes[CONFIG.overlap]
    after_shape = perf_counter()
    replay = [replay_contact(seed, contact, fit, pool) for contact in shape.contacts]
    return report | {"status": shape.status, "shape": asdict(shape), "shape_seconds": after_shape - before_shape,
                     "pathlet_scales": {scale: asdict(view) for scale, view in shapes.items()},
                     "contacts": replay, "probe_seconds": perf_counter() - after_shape}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("r1", type=Path)
    parser.add_argument("r2", type=Path)
    parser.add_argument("--seed", required=True)
    parser.add_argument("--max-pairs", type=int, default=180_000)
    args = parser.parse_args()
    if args.max_pairs < 1:
        parser.error("max pairs must be positive")
    started = perf_counter()
    pool = tuple(row for row in islice(fastq_pairs(args.r1, args.r2), args.max_pairs)
                 if crc32(row.pair_id.encode()) % 8 and len(row.r1) == len(row.r2) == 150
                 and not set(row.r1 + row.r2) - set("ACGT"))
    seed = next((row for row in pool if row.pair_id == args.seed), None)
    if seed is None:
        parser.error("the seed is missing from the PE150 discovery fold")
    read_seconds = perf_counter() - started
    print(json.dumps(audit(seed, pool) | {"read_seconds": read_seconds}, indent=2))


if __name__ == "__main__":
    main()
