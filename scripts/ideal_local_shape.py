"""Recognize bounded fragment-relative branches in exact synthetic reads."""

from __future__ import annotations

import argparse
from collections import defaultdict, deque
from itertools import combinations, product
import json
from random import Random

from pilot import reverse_complement
from scripts.local_track_depth import (
    ALPHABET,
    ANCHOR_STRIDE,
    KMER,
    LENGTH,
    MIN_OVERLAP,
    Observation,
    PairObservation,
    SymbolicBridge,
    Track,
    canonical_observations,
    seed_identity,
)

SEEDS = (9401, 9402, 9403)
MODES = ("linked", "unlinked", "single", "false_contact", "gap")
MAX_START = 330
MAX_CHECKS = 50_000


def case(seed, mode, depth):
    rng = Random(seed)
    main = "".join(rng.choices(ALPHABET, k=530))
    sites = {
        "linked": (118, 182), "unlinked": (118, 302), "single": (118,),
        "false_contact": (), "gap": (),
    }[mode]
    alternate = list(main)
    for site in sites:
        alternate[site] = rng.choice(ALPHABET.replace(main[site], ""))
    alternate = "".join(alternate)
    pair = PairObservation("seed", main[:LENGTH], reverse_complement(main[340:490]))

    def sample(template, start, stop, count):
        pool = [template[offset:offset + LENGTH] for offset in range(start, stop)]
        return rng.choices(pool, k=count)

    low = sample(alternate, 44, 66, 16) + sample(alternate, 154, 174, 16) if sites else []
    middle = sample(main, 132, 148, 24) if mode == "unlinked" else []
    tail_start, tail_stop = (235, 250) if mode == "gap" else (154, 174)
    first = sample(main, 44, 66, depth // 2)
    tail = sample(main, tail_start, tail_stop, depth - len(first))
    decoys = []
    if mode == "false_contact":
        # Each decoy points to a real rightward end with 23 matching bases.
        # The next base and remainder come from a different synthetic track.
        for right in range(171, 183):
            match_end = right + MIN_OVERLAP - 1
            shared = main[right:match_end]
            different = rng.choice(ALPHABET.replace(main[match_end], ""))
            decoys.append(shared + different + "".join(rng.choices(ALPHABET, k=LENGTH - MIN_OVERLAP)))
    rows = [Observation(i, sequence) for i, sequence in enumerate(low + middle + first + tail)]
    decoy_ids = list(range(len(rows), len(rows) + len(decoys)))
    rows.extend(Observation(i, sequence) for i, sequence in zip(decoy_ids, decoys, strict=True))
    truth = {
        "sites": list(sites),
        "phase": sorted({tuple(template[site] for site in sites) for template in (main, alternate)}),
        "decoy_ids": decoy_ids,
        "gap_tail_ids": list(range(len(first), len(first) + len(tail))) if mode == "gap" else [],
    }
    return pair, rows, truth


def seed_starts(seed, candidate, anchors):
    return sorted({
        seed_offset - read_offset
        for read_offset in range(0, LENGTH - KMER + 1, ANCHOR_STRIDE)
        for seed_offset in anchors.get(candidate[read_offset:read_offset + KMER], ())
        if 0 <= seed_offset - read_offset <= len(seed) - MIN_OVERLAP
    })


def compact_placements(pair, observations, limit):
    groups = defaultdict(list)
    for row in canonical_observations(observations):
        groups[row.read].append(row.molecule_id)
    anchors = defaultdict(list)
    for offset in range(LENGTH - KMER + 1):
        anchors[pair.r1[offset:offset + KMER]].append(offset)
    prefix = defaultdict(list)
    for sequence in groups:
        prefix[sequence[:MIN_OVERLAP]].append(sequence)

    reached = defaultdict(set)
    frontier = deque()
    checks = {"seed": 0, "overlap": 0}

    def add(offset, sequence):
        if offset not in reached[sequence]:
            reached[sequence].add(offset)
            frontier.append(Track(offset, sequence))

    for sequence in groups:
        for start in seed_starts(pair.r1, sequence, anchors):
            checks["seed"] += 1
            if sum(checks.values()) > limit:
                return {}, groups, checks, True
            if seed_identity(pair.r1, sequence, start):
                add(start, sequence)

    while frontier:
        left = frontier.popleft()
        last = min(MAX_START, left.offset + LENGTH - MIN_OVERLAP)
        for start in range(left.offset + 1, last + 1):
            suffix = left.bases[start - left.offset:]
            for sequence in prefix.get(suffix[:MIN_OVERLAP], ()):
                if start in reached.get(sequence, ()):
                    continue
                if left.bases == sequence and len(groups[sequence]) == 1:
                    continue
                checks["overlap"] += 1
                if sum(checks.values()) > limit:
                    return {}, groups, checks, True
                if sequence.startswith(suffix):
                    add(start, sequence)
    return reached, groups, checks, False


def phase_hypotheses(alleles, pairs):
    """Minimum sets of local allele pairs explaining both loci."""
    possibilities = tuple(product(*alleles))
    for size in range(1, len(possibilities) + 1):
        explanations = [
            hypothesis
            for hypothesis in combinations(possibilities, size)
            if pairs.issubset(hypothesis)
            and all(set(values) == set(required) for values, required in zip(zip(*hypothesis), alleles))
        ]
        if explanations:
            return explanations
    return []


def recognize(pair, rows, limit=MAX_CHECKS):
    reached, groups, checks, exhausted = compact_placements(pair, rows, limit)
    bridge = SymbolicBridge(pair.r1[-KMER:], reverse_complement(pair.r2)[:KMER])
    report = {"checks": checks, "bridge": bridge.sequence}
    if exhausted:
        return {**report, "status": "resource_unresolved"}

    placed_count = sum(len(groups[sequence]) for sequence in reached)
    ambiguous = {}
    for sequence, offsets in reached.items():
        if len(offsets) > 1:
            ordered = sorted(offsets)
            ambiguous.update(dict.fromkeys(groups[sequence], ordered))
    unique = [(Track(0, pair.r1), (-1,))]
    unique.extend((Track(next(iter(offsets)), seq), groups[seq])
                  for seq, offsets in reached.items() if len(offsets) == 1)
    observed = defaultdict(set)
    for track, _ in unique:
        for position, base in enumerate(track.bases, track.offset):
            observed[position].add(base)
    sites = sorted(position for position, bases in observed.items() if len(bases) > 1)
    report.update({
        "sites": sites, "alleles": [sorted(observed[site]) for site in sites],
        "placed_molecules": placed_count, "unplaced_molecules": sum(map(len, groups.values())) - placed_count,
        "proposed_right_boundary": max((max(offsets) + LENGTH for offsets in reached.values()), default=LENGTH),
        "ambiguous_molecules": ambiguous,
    })
    overlaps = grouped_phase_evidence(unique, sites)
    report["phase_witnesses"] = {
        "".join(bases): {"count": len(molecules), "example_molecules": sorted(molecules)[:4]}
        for bases, molecules in sorted(overlaps.items())
    }
    if report["ambiguous_molecules"]:
        report["status"] = "placement_unresolved"
    elif not sites:
        report["status"] = "single_path_observed"
    elif len(sites) == 2 and all(len(a) == 2 for a in report["alleles"]):
        explanations = phase_hypotheses(report["alleles"], set(overlaps))
        report["phase_explanations"] = [[list(path) for path in item] for item in explanations]
        report["status"] = "phase_resolved" if len(explanations) == 1 else "phase_unresolved"
    else:
        report["status"] = "branch_observed"
    return report


def grouped_phase_evidence(tracks, sites):
    if len(sites) != 2:
        return {}
    evidence = defaultdict(set)
    for track, molecules in tracks:
        if track.offset <= sites[0] and sites[1] < track.offset + LENGTH:
            evidence[tuple(track.bases[site - track.offset] for site in sites)].update(molecules)
    return evidence


def validate(seed, mode, depth):
    pair, rows, truth = case(seed, mode, depth)
    proposed = recognize(pair, rows)
    assert proposed["sites"] == truth["sites"], (seed, mode, proposed)
    assert proposed["bridge"] is None
    assert not proposed["ambiguous_molecules"]
    placed, groups, _, _ = compact_placements(pair, rows, MAX_CHECKS)
    placed_ids = {molecule for read in placed for molecule in groups[read]}
    ordered = recognize(pair, reversed(rows))
    # Independence from input order. Counters may depend on traversal scheduling.
    assert {k: v for k, v in proposed.items() if k != "checks"} == {
        k: v for k, v in ordered.items() if k != "checks"
    }
    if mode == "linked":
        assert proposed["status"] == "phase_resolved"
        assert len(proposed["phase_explanations"]) == 1
        assert sorted(map(tuple, proposed["phase_explanations"][0])) == truth["phase"]
        assert all(row["count"] > 1 for row in proposed["phase_witnesses"].values())
    if mode == "unlinked":
        assert proposed["status"] == "phase_unresolved"
        assert not proposed["phase_witnesses"] and len(proposed["phase_explanations"]) == 2
        assert truth["phase"] in [sorted(map(tuple, paths)) for paths in proposed["phase_explanations"]]
    if mode == "single":
        assert proposed["status"] == "branch_observed" and len(proposed["alleles"][0]) == 2
    if mode == "false_contact":
        assert proposed["status"] == "single_path_observed"
        assert set(truth["decoy_ids"]).isdisjoint(placed_ids)
        assert proposed["unplaced_molecules"] == len(truth["decoy_ids"])
    if mode == "gap":
        assert proposed["status"] == "single_path_observed"
        assert set(truth["gap_tail_ids"]).isdisjoint(placed_ids)
        assert proposed["proposed_right_boundary"] < 235
    return proposed


def run(seeds, stress):
    results = {}
    for seed in seeds:
        for mode in MODES:
            results[f"{seed}_{mode}_2000"] = validate(seed, mode, 2_000)
        if stress:
            for mode in ("linked", "unlinked"):
                result = validate(seed, mode, 200_000)
                small = results[f"{seed}_{mode}_2000"]
                shape = ("sites", "alleles", "status", "phase_explanations")
                assert all(result[key] == small[key] for key in shape)
                assert result["checks"] == small["checks"]
                results[f"{seed}_{mode}_200000"] = result
    repeated = "ACGT" * (LENGTH // 4 + 1)
    pair = PairObservation("repeated", repeated[:LENGTH], repeated[:LENGTH])
    rows = [Observation(i, repeated[offset:offset + LENGTH]) for i, offset in enumerate((0, 0, 1, 1))]
    repeat = recognize(pair, rows)
    assert repeat["status"] == "placement_unresolved"
    assert len(repeat["ambiguous_molecules"]) == len(rows)
    bounded = recognize(pair, rows, limit=1)
    assert bounded["status"] == "resource_unresolved" and "sites" not in bounded
    return {"max_start": MAX_START, "budget": MAX_CHECKS, "cases": results,
            "controls": {"periodic": repeat, "resource": bounded}}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pilot", action="store_true")
    opts = ap.parse_args()
    print(json.dumps(run((9301,) if opts.pilot else SEEDS, not opts.pilot), sort_keys=True, indent=2))
