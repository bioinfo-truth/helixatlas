"""Measure bounded incremental deconvolution of exact synthetic paired reads."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import product
import json
from random import Random

from pilot import reverse_complement

from helixatlas_path.fragment_neighborhood import (
    NeighborhoodConfig,
    build_fragment_neighborhood,
    refine_fragment_neighborhood,
)
from helixatlas_path.solver import PairObservation

SEEDS = tuple(range(9501, 9509))
LOCI = (-7, 87)
CORE_LENGTH = 80
READ_LENGTH = 32
ORIGIN = 40
MIN_OVERLAP = 14
INSERT_BOUNDS = (48, 120)
SOLVER_BUDGET = 4096
CONFIG = NeighborhoodConfig(k=11, radius=32, max_regions=1024)


def fixture(seed):
    rng = Random(seed)
    source = list(rng.choices("ACGT", k=390))
    for position in LOCI:
        source[ORIGIN + position] = "A"
    # The first 20 seed bases recur at offset 35. The preceding 12 bases
    # also agree with the left flank that carries allele A.
    source[ORIGIN + 23:ORIGIN + 55] = source[ORIGIN - 12:ORIGIN + 20]
    source[ORIGIN + 55] = next(base for base in "ACGT" if base != source[ORIGIN + 20])
    seed_pair = PairObservation(
        "seed", "".join(source[ORIGIN:ORIGIN + CORE_LENGTH]),
        reverse_complement("".join(source[260:260 + READ_LENGTH])),
    )

    def molecule(name, left, right, alleles="AA"):
        sequence = source.copy()
        for site, base in zip(LOCI, alleles, strict=True):
            sequence[ORIGIN + site] = base
        a, b = ORIGIN + left, ORIGIN + right
        return PairObservation(name, "".join(sequence[a:a + READ_LENGTH]),
                               reverse_complement("".join(sequence[b:b + READ_LENGTH])))

    marginal = (
        molecule("left_A", -10, 33),
        molecule("left_G", -10, 33, "GA"),
        molecule("right_A", 37, 65),
        molecule("right_C", 37, 65, "AC"),
    )
    deeper = tuple(replace(pair, pair_id=f"{pair.pair_id}_depth_{i:02}")
                   for pair in marginal for i in range(16))
    unanchored = PairObservation(
        "unanchored", "".join(rng.choices("ACGT", k=READ_LENGTH)),
        "".join(rng.choices("ACGT", k=READ_LENGTH)),
    )
    ambiguous = molecule("ambiguous", -12, 65, "AC")
    link = molecule("link_AC", -10, 65, "AC")
    conflict = molecule("link_AA", -10, 65)
    outside_universe = molecule("link_TC", -10, 65, "TC")
    stages = (
        ("marginal", marginal), ("deeper", deeper),
        ("unanchored", (unanchored,)), ("ambiguous", (ambiguous,)),
        ("linked", (link,)), ("replay", (link,) * 31), ("conflict", (conflict,)),
    )
    return seed_pair, stages, outside_universe


@dataclass(frozen=True, order=True)
class PlacementEvidence:
    starts: tuple[int, int]
    insert: int
    alleles: str


@dataclass(frozen=True)
class MoleculeEvidence:
    placements: tuple[PlacementEvidence, ...]
    unresolved_frames: bool = False

    @property
    def signatures(self):
        signatures = {placement.alleles for placement in self.placements}
        if self.unresolved_frames or not signatures:
            signatures.add("?" * len(LOCI))
        return signatures


def project(problem, insert_bounds=INSERT_BOUNDS):
    if problem.status == "resource_unresolved":
        return None
    raw = {read.observation_id: read for read in problem.reads}
    seed_frames = {read.mate: read.sequence for read in
                   (problem.skeleton.first_read, problem.skeleton.second_read)}
    placed = defaultdict(set)
    symbolic = set()
    verified = {}

    def matches_anchor(placement):
        if placement not in verified:
            frame = seed_frames[placement.seed_mate]
            sequence = raw[placement.observation_id].sequence
            a, b = max(0, placement.start), min(len(frame), placement.start + len(sequence))
            verified[placement] = (
                b - a >= MIN_OVERLAP
                and frame[a:b] == sequence[a - placement.start:b - placement.start]
            )
        return verified[placement]

    for layout in problem.joint_layouts:
        if layout.molecule_id == problem.skeleton.molecule_id:
            continue
        left, right = layout.first, layout.second
        candidates = [row for row in (left, right) if row is not None]
        if not all(matches_anchor(row) for row in candidates):
            continue
        if len(candidates) != 2 or any(row.seed_mate != "R1" for row in candidates):
            symbolic.add(layout.molecule_id)
            continue
        if not (left.start <= right.start and insert_bounds[0] <= layout.implied_insert <= insert_bounds[1]):
            continue
        a, b = (raw[row.observation_id].sequence for row in (left, right))
        overlap = left.start + len(a) - right.start
        if overlap > 0 and a[-overlap:] != b[:overlap]:
            continue
        observations = {
            site: sequence[site - row.start]
            for row, sequence in ((left, a), (right, b))
            for site in LOCI if row.start <= site < row.start + len(sequence)
        }
        placed[layout.molecule_id].add(PlacementEvidence(
            (left.start, right.start), layout.implied_insert,
            "".join(observations.get(site, "?") for site in LOCI),
        ))
    return {
        pair.pair_id: MoleculeEvidence(tuple(sorted(placed[pair.pair_id])), pair.pair_id in symbolic)
        for pair in problem.observations if pair.pair_id != problem.skeleton.molecule_id
    }


def candidate_paths(molecules):
    # Only alleles fixed across all placements of a founding molecule contribute.
    alleles = [set() for _ in LOCI]
    for evidence in molecules.values():
        for index in range(len(LOCI)):
            values = {signature[index] for signature in evidence.signatures}
            if len(values) == 1:
                alleles[index].update(values - {"?"})
    return tuple("".join(bases) for bases in product(*(sorted(a) for a in alleles)))


def clause(evidence, paths):
    return frozenset(path for path in paths
                     if any(all(a == "?" or a == b for a, b in zip(signature, path))
                            for signature in evidence.signatures))


def family_key(covers):
    return tuple(sorted(covers, key=lambda cover: (len(cover), tuple(sorted(cover)))))


def extend(covers, evidence, budget=SOLVER_BUDGET):
    """Keep inclusion-minimal covers, the generators of all feasible mixtures."""
    candidates = set()
    visits = 0
    for cover in covers:
        options = (cover,) if not cover.isdisjoint(evidence) else (cover | {path} for path in sorted(evidence))
        for option in options:
            if visits == budget:
                return None
            visits += 1
            candidates.add(option)
    generators = []
    for option in family_key(candidates):
        if not any(earlier <= option for earlier in generators):
            generators.append(option)
    return tuple(generators)


def report(covers):
    if covers is None:
        return {"status": "resource_unresolved"}
    if not covers:
        return {"status": "local_universe_conflict"}
    smallest = len(covers[0])
    return {
        "status": "bounded_complete", "minimum_paths": smallest,
        "minimum_explanations": [sorted(cover) for cover in covers if len(cover) == smallest],
        "inclusion_minimal": [sorted(cover) for cover in covers],
    }


def literal_placements(pair, core, insert_bounds=INSERT_BOUNDS):
    """Independent oracle: scan all offsets and spell observed alleles directly."""
    left, right = pair.r1, reverse_complement(pair.r2)

    def offsets(sequence):
        for start in range(MIN_OVERLAP - len(sequence), len(core) - MIN_OVERLAP + 1):
            a = max(start, 0)
            b = min(start + len(sequence), len(core))
            if all(sequence[i - start] == core[i] for i in range(a, b)):
                yield start

    rows = set()
    for first, second in product(offsets(left), offsets(right)):
        if first > second or not insert_bounds[0] <= second + len(right) - first <= insert_bounds[1]:
            continue
        reads = {i: base for i, base in enumerate(left, first)}
        for i, base in enumerate(right, second):
            if i in reads and reads[i] != base:
                break
            reads[i] = base
        else:
            rows.add(PlacementEvidence((first, second), second + len(right) - first,
                                      "".join(reads.get(site, "?") for site in LOCI)))
    return rows


def exhaustive(pairs, core, paths):
    rows = {pair.pair_id: literal_placements(pair, core) for pair in pairs}
    feasible = set()
    for mask in range(1, 1 << len(paths)):
        subset = frozenset(path for index, path in enumerate(paths) if mask & (1 << index))
        for placements in rows.values():
            if placements and not any(
                all(mark == "?" or path[i] == mark for i, mark in enumerate(layout.alleles))
                for layout in placements for path in subset
            ):
                break
        else:
            feasible.add(subset)
    return rows, feasible


def encode_molecule(evidence):
    return {
        "placements": [{"starts": p.starts, "insert": p.insert, "alleles": p.alleles}
                       for p in evidence.placements],
        "signatures": sorted(evidence.signatures),
        "unresolved_frames": evidence.unresolved_frames,
    }


def evaluate(seed):
    seed_pair, stages, outside_universe = fixture(seed)
    problem = build_fragment_neighborhood(seed_pair, config=CONFIG)
    raw_rows, prior = [], {}
    covers = (frozenset(),)
    checkpoints, previous_feasible, paths = {}, None, None
    for stage, new in stages:
        problem = refine_fragment_neighborhood(problem, new)
        raw_rows.extend(new)
        projected = project(problem)
        assert projected is not None and problem.skeleton.bridge.sequence is None
        if paths is None:
            paths = candidate_paths(projected)
            assert paths == ("AA", "AC", "GA", "GC")

        assert all(projected[name] == row for name, row in prior.items())
        introduced = projected.keys() - prior.keys()
        for name in sorted(introduced):
            covers = extend(covers, clause(projected[name], paths))
            assert covers
        prior = projected

        oracle_rows, expected = exhaustive(raw_rows, seed_pair.r1, paths)
        assert all(set(row.placements) == oracle_rows[name] for name, row in projected.items()), (seed, stage)
        represented = {
            frozenset(path for index, path in enumerate(paths) if mask & (1 << index))
            for mask in range(1, 1 << len(paths))
        }
        represented = {subset for subset in represented if any(cover <= subset for cover in covers)}
        assert represented == expected, (seed, stage, represented, expected)
        assert previous_feasible is None or represented <= previous_feasible
        previous_feasible = represented

        reversed_problem = build_fragment_neighborhood(seed_pair, reversed(raw_rows), CONFIG)
        assert project(reversed_problem) == projected
        reversed_covers = (frozenset(),)
        for name in sorted(projected, reverse=True):
            reversed_covers = extend(reversed_covers, clause(projected[name], paths))
        assert covers == reversed_covers

        checkpoints[stage] = {
            **report(covers), "feasible_count": len(represented), "molecules": len(projected),
            "introduced": len(introduced),
            "constraints": {name: encode_molecule(projected[name]) for name in sorted(introduced)},
        }

    expected_steps = {
        "marginal": (2, 2, 7), "deeper": (2, 2, 7), "unanchored": (2, 2, 7),
        "ambiguous": (2, 2, 7), "linked": (2, 1, 5), "replay": (2, 1, 5), "conflict": (3, 2, 3),
    }
    for stage, (minimum, ties, total) in expected_steps.items():
        step = checkpoints[stage]
        assert (step["minimum_paths"], len(step["minimum_explanations"]), step["feasible_count"]) == (
            minimum, ties, total
        ), (seed, stage, step)
    assert checkpoints["replay"]["introduced"] == 0
    assert checkpoints["ambiguous"]["constraints"]["ambiguous"]["signatures"] == ["?C", "AC"]
    assert checkpoints["ambiguous"]["constraints"]["ambiguous"]["placements"] == [
        {"starts": (-12, 65), "insert": 109, "alleles": "AC"},
        {"starts": (23, 65), "insert": 74, "alleles": "?C"},
    ]
    assert checkpoints["linked"]["minimum_explanations"] == [["AC", "GA"]]
    assert checkpoints["linked"]["inclusion_minimal"] == [["AC", "GA"], ["AA", "AC", "GC"]]

    # This independent control supplies a known insert range for this one fragment.
    ambiguous_pair = dict(stages)["ambiguous"][0]
    narrowed = project(build_fragment_neighborhood(seed_pair, [ambiguous_pair], CONFIG),
                       insert_bounds=(105, 120))["ambiguous"]
    assert set(narrowed.placements) == literal_placements(ambiguous_pair, seed_pair.r1, (105, 120))
    assert narrowed.signatures == {"AC"}

    incompatible = project(refine_fragment_neighborhood(problem, [outside_universe]))
    assert incompatible["link_TC"].signatures == {"TC"}
    assert report(extend(covers, clause(incompatible["link_TC"], paths))) == {"status": "local_universe_conflict"}
    _, impossible = exhaustive(raw_rows + [outside_universe], seed_pair.r1, paths)
    assert not impossible
    limited = build_fragment_neighborhood(seed_pair, raw_rows, replace(CONFIG, max_joint_layouts=1))
    assert limited.status == "resource_unresolved" and project(limited) is None
    limited_search = report(extend((frozenset(),), frozenset(paths), budget=1))
    assert limited_search == {"status": "resource_unresolved"}
    return {
        "paths": paths, "stages": checkpoints,
        "controls": {
            "outside_universe": "local_universe_conflict",
            "narrowed_insert": encode_molecule(narrowed),
            "placement_budget": limited.status,
            "search_budget": limited_search["status"],
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    seeds = (9491,) if args.pilot else SEEDS
    results = {str(seed): evaluate(seed) for seed in seeds}
    print(json.dumps({"loci": LOCI, "panels": results}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
