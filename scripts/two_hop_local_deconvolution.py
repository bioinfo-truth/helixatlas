"""Audit a bounded seed → A → B paired-read extension against direct enumeration."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import asdict, dataclass, replace
from itertools import product
import json
from random import Random

from helixatlas_path.fragment_neighborhood import NeighborhoodConfig, build_fragment_neighborhood
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.dynamic_local_deconvolution import Molecule, Placement, agrees, brute_discovery, brute_fit, discover, solve

SEEDS = tuple(range(9701, 9709))
OVERLAP = 14
READ_LENGTH = 40
STARTS = range(-94, 131)
CHECK_LIMIT = 20_000
CONFIG = NeighborhoodConfig(k=11, radius=96, max_regions=1024)


@dataclass(frozen=True, order=True)
class Witness:
    parent: str
    parent_starts: tuple[int, int]
    child_starts: tuple[int, int]
    overlaps: tuple[tuple[tuple[int, int, int], ...], ...]


@dataclass(frozen=True)
class Recruitment:
    molecules: dict[str, Molecule]
    direct: dict[str, tuple[Placement, ...]]
    indirect: dict[str, tuple[Witness, ...]]
    partial: dict[str, tuple[tuple[str, tuple[int, int], int, int], ...]]


def materialize(ends, starts):
    first, second = ends
    left, right = starts
    bases = dict(enumerate(first, left))
    bases.update(enumerate(second, right))
    return Placement(starts, right + len(second) - left, tuple(sorted(bases.items())))


def admit(ends, starts, inserts):
    left, right = starts
    return (left in STARTS and right in STARTS and left <= right and right + len(ends[1]) - left in inserts
            and agrees(*ends, right - left, 0))


def overlap_coordinates(parent_ends, parent_starts, child, child_start):
    return tuple(
        (i, max(start, child_start), min(start + len(raw), child_start + len(child)))
        for i, (raw, start) in enumerate(zip(parent_ends, parent_starts, strict=True))
        if agrees(raw, child, child_start - start, OVERLAP)
    )


def propose(seed, rows, inserts, limit=CHECK_LIMIT, config=CONFIG):
    problem = build_fragment_neighborhood(seed, rows, config)
    if problem.status == "resource_unresolved":
        return None, "seed_placement"
    assert problem.skeleton.bridge.sequence is None
    observations = {pair.pair_id: pair for pair in problem.observations if pair.pair_id != seed.pair_id}
    raw = {read.observation_id: read.sequence for read in problem.reads}
    sequences = {name: (pair.r1, reverse_complement(pair.r2)) for name, pair in observations.items()}
    frames = {"R1": seed.r1, "R2": problem.skeleton.second_read.sequence}
    exact = {placement for placement in problem.placements
             if agrees(frames[placement.seed_mate], raw[placement.observation_id], placement.start, OVERLAP)}
    direct, symbolic = defaultdict(set), defaultdict(set)
    for layout in problem.joint_layouts:
        name = layout.molecule_id
        if name not in observations:
            continue
        arms = (layout.first, layout.second)
        if any(arm is not None and arm not in exact for arm in arms):
            continue
        if any(arm is not None and arm.seed_mate == "R2" for arm in arms):
            symbolic[name].add(tuple((arm.seed_mate, arm.start) if arm else ("?", 0) for arm in arms))
        elif all(arms):
            starts = tuple(arm.start for arm in arms)
            if admit(sequences[name], starts, inserts):
                direct[name].add(materialize(sequences[name], starts))

    index = defaultdict(list)
    for name, ends in sequences.items():
        for mate, raw_read in enumerate(ends):
            for offset in range(len(raw_read) - OVERLAP + 1):
                index[raw_read[offset:offset + OVERLAP]].append((name, mate, offset))
    indirect, partial = defaultdict(set), defaultdict(set)
    placements = {name: set(direct[name]) for name in sequences}
    checks = 0
    for parent, layouts in sorted(direct.items()):
        if not layouts:
            continue
        parent_ends = sequences[parent]
        for layout in sorted(layouts):
            proposed = defaultdict(set)
            matches = defaultdict(dict)
            for start, read in zip(layout.starts, parent_ends, strict=True):
                for offset in range(len(read) - OVERLAP + 1):
                    for name, mate, child_offset in index.get(read[offset:offset + OVERLAP], ()):
                        child_start = start + offset - child_offset
                        if name != parent and child_start in STARTS:
                            proposed[name, mate].add(child_start)
            for (name, mate), starts in sorted(proposed.items()):
                child = sequences[name][mate]
                for start in sorted(starts):
                    if checks == limit:
                        return None, "extension_overlap"
                    checks += 1
                    if not agrees(seed.r1, child, start, 0):
                        continue
                    if not all(agrees(raw_read, child, start - pos, 0)
                               for raw_read, pos in zip(parent_ends, layout.starts, strict=True)):
                        continue
                    spans = overlap_coordinates(parent_ends, layout.starts, child, start)
                    if spans:
                        matches[name, mate][start] = spans
                        partial[name].add((parent, layout.starts, mate, start))
            for name in sorted({name for name, _ in matches}):
                left, right = (matches[name, mate] for mate in (0, 1))
                for starts in product(left, right):
                    if checks == limit:
                        return None, "extension_overlap"
                    checks += 1
                    if admit(sequences[name], starts, inserts):
                        placements[name].add(materialize(sequences[name], starts))
                        indirect[name].add(Witness(parent, layout.starts, starts, (left[starts[0]], right[starts[1]])))
    return Recruitment(
        {name: Molecule(tuple(sorted(placements[name])), tuple(sorted(symbolic[name]))) for name in sequences},
        {name: tuple(sorted(direct[name])) for name in sequences},
        {name: tuple(sorted(indirect[name])) for name in sequences},
        {name: tuple(sorted(partial[name])) for name in sequences},
    ), None


def independent(seed, rows, inserts):
    """Compare literal bases at every offset, independently of the proposal index."""
    ends = {pair.pair_id: (pair.r1, reverse_complement(pair.r2)) for pair in rows}
    root = dict(enumerate(seed.r1))
    other = dict(enumerate(reverse_complement(seed.r2)))
    memo = {
        name: tuple({offset: dict(enumerate(read, offset)) for offset in STARTS} for read in reads)
        for name, reads in ends.items()
    }

    def common(a, b):
        keys = a.keys() & b.keys()
        return keys, all(a[i] == b[i] for i in keys)

    def paired(name, a, b):
        insert = b - a + len(ends[name][1])
        left, right = memo[name][0][a], memo[name][1][b]
        if a <= b and insert in inserts and common(left, right)[1]:
            return Placement((a, b), insert, tuple(sorted((left | right).items())))
        return None

    direct, symbolic = {}, {}
    for name, tables in memo.items():
        choices = []
        for table in tables:
            admitted = []
            for start, bases in table.items():
                for tag, frame in (("R1", root), ("R2", other)):
                    shared, exact = common(frame, bases)
                    if len(shared) >= OVERLAP and exact:
                        admitted.append((tag, start))
            choices.append(admitted or [("?", 0)])
        direct[name], symbolic[name] = set(), set()
        for left, right in product(*choices):
            if left[0] == right[0] == "R1":
                placement = paired(name, left[1], right[1])
                if placement:
                    direct[name].add(placement)
            if left[0] == "R2" or right[0] == "R2":
                symbolic[name].add((left, right))

    found = {name: tracks.copy() for name, tracks in direct.items()}
    indirect = defaultdict(set)
    partial = defaultdict(set)
    for parent, tracks in direct.items():
        for track in tracks:
            parent_bases = [memo[parent][mate][offset] for mate, offset in enumerate(track.starts)]
            for name, tables in memo.items():
                if name == parent:
                    continue
                supported = []
                for mate, table in enumerate(tables):
                    options = {}
                    for start, observed in table.items():
                        if not common(root, observed)[1]:
                            continue
                        spans = []
                        for i, parent_observed in enumerate(parent_bases):
                            shared, exact = common(parent_observed, observed)
                            if not exact:
                                break
                            if len(shared) >= OVERLAP:
                                spans.append((i, min(shared), max(shared) + 1))
                        else:
                            if spans:
                                options[start] = tuple(spans)
                                partial[name].add((parent, track.starts, mate, start))
                    supported.append(options)
                for left, right in product(*supported):
                    placement = paired(name, left, right)
                    if placement:
                        found[name].add(placement)
                        indirect[name].add(Witness(parent, track.starts, (left, right),
                                                   (supported[0][left], supported[1][right])))
    return Recruitment(
        {name: Molecule(tuple(sorted(found[name])), tuple(sorted(symbolic[name]))) for name in ends},
        {name: tuple(sorted(direct[name])) for name in ends},
        {name: tuple(sorted(indirect[name])) for name in ends},
        {name: tuple(sorted(partial[name])) for name in ends},
    )


def fixture(number):
    rng = Random(number)
    origin = 100
    bases = list(rng.choices("ACGT", k=390))
    for site in (-38, 121):
        bases[origin + site] = "A"

    def make(name, left, right, alleles="AA"):
        source = bases.copy()
        for position, base in zip((-38, 121), alleles, strict=True):
            source[origin + position] = base
        a, b = origin + left, origin + right
        return PairObservation(name, "".join(source[a:a + READ_LENGTH]),
                               reverse_complement("".join(source[b:b + READ_LENGTH])))

    seed = PairObservation("seed", "".join(bases[origin:origin + 80]),
                           reverse_complement("".join(bases[300:340])))
    anchor = make("A", -24, 64)
    marginal = (make("left_A", -46, 78), make("left_G", -46, 78, "GA"),
                make("right_A", -36, 86), make("right_C", -36, 86, "AC"))
    return seed, anchor, marginal, make("B", -46, 86, "AC"), make("gap", -69, 86, "AC")


def repeat_fixture(number):
    rng = Random(number + 100)
    core = list(rng.choices("ACGT", k=80))

    def word(size):
        return "".join(rng.choices("ACGT", k=size))

    # A 10-base repeated motif gives two placements at each end. The supplied
    # insert of 118 excludes mixing the left and right alternatives of A.
    left, right = (word(10) * 3)[:26], (word(10) * 3)[:26]
    core[:26], core[54:] = left, right
    first, second = word(14) + left, right + word(14)
    seed = PairObservation("seed", "".join(core), word(40))
    anchor = PairObservation("A", first, reverse_complement(second))
    child = PairObservation("B", word(22) + first[:18], reverse_complement(second[-18:] + word(22)))
    return seed, anchor, child


def snapshot(seed, rows, inserts, previous=None):
    placed, error = propose(seed, rows, inserts)
    assert error is None and placed == independent(seed, rows, inserts)
    shape = discover(placed.molecules)
    fit, result = solve(placed.molecules, shape, previous)
    literal = {
        name: [("R1", "R1", p.insert, dict(p.observations)) for p in molecule.local]
        + ([None] if molecule.symbolic or not molecule.local else [])
        for name, molecule in placed.molecules.items()
    }
    assert shape == brute_discovery(literal)
    feasible = set()
    if fit is not None:
        feasible = brute_fit(literal, fit.sites, fit.candidates)
        represented = set()
        for keep in product((False, True), repeat=len(fit.candidates)):
            subset = frozenset(path for path, selected in zip(fit.candidates, keep, strict=True) if selected)
            if subset and any(cover <= subset for cover in fit.covers):
                represented.add(subset)
        assert represented == feasible
    return fit, placed, {
        **result, "sites": shape.sites, "provisional_sites": shape.provisional_sites,
        "feasible_count": len(feasible), "molecules": len(placed.molecules),
        "unplaced": sorted(name for name, molecule in placed.molecules.items() if not molecule.local),
        "direct": {name: [p.starts for p in layouts] for name, layouts in placed.direct.items()},
        "placements": {name: [p.starts for p in molecule.local] for name, molecule in placed.molecules.items()},
        "overlap_witnesses": {name: [asdict(w) for w in witnesses] for name, witnesses in placed.indirect.items()
                              if witnesses},
        "unplaced_partial_anchors": {name: anchors for name, anchors in placed.partial.items()
                                     if anchors and not placed.molecules[name].local},
    }


def evaluate(number):
    seed, anchor, marginals, child, gap = fixture(number)
    inserts = range(70, 201)
    before, _, before_row = snapshot(seed, (*marginals, child), inserts)
    assert before is None and "B" in before_row["unplaced"]
    base, _, base_row = snapshot(seed, (*marginals, anchor), inserts)
    assert base is not None and base_row["minimum_explanations"] == [["AA", "GC"], ["AC", "GA"]]
    full = (*marginals, anchor, child)
    late_fit, late, late_row = snapshot(seed, full, inserts, base)
    early_fit, early, early_row = snapshot(seed, (*marginals, child, anchor), inserts, before)
    batch_fit, batch, batch_row = snapshot(seed, tuple(reversed(full)), inserts)
    assert late == early == batch and late_row == early_row == batch_row
    assert late_fit is not None and early_fit is not None and batch_fit is not None
    assert replace(late_fit, refit_constraints=0) == replace(early_fit, refit_constraints=0) == replace(
        batch_fit, refit_constraints=0)
    assert late_fit.sites == (-38, 121) and late_row["minimum_explanations"] == [["AC", "GA"]]
    assert not late.direct["B"] and [p.starts for p in late.molecules["B"].local] == [(-46, 86)]
    assert late.indirect["B"] == (Witness("A", (-24, 64), (-46, 86), (((0, -24, -6),), ((1, 86, 104),))),)
    _, replay, replay_row = snapshot(seed, full + (anchor, child) * 12, inserts, late_fit)
    assert replay == late and replay_row == late_row

    _, gapped, gap_row = snapshot(seed, (*marginals, anchor, gap), inserts, base)
    assert "gap" in gap_row["unplaced"] and not gapped.indirect["gap"]
    assert {mate for _, _, mate, _ in gapped.partial["gap"]} == {1}
    assert gap_row["minimum_explanations"] == base_row["minimum_explanations"]
    periodic_seed, periodic_anchor, periodic_child = repeat_fixture(number)
    repeat_inserts = (118, 152, 162, 172)
    _, repeated, repeat_row = snapshot(periodic_seed, (periodic_anchor, periodic_child), repeat_inserts)
    assert [row.starts for row in repeated.direct["A"]] == [(-24, 54), (-14, 64)]
    assert [row.starts for row in repeated.molecules["B"].local] == [(-46, 76), (-36, 86)]
    assert [(w.parent_starts, w.child_starts) for w in repeated.indirect["B"]] == [
        ((-24, 54), (-46, 76)), ((-14, 64), (-36, 86)),
    ]
    crossed = ((-46, 86), (-36, 76))
    child_sequences = (periodic_child.r1, reverse_complement(periodic_child.r2))
    assert all(admit(child_sequences, starts, repeat_inserts) for starts in crossed)
    repeat_row["crossed_insert_admissible_but_no_shared_parent"] = crossed
    assert repeat_row["molecules"] == 2 and not repeat_row["sites"] and repeat_row["provisional_sites"]
    _, repeat_reverse, _ = snapshot(periodic_seed, (periodic_child, periodic_anchor), repeat_inserts)
    assert repeat_reverse == repeated

    exhausted, stage = propose(seed, full, inserts, limit=1)
    assert exhausted is None and stage == "extension_overlap"
    seed_exhausted, seed_stage = propose(seed, full, inserts, config=replace(CONFIG, max_joint_layouts=1))
    assert seed_exhausted is None and seed_stage == "seed_placement"
    _, resource = solve(None, discover({}))
    assert resource["status"] == "resource_unresolved" and "minimum_explanations" not in resource
    return {
        "B_first": before_row, "A_with_marginals": base_row, "B_placed": late_row,
        "coverage_gap": gap_row, "repeat": repeat_row,
        "checks": {"same_final_all_orders": True, "molecule_replay": True, "bridge": None,
                   "seed_resource": {"status": "resource_unresolved", "stage": seed_stage},
                   "resource": {"status": "resource_unresolved", "stage": stage}},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    selected = (9691,) if args.pilot else SEEDS
    print(json.dumps({"panels": {str(seed): evaluate(seed) for seed in selected}}, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
