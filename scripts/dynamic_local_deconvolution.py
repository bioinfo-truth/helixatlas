"""Discover fragment-relative branches and refit their exact paired-read mixtures."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import product
import json
import math

from helixatlas_path.fragment_neighborhood import build_fragment_neighborhood, refine_fragment_neighborhood
from pilot import reverse_complement
from scripts.incremental_local_deconvolution import (
    CONFIG,
    INSERT_BOUNDS,
    LOCI as FIXTURE_LOCI,
    MIN_OVERLAP,
    SOLVER_BUDGET,
    extend,
    fixture,
    report,
)

SEEDS = tuple(range(9601, 9609))
PATH_LIMIT = 16


@dataclass(frozen=True, order=True)
class Placement:
    starts: tuple[int, int]
    insert: int
    observations: tuple[tuple[int, str], ...]


@dataclass(frozen=True)
class Molecule:
    local: tuple[Placement, ...]
    symbolic: tuple[tuple[tuple[str, int], ...], ...]

    def signatures(self, sites):
        signatures = set()
        for layout in self.local:
            bases = dict(layout.observations)
            signatures.add("".join(bases.get(site, "?") for site in sites))
        if self.symbolic or not signatures:
            signatures.add("?" * len(sites))
        return tuple(sorted(signatures))


@dataclass(frozen=True)
class Shape:
    sites: tuple[tuple[int, tuple[str, ...]], ...]
    provisional_sites: tuple[int, ...]


@dataclass(frozen=True)
class Fit:
    sites: tuple[int, ...]
    candidates: tuple[str, ...]
    signatures: dict[str, tuple[str, ...]]
    covers: tuple[frozenset[str], ...]
    refit_constraints: int


def agrees(reference, shifted, offset, minimum):
    start = max(0, offset)
    end = min(len(reference), offset + len(shifted))
    if end <= start:
        return minimum == 0
    return end - start >= minimum and reference[start:end] == shifted[start - offset:end - offset]


def footprints(problem):
    """Keep literal bases with their entire paired layout in the seed R1 frame."""
    if problem.status == "resource_unresolved":
        return None
    raw = {read.observation_id: read.sequence for read in problem.reads}
    frames = {read.mate: read.sequence for read in
              (problem.skeleton.first_read, problem.skeleton.second_read)}
    exact = {
        row for row in problem.placements
        if agrees(frames[row.seed_mate], raw[row.observation_id], row.start, MIN_OVERLAP)
    }
    local, symbolic = defaultdict(set), defaultdict(set)
    for layout in problem.joint_layouts:
        name = layout.molecule_id
        if name == problem.skeleton.molecule_id:
            continue
        ends = (layout.first, layout.second)
        if any(end is not None and end not in exact for end in ends):
            continue
        if any(end is None or end.seed_mate != "R1" for end in ends):
            symbolic[name].add(tuple((end.seed_mate, end.start) if end is not None
                                     else ("?", 0) for end in ends))
            continue
        left, right = ends
        if left.start > right.start or not INSERT_BOUNDS[0] <= layout.implied_insert <= INSERT_BOUNDS[1]:
            continue
        first, second = (raw[side.observation_id] for side in ends)
        if not agrees(first, second, right.start - left.start, 0):
            continue
        bases = dict(enumerate(first, left.start))
        bases.update(enumerate(second, right.start))
        local[name].add(Placement((left.start, right.start), layout.implied_insert, tuple(sorted(bases.items()))))
    return {
        pair.pair_id: Molecule(tuple(sorted(local[pair.pair_id])), tuple(sorted(symbolic[pair.pair_id])))
        for pair in problem.observations if pair.pair_id != problem.skeleton.molecule_id
    }


def discover(molecules):
    certain, possible = defaultdict(set), defaultdict(set)
    for molecule in molecules.values():
        shared = set(molecule.local[0].observations) if molecule.local and not molecule.symbolic else set()
        for placement in molecule.local:
            shared.intersection_update(placement.observations)
            for position, base in placement.observations:
                possible[position].add(base)
        for position, base in shared:
            certain[position].add(base)
    sites = tuple((position, tuple(sorted(bases))) for position, bases in sorted(possible.items())
                  if len(certain[position]) > 1)
    provisional = tuple(position for position, bases in sorted(possible.items())
                        if len(bases) > 1 and len(certain[position]) < 2)
    return Shape(sites, provisional)


def solve(molecules, shape, previous=None, path_limit=PATH_LIMIT, search_budget=SOLVER_BUDGET):
    if molecules is None:
        return None, {"status": "resource_unresolved", "resource_stage": "placements"}
    if not any(molecule.local for molecule in molecules.values()):
        return None, {"status": "no_local_evidence"}
    if math.prod(len(bases) for _, bases in shape.sites) > path_limit:
        return None, {"status": "resource_unresolved", "resource_stage": "candidate_paths"}
    sites = tuple(position for position, _ in shape.sites)
    candidates = tuple("".join(path) for path in product(*(bases for _, bases in shape.sites)))
    projected = {name: row.signatures(sites) for name, row in molecules.items()}
    reuse = (
        previous is not None and (previous.sites, previous.candidates) == (sites, candidates)
        and all(projected.get(name) == alternatives for name, alternatives in previous.signatures.items())
    )
    covers = previous.covers if reuse else (frozenset(),)
    changed = projected.keys() - previous.signatures.keys() if reuse else projected.keys()
    for name in sorted(changed):
        alternatives = projected[name]
        allowed = frozenset(path for path in candidates if any(
            all(observed == "?" or observed == actual for observed, actual in zip(alternative, path, strict=True))
            for alternative in alternatives
        ))
        covers = extend(covers, allowed, search_budget)
        if covers is None:
            return None, {"status": "resource_unresolved", "resource_stage": "cover_search"}
    fit = Fit(sites, candidates, projected, covers, len(changed))
    return fit, report(covers)


def brute_layouts(seed, rows):
    """Direct placement oracle with no k-mer index or projected assumptions."""
    frames = {"R1": seed.r1, "R2": reverse_complement(seed.r2)}

    def locate(raw):
        choices = []
        for tag, frame in frames.items():
            observed = dict(enumerate(frame))
            for offset in range(MIN_OVERLAP - len(raw), len(frame) - MIN_OVERLAP + 1):
                placed = dict(enumerate(raw, offset))
                overlap = observed.keys() & placed.keys()
                if len(overlap) >= MIN_OVERLAP and all(observed[i] == placed[i] for i in overlap):
                    choices.append((tag, offset, placed))
        return choices or [("?", 0, {})]

    outcomes = {}
    for row in {pair.pair_id: pair for pair in rows}.values():
        alternatives = []
        for left, right in product(locate(row.r1), locate(reverse_complement(row.r2))):
            if left[0] != "R1" or right[0] != "R1":
                alternatives.append((left[:2], right[:2], None, {}))
                continue
            distance = right[1] - left[1] + len(row.r2)
            if left[1] <= right[1] and INSERT_BOUNDS[0] <= distance <= INSERT_BOUNDS[1]:
                if all(left[2][i] == right[2][i] for i in left[2].keys() & right[2].keys()):
                    alternatives.append((left[:2], right[:2], distance, left[2] | right[2]))
        outcomes[row.pair_id] = alternatives or [None]
    return outcomes


def brute_discovery(layouts):
    coordinates = {i for alternatives in layouts.values() for row in alternatives if row for i in row[3]}
    all_sites, provisional = [], []
    for i in sorted(coordinates):
        required, supported = set(), set()
        for alternatives in layouts.values():
            emissions = {entry[3].get(i) if entry else None for entry in alternatives}
            supported.update(emissions - {None})
            if len(emissions) == 1 and None not in emissions:
                required.update(emissions)
        if len(required) >= 2:
            all_sites.append((i, tuple(sorted(supported))))
        elif len(supported) >= 2:
            provisional.append(i)
    return Shape(tuple(all_sites), tuple(provisional))


def brute_fit(layouts, sites, paths):
    """Enumerate every nonempty combination and test each raw physical pair."""
    feasible = set()
    state_tables = {path: dict(zip(sites, path, strict=True)) for path in paths}
    for mask in range(1, 1 << len(paths)):
        subset = frozenset(path for index, path in enumerate(paths) if mask & (1 << index))
        for alternatives in layouts.values():
            if not any(entry is None or entry[2] is None or any(
                all(entry[3][i] == base for i, base in state_tables[path].items() if i in entry[3])
                for path in subset
            ) for entry in alternatives):
                break
        else:
            feasible.add(subset)
    return feasible


def audit(molecules, shape, fit, oracle):
    assert shape == brute_discovery(oracle)
    for name, molecule in molecules.items():
        alternatives = oracle[name]
        literal = {(entry[0][1], entry[1][1], entry[2], tuple(sorted(entry[3].items())))
                   for entry in alternatives if entry and entry[2] is not None}
        assert {(p.starts[0], p.starts[1], p.insert, p.observations) for p in molecule.local} == literal
        symbolic = {(entry[0], entry[1]) for entry in alternatives if entry and entry[2] is None}
        # JointLayout has a None slot only if no k-mer hit existed at all. An
        # invalid seed overlap can yield the same neutral outcome via no layouts.
        assert set(molecule.symbolic) <= symbolic
        if molecule.local:
            assert set(molecule.symbolic) == symbolic
    expected = brute_fit(oracle, fit.sites, fit.candidates)
    represented = set()
    for keep in product((False, True), repeat=len(fit.candidates)):
        choice = frozenset(path for path, present in zip(fit.candidates, keep, strict=True) if present)
        if choice and any(necessary <= choice for necessary in fit.covers):
            represented.add(choice)
    assert represented == expected
    return len(expected)


def develop(seed, batches):
    neighborhood = build_fragment_neighborhood(seed, config=CONFIG)
    received, result = [], {}
    previous = None
    for name, new_reads in batches:
        neighborhood = refine_fragment_neighborhood(neighborhood, new_reads)
        received.extend(new_reads)
        molecules = footprints(neighborhood)
        assert molecules is not None and neighborhood.skeleton.bridge.sequence is None
        shape = discover(molecules)
        fit, summary = solve(molecules, shape, previous)
        assert fit is not None
        feasible_count = audit(molecules, shape, fit, brute_layouts(seed, received))
        result[name] = {
            **summary,
            "sites": shape.sites, "provisional_sites": shape.provisional_sites,
            "paths": fit.candidates, "refit_constraints": fit.refit_constraints,
            "feasible_count": feasible_count, "molecules": len(molecules),
            "unplaced": sorted(name for name, molecule in molecules.items() if not molecule.local),
            "selected_molecules": {
                name: {"signatures": fit.signatures[name], "starts": tuple(p.starts for p in molecules[name].local)}
                for name in ("ambiguous", "link_AA", "link_AC", "link_TC") if name in molecules
            },
        }
        previous = fit
    return result, previous, molecules, shape


def shifted_fixture(number):
    seed, stages, novel = fixture(number)
    trim = 1 + number % 4
    # Only the seed coordinate frame moves. The same literal pairs must be re-anchored.
    return replace(seed, r1=seed.r1[trim:]), dict(stages), novel, tuple(site - trim for site in FIXTURE_LOCI)


def evaluate(number):
    seed, stages, novel, coordinates = shifted_fixture(number)
    left_a, left_g, right_a, right_c = stages["marginal"]
    padding = stages["deeper"] + stages["unanchored"]
    ordinary = [row for batch in stages.values() for row in batch]
    late_batches = (
        ("marginal", stages["marginal"]), ("padding", padding),
        ("ambiguous", stages["ambiguous"]), ("linked", stages["linked"]),
        ("conflict", stages["conflict"] + stages["replay"]), ("new_allele", (novel,)),
    )
    early_batches = (
        ("new_allele", (novel,)), ("ambiguous", stages["ambiguous"]),
        ("marginal", stages["marginal"]), ("linked", stages["linked"]),
        ("padding", padding), ("conflict", stages["conflict"] + stages["replay"]),
    )
    grew_batches = (
        ("one_site", (left_a, left_g, right_a) + stages["conflict"]),
        ("new_site", (right_c,)), ("linked", stages["linked"]),
        ("new_allele", (novel,)), ("rest", padding + stages["ambiguous"] + stages["replay"]),
    )
    assert set(ordinary + [novel]) == {row for _, batch in grew_batches for row in batch}
    late, final, molecules, shape = develop(seed, late_batches)
    early, early_fit, early_molecules, _ = develop(seed, early_batches)
    grows, grow_fit, grow_molecules, _ = develop(seed, grew_batches)
    batch, batch_fit, batch_molecules, _ = develop(seed, (("all", tuple(reversed(ordinary + [novel]))),))
    assert molecules == early_molecules == grow_molecules == batch_molecules
    assert replace(final, refit_constraints=0) == replace(early_fit, refit_constraints=0) == replace(
        grow_fit, refit_constraints=0) == replace(batch_fit, refit_constraints=0)
    assert final.sites == coordinates and final.candidates == ("AA", "AC", "GA", "GC", "TA", "TC")
    assert late["marginal"]["minimum_paths"] == 2
    assert late["ambiguous"]["minimum_explanations"] == late["marginal"]["minimum_explanations"]
    assert late["ambiguous"]["selected_molecules"]["ambiguous"]["signatures"] == ("?C", "AC")
    assert late["linked"]["minimum_explanations"] == [["AC", "GA"]]
    assert late["conflict"]["minimum_paths"] == 3
    assert late["new_allele"]["minimum_explanations"] == [["AA", "AC", "GA", "TC"], ["AA", "AC", "GC", "TC"]]
    assert late["new_allele"]["refit_constraints"] == late["new_allele"]["molecules"]
    assert "unanchored" in late["new_allele"]["unplaced"]
    assert early["new_allele"]["sites"] == ()
    assert grows["one_site"]["sites"] == ((coordinates[0], ("A", "G")),)
    assert grows["one_site"]["selected_molecules"]["link_AA"]["signatures"] == ("A",)
    assert grows["new_site"]["selected_molecules"]["link_AA"]["signatures"] == ("AA",)
    assert grows["new_site"]["minimum_explanations"] == [["AA", "GC"]]
    assert grows["new_site"]["refit_constraints"] == grows["new_site"]["molecules"]

    locked_shape = Shape(((coordinates[0], ("A", "G")), (coordinates[1], ("A", "C"))), ())
    _, locked = solve(molecules, locked_shape)
    assert locked == {"status": "local_universe_conflict"}
    pending, _, _, pending_shape = develop(seed, (
        ("ambiguous_only", (left_g, right_c) + stages["ambiguous"]),
    ))
    assert pending_shape == Shape((), (coordinates[0],))
    assert pending["ambiguous_only"]["selected_molecules"]["ambiguous"]["signatures"] == ("",)
    assert len(pending["ambiguous_only"]["selected_molecules"]["ambiguous"]["starts"]) == 2

    limited = build_fragment_neighborhood(seed, ordinary, replace(CONFIG, max_joint_layouts=1))
    _, placement_limit = solve(footprints(limited), shape)
    _, candidate_limit = solve(molecules, shape, path_limit=3)
    _, search_limit = solve(molecules, shape, search_budget=1)
    assert [control["resource_stage"] for control in (placement_limit, candidate_limit, search_limit)] == [
        "placements", "candidate_paths", "cover_search"
    ]
    assert all(set(control) == {"status", "resource_stage"} and control["status"] == "resource_unresolved"
               for control in (placement_limit, candidate_limit, search_limit))
    unplaced_only = build_fragment_neighborhood(seed, stages["unanchored"], CONFIG)
    neutral = footprints(unplaced_only)
    _, no_evidence = solve(neutral, discover(neutral))
    assert no_evidence == {"status": "no_local_evidence"}
    return {
        "late": late, "early": early, "new_site": grows, "batch": batch, "ambiguous_control": pending,
        "controls": {
            "fixed_paths": locked, "placements": placement_limit, "candidates": candidate_limit,
            "search": search_limit, "unplaced": no_evidence, "bridge": None,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    seeds = (9591,) if args.pilot else SEEDS
    print(json.dumps({"panels": {str(seed): evaluate(seed) for seed in seeds}}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
