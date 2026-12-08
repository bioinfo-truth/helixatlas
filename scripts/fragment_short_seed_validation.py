"""Audit local trajectory growth from an ordinary fixed-length paired seed."""

from __future__ import annotations

import argparse
from collections import Counter, deque
from dataclasses import replace
from itertools import chain, combinations, product
import json
from random import Random

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_allocation import infer_allocations
from scripts.fragment_engine_validation import proof_audit
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_occurrence import infer_occurrences


SEEDS = (12001, 12002, 12003, 12004, 12005, 12006)
DEPTHS = (2_000, 20_000, 200_000)
FORKS = (1, 2, 3, 5)
CONFIG = GrowthConfig(minimum_insert=46, maximum_insert=94, allowed_inserts=(46, 84, 94),
                      minimum_start=-260, maximum_start=40, maximum_hops=12)


def panel(number, forks):
    rng = Random(number)
    origin = 290
    bases = rng.choices("ACGT", k=650)
    sites = tuple(-8 - 48 * index for index in range(forks))
    for site in sites:
        bases[origin + site] = "A"

    def pair(name, left, right, changes=()):
        strand = bases.copy()
        for site, allele in changes:
            strand[origin + site] = allele
        a, b = origin + left, origin + right
        return PairObservation(name, "".join(strand[a:a + 40]), reverse_complement("".join(strand[b:b + 40])))

    seed = pair("seed", 0, 44)
    probes = tuple(pair(f"{allele}_{index}_{slot}", site - 18 + slot, site - 12 + slot, ((site, allele),))
                   for index, site in enumerate(sites) for allele in "AG" for slot in range(4))
    joining = tuple(pair(f"join_{index}", site - 42, site + 2) for index, site in enumerate(sites[:-1]))
    linkage = pair("link", sites[0] - 66, sites[0] - 12) if forks > 1 else None
    gap = PairObservation("gap", probes[-1].r1, "".join(rng.choices("ACGT", k=40)))
    return seed, probes + joining, linkage, gap, tuple(sorted(sites))


def brute_worlds(seed, rows):
    """Enumerate literal relative overlaps, then assign physical pairs and grow each world."""
    def arms(pair):
        return pair.r1, pair.r2.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    def place(raw, start):
        return dict(enumerate(raw, start))

    def literal_overlap(a, b):
        common = a.keys() & b.keys()
        return len(common), all(a[i] == b[i] for i in common)

    pairs = {row.pair_id: arms(row) for row in rows}
    reads = set(raw for pair in pairs.values() for raw in pair)
    root = place(seed.r1, 0)
    width = 40 - CONFIG.overlap
    assert all(not any(literal_overlap(place(arms(seed)[1], 0), place(raw, delta))[1]
                       for delta in range(-width, width + 1)) for raw in reads)
    offsets = {(a, b): tuple(delta for delta in range(-width, width + 1)
                             if literal_overlap(place(a, 0), place(b, delta))[1])
               for a in reads | {seed.r1} for b in reads}
    frontier = deque(((seed.r1, 0),))
    starts = {raw: set() for raw in reads}
    while frontier:
        prior, origin = frontier.popleft()
        for raw in reads:
            for delta in offsets[prior, raw]:
                start = origin + delta
                if (CONFIG.minimum_start <= start <= CONFIG.maximum_start and start not in starts[raw]
                        and literal_overlap(root, place(raw, start))[1]):
                    starts[raw].add(start)
                    frontier.append((raw, start))

    domains = {name: tuple((a, b) for a, b in product(starts[left], starts[right])
                           if b + 40 - a in CONFIG.allowed_inserts
                           and literal_overlap(place(left, a), place(right, b))[1])
               for name, (left, right) in pairs.items()}
    # Permit a subset temporarily to learn which placements have a rooted proof.
    # A molecule with any proof is then required in every complete explanation.
    reached = set()
    proved = set()
    for assignments in product(*((None, *domain) for domain in domains.values())):
        world = tuple(sorted((name, layout) for name, layout in zip(domains, assignments, strict=True)
                             if layout is not None))
        located = {name: tuple(place(raw, start) for raw, start in zip(pairs[name], layout, strict=True))
                   for name, layout in world}
        known = set()
        for _ in range(CONFIG.maximum_hops):
            grown = set()
            for name, ends in located.items():
                if name in known:
                    continue
                parents = [(root,)]
                parents.extend(located[p] for p in known if all(literal_overlap(a, b)[1]
                               for a, b in product(ends, located[p])))
                if all(any(literal_overlap(arm, end)[0] >= CONFIG.overlap
                           and literal_overlap(arm, end)[1] for parent in parents for arm in parent)
                       for end in ends):
                    grown.add(name)
            if not grown:
                break
            known.update(grown)
        if len(known) == len(located):
            reached.add(world)
            proved.update(world)
    names = {name for name, _ in proved}
    complete = {world for world in reached if len(world) == len(names)}

    footprints = {(name, layout): place(pairs[name][0], layout[0]) | place(pairs[name][1], layout[1])
                  for name, layout in proved}
    observations = {}
    for actual in footprints.values():
        for pos, base in actual.items():
            observations.setdefault(pos, set()).add(base)
    sites = tuple(sorted(pos for pos, alleles in observations.items() if len(alleles) > 1))
    paths = tuple("".join(parts) for parts in product(*(sorted(observations[pos]) for pos in sites)))
    minima = {}
    for world in complete:
        for count in range(1, len(paths) + 1):
            fits = {mixture for mixture in combinations(paths, count) if all(
                any(all(actual.get(pos, base) == base for pos, base in zip(sites, path, strict=True))
                    for path in mixture) for actual in (footprints[key] for key in world))}
            if fits:
                minima[world] = fits
                break
    return sites, paths, proved, minima


def audit(seed, rows, outcome):
    sites, paths, proved, exact = brute_worlds(seed, rows)
    got = outcome.inference
    assert got.status == "bounded_complete"
    found = {(name, layout.starts) for layout in got.growth.proofs for name in outcome.owners[layout.molecule]}
    assert found == proved
    fits = {}
    for explanation in got.explanations:
        world = tuple(sorted((name, layout.starts) for layout in explanation.scenario.layouts
                             for name in outcome.owners[layout.molecule]))
        assert world not in fits and explanation.fit.sites == sites
        fits[world] = {mixture for mixture in combinations(paths, explanation.fit.minimum_paths)
                       if explanation.fit.accepts_minimum(mixture)}
    assert fits == exact
    proof_audit(got.growth, seed, CONFIG)
    return set().union(*fits.values())


def small(number):
    seed, prototypes, link, gap, sites = panel(number, 2)
    rows = tuple(row for row in prototypes if row.pair_id.endswith("_0")) + (gap,)
    baseline = infer_occurrences(seed, rows, CONFIG)
    refined = infer_occurrences(seed, (*rows, link), CONFIG)
    assert audit(seed, rows, baseline) == {("AA", "GG"), ("AG", "GA")}
    assert audit(seed, (*rows, link), refined) == {("AA", "GG")}
    assert all(len(r.r1) == len(r.r2) == 40 for r in (seed, *rows, link))
    # The validating link uses existing coordinates and contributes no new bases.
    def atoms(fit):
        return {base for molecule in fit.inference.growth.molecules.values()
                for layout in molecule.local for base in layout.observations}
    assert atoms(baseline) == atoms(refined)
    exact = baseline.inference.growth
    deep = {layout.molecule: min(p.depth for p in proofs) for layout, proofs in exact.proofs.items()}
    assert deep["G_1_0"] == deep["A_1_0"] == 3
    assert exact.bridge is None and exact.partial["gap"] == ((0, sites[0] - 15),)
    assert not exact.molecules["gap"].local
    replay = infer_occurrences(seed, (*reversed(rows), rows[0]), CONFIG)
    assert replay.owners == baseline.owners and replay.inference == baseline.inference
    cut = infer_occurrences(seed, tuple(row for row in rows if row.pair_id != "join_0"), CONFIG)
    assert all(not cut.inference.growth.molecules[name].local for name in ("A_1_0", "G_1_0"))
    for limited in (infer_occurrences(seed, rows, replace(CONFIG, maximum_hops=2)),
                    infer_occurrences(seed, rows, replace(CONFIG, budget=1)),
                    infer_occurrences(seed, rows, CONFIG, boundary_budget=1)):
        assert limited.inference.status == "resource_unresolved" and not limited.inference.explanations
    assert infer_allocations(seed, rows, CONFIG).status == "conditional_scope_unresolved"
    return {"minimum_path_combinations_before": [["AA", "GG"], ["AG", "GA"]],
            "minimum_path_combinations_after": [["AA", "GG"]], "sites": sites,
            "far_rare_proof_depth": deep["G_1_0"], "unresolved_gap": exact.partial["gap"],
            "replay_and_order": True, "unobserved_bridge": exact.bridge, "resource_cases": 3}


def scaled(number, forks, count, linked=False):
    seed, prototypes, link, _, sites = panel(number, forks)
    main = tuple(row for row in prototypes if row.pair_id.startswith("A_"))
    sparse = tuple(row for row in prototypes if row.pair_id.startswith("G_"))
    fixed = tuple(row for row in prototypes if row.pair_id.startswith("join_"))
    if linked:
        fixed += (link,)
    dense_count = count - len(sparse) - len(fixed)
    rows = (replace(main[i % len(main)], pair_id=f"main_{i:06}") for i in range(dense_count))
    result = infer_occurrences(seed, chain(rows, fixed, sparse), CONFIG)
    fit = result.inference
    assert fit.status == "bounded_complete" and len(fit.explanations) == 1 and not result.ambiguous
    current = fit.explanations[0].fit
    assert current.sites == sites and current.minimum_paths == 2
    assert current.ordered_histories == 2 ** (forks - int(linked))
    assert fit.accepts_minimum(("A" * forks, "G" * forks))
    owners = Counter()
    for representative, members in result.owners.items():
        assert representative in fit.growth.molecules and len(fit.growth.molecules[representative].local) == 1
        owners.update({representative.split("_")[0]: len(members)})
    assert sum(owners.values()) == count and owners["G"] == len(sparse)
    assert all(result.owners[row.pair_id] == (row.pair_id,) for row in (*sparse, *fixed))
    for index in range(len(main)):
        assert result.owners[f"main_{index:06}"] == tuple(
            f"main_{i:06}" for i in range(index, dense_count, len(main)))
    return {"molecules": count, "rare_molecules": owners["G"], "forks": forks, "linked": linked,
            "sequence_groups": len(result.owners), "overlap_checks": result.overlap_checks,
            "recognition_operations": fit.growth.operations, "expanded_layouts": result.expanded_layouts,
            "joint_transitions": current.transitions_checked, "peak_proof_depth": max(
                min(p.depth for p in proofs) for proofs in fit.growth.proofs.values()),
            "minimum_combinations": current.ordered_histories // 2, "index_seconds": result.index_seconds,
            "recognize_seconds": result.recognize_seconds, "solve_seconds": result.solve_seconds}


def run(pilot):
    seeds = (11991,) if pilot else SEEDS
    small_rows = {str(seed): small(seed) for seed in seeds}
    depths = [scaled(seeds[0], 2, n, linked) for linked in (False, True) for n in (DEPTHS[:1] if pilot else DEPTHS)]
    for linked in (False, True):
        keys = ("rare_molecules", "sequence_groups", "overlap_checks", "recognition_operations", "joint_transitions")
        assert len({tuple(row[k] for k in keys) for row in depths if row["linked"] == linked}) == 1
    return {"small": small_rows, "depth": depths,
            "structure": [scaled(seeds[-1], n, 2_000) for n in (FORKS[:2] if pilot else FORKS)]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), sort_keys=True, indent=2))
