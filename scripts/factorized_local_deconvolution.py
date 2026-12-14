"""Keep independent observed branch choices implicit in exact local deconvolution."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
from itertools import product
import json
from math import prod
from random import Random
from time import perf_counter

from scripts.dynamic_local_deconvolution import Molecule, Placement, Shape, discover
from scripts.incremental_local_deconvolution import extend
from scripts.two_hop_local_deconvolution import fixture as raw_fixture, propose

PATH_LIMIT = 64
SOLVE_LIMIT = 4096
WIDTHS = (4, 8, 12, 16, 20)
DEPTHS = (2_000, 20_000, 200_000)

Term = tuple[tuple[int, str], ...]


@dataclass(frozen=True)
class Constraint:
    alternatives: tuple[Term, ...]
    molecules: tuple[str, ...]

    @property
    def sites(self):
        return frozenset(position for term in self.alternatives for position, _ in term)


@dataclass(frozen=True)
class Component:
    sites: tuple[int, ...]
    paths: tuple[str, ...]
    covers: tuple[frozenset[str], ...]


@dataclass(frozen=True)
class LocalFit:
    shape: Shape
    constraints: tuple[Constraint, ...]
    components: tuple[Component, ...]
    minimum_paths: int
    candidate_checks: int

    def accepts(self, mixture):
        domains = tuple(bases for _, bases in self.shape.sites)
        global_paths = tuple(mixture)
        if not global_paths or any(
            len(path) != len(domains) or any(base not in domain for base, domain in zip(path, domains))
            for path in global_paths
        ):
            return False
        columns = {site: index for index, (site, _) in enumerate(self.shape.sites)}
        for component in self.components:
            indexes = [columns[site] for site in component.sites]
            projected = {"".join(path[index] for index in indexes) for path in global_paths}
            if not any(cover <= projected for cover in component.covers):
                return False
        return True


def group_footprints(molecules):
    groups = defaultdict(list)
    for name, footprint in molecules.items():
        groups[footprint].append(name)
    return groups


def compact_terms(molecule, domains):
    if molecule.symbolic or not molecule.local:
        return ((),)
    terms = set()
    for location in molecule.local:
        values = tuple((position, base) for position, base in location.observations if position in domains)
        if all(base in domains[position] for position, base in values):
            terms.add(values)
    kept = []
    for term in sorted(terms, key=lambda row: (len(row), row)):
        observed = frozenset(term)
        if not any(earlier <= observed for earlier in kept):
            kept.append(observed)
    return tuple(sorted(tuple(sorted(term)) for term in kept))


def prepare(groups):
    shape = discover({names[0]: molecule for molecule, names in groups.items()})
    domains = dict(shape.sites)
    ownership = defaultdict(list)
    for molecule, names in groups.items():
        ownership[compact_terms(molecule, domains)].extend(names)
    constraints = tuple(Constraint(terms, tuple(sorted(names))) for terms, names in sorted(ownership.items()))
    return shape, constraints


def connected_sites(domains, constraints):
    parent = {site: site for site in domains}

    def root(site):
        while parent[site] != site:
            parent[site] = parent[parent[site]]
            site = parent[site]
        return site

    for constraint in constraints:
        roots = sorted({root(site) for site in constraint.sites})
        if roots:
            for other in roots[1:]:
                parent[other] = roots[0]

    regions = defaultdict(list)
    for site in domains:
        regions[root(site)].append(site)
    components = defaultdict(list)
    for constraint in constraints:
        if constraint.sites:
            components[root(min(constraint.sites))].append(constraint)
    return [(tuple(sites), components[key]) for key, sites in sorted(regions.items())]


def solve_components(shape, constraints, path_limit=PATH_LIMIT, search_limit=SOLVE_LIMIT):
    if any(not constraint.alternatives for constraint in constraints):
        return None, "local_universe_conflict"
    domains = dict(shape.sites)
    regions = connected_sites(domains, constraints)
    sizes = [prod(len(domains[site]) for site in sites) for sites, _ in regions]
    if any(size > path_limit for size in sizes):
        return None, "resource_unresolved"

    completed = []
    candidate_checks = 0
    for sites, local in regions:
        paths = tuple("".join(values) for values in product(*(domains[site] for site in sites)))
        columns = {site: index for index, site in enumerate(sites)}
        covers = (frozenset(),)
        for constraint in local:
            terms = tuple(tuple((columns[site], base) for site, base in term) for term in constraint.alternatives)
            allowed = frozenset(path for path in paths if any(
                all(path[column] == base for column, base in term) for term in terms
            ))
            candidate_checks += len(paths)
            covers = extend(covers, allowed, search_limit)
            if covers is None:
                return None, "resource_unresolved"
            if not covers:
                return None, "local_universe_conflict"
        completed.append(Component(sites, paths, covers))

    # Cross-component pairings are free in this model. Any valid global mixture
    # projects to at least each local minimum. A size-K mixture is attainable
    # by aligning local minimum covers and repeating smaller local states.
    minimum = max((len(component.covers[0]) for component in completed), default=1)
    return LocalFit(shape, constraints, tuple(completed), max(1, minimum), candidate_checks), "bounded_complete"


def measure(molecules):
    started = perf_counter()
    groups = group_footprints(molecules)
    indexed = perf_counter()
    shape, constraints = prepare(groups)
    prepared = perf_counter()
    fit, status = solve_components(shape, constraints) if any(group.local for group in groups) else (
        None, "no_local_evidence"
    )
    completed = perf_counter()
    assert sum(len(row.molecules) for row in constraints) == len(molecules)
    return fit, {
        "status": status, "molecules": len(molecules), "distinct_footprints": len(groups),
        "distinct_constraints": len(constraints), "sites": len(shape.sites),
        "explicit_flat_candidates": prod(len(bases) for _, bases in shape.sites),
        "components": len(fit.components) if fit else None,
        "largest_component": max((len(c.sites) for c in fit.components), default=0) if fit else None,
        "materialized_candidates": sum(len(c.paths) for c in fit.components) if fit else None,
        "candidate_checks": fit.candidate_checks if fit else None,
        "minimum_paths": fit.minimum_paths if fit else None,
        "index_seconds": indexed - started, "projection_seconds": prepared - indexed,
        "solve_seconds": completed - prepared,
    }


def footprint(*alternatives):
    return Molecule(tuple(Placement((0, 0), 32, tuple(sorted(bases.items()))) for bases in alternatives), ())


def synthetic(width, depth, structure):
    # In this scaling arm the inputs are already positioned literal evidence.
    # Independent IDs repeat exact footprints while alternate support stays fixed.
    states = {f"{i}_site_{base}": footprint({i: base}) for i in range(width) for base in "AG"}
    step = 1 if structure == "chain" else 2
    if structure != "independent":
        states.update({f"{i}_link": footprint({i: "A", i + 1: "A"}) for i in range(0, width - 1, step)})
    primary = tuple(states[f"{i}_site_A"] for i in range(width))
    states.update({f"depth_{i:06}": primary[i % width] for i in range(depth - len(states))})
    return states


def exhaustive(molecules, fit):
    """Direct full-mixture enumeration, independent of grouping and antichains."""
    sites = tuple(position for position, _ in fit.shape.sites)
    global_paths = tuple("".join(values) for values in product(*(bases for _, bases in fit.shape.sites)))
    row_masks = set()
    for molecule in molecules.values():
        mask = 0
        for index, path in enumerate(global_paths):
            spelling = dict(zip(sites, path, strict=True))
            if molecule.symbolic or not molecule.local or any(
                all(site not in spelling or spelling[site] == base for site, base in row.observations)
                for row in molecule.local
            ):
                mask |= 1 << index
        row_masks.add(mask)
    smallest = len(global_paths) + 1
    feasible = 0
    for mask in range(1, 1 << len(global_paths)):
        literal = all(mask & allowed for allowed in row_masks)
        selected = tuple(path for i, path in enumerate(global_paths) if mask & (1 << i))
        assert fit.accepts(selected) == literal
        if literal:
            feasible += 1
            smallest = min(smallest, len(selected))
    assert fit.minimum_paths == smallest
    return (1 << len(global_paths)) - 1, feasible


def oracle_cases():
    cases = {name: synthetic(4, 16, name) for name in ("independent", "pairs", "chain")}
    cases["alternative_placements"] = synthetic(3, 10, "independent") | {
        "one_molecule_two_placements": footprint({0: "A"}, {1: "G"}),
    }
    cases["neutral_alternative"] = synthetic(3, 10, "independent") | {
        "unconstrained_or_link": footprint({}, {0: "A", 1: "G"}),
    }
    cases["different_local_minima"] = synthetic(3, 10, "independent") | {
        "linked_AA": footprint({0: "A", 1: "A"}), "linked_AG": footprint({0: "A", 1: "G"}),
    }
    rng = Random(9178)
    for i in range(16):
        rows = synthetic(3, 8, "independent")
        for j in range(4):
            alternatives = [{site: rng.choice("AG") for site in rng.sample(range(3), rng.randrange(1, 4))}
                            for _ in range(rng.randint(1, 3))]
            rows[f"extra_{j}"] = footprint(*alternatives)
        cases[f"random_{i:02}"] = rows

    for seed in (9801, 9802, 9803):
        pair, anchor, background, child, gap = raw_fixture(seed)
        for label, support in (("before", ()), ("linked", (child,)), ("gap", (gap,))):
            observed, reason = propose(pair, (anchor, *background, *support), range(70, 201))
            assert reason is None
            cases[f"paired_reads_{seed}_{label}"] = observed.molecules
    out = {}
    for name, molecules in cases.items():
        fit, record = measure(molecules)
        assert fit is not None
        total, feasible = exhaustive(molecules, fit)
        out[name] = {**{k: v for k, v in record.items() if not k.endswith("_seconds")},
                     "oracle_combinations": total, "feasible_combinations": feasible}
    assert out["alternative_placements"]["components"] == 2
    assert out["neutral_alternative"]["components"] == 3
    assert out["different_local_minima"]["minimum_paths"] == 3
    for seed in (9801, 9802, 9803):
        before, after, gap = (out[f"paired_reads_{seed}_{label}"] for label in ("before", "linked", "gap"))
        assert before["components"] == gap["components"] == 2 and after["components"] == 1
        assert (before["feasible_combinations"], after["feasible_combinations"], gap["feasible_combinations"]) == (7, 5, 7)
    return out


def run(pilot=False):
    depths = (DEPTHS[0],) if pilot else DEPTHS
    widths = WIDTHS[:2] if pilot else WIDTHS
    depth_rows = []
    for depth in depths:
        fit, row = measure(synthetic(20, depth, "pairs"))
        assert fit is not None
        assert (row["components"], row["candidate_checks"], row["materialized_candidates"]) == (10, 200, 40)
        assert fit.accepts(("A" * 20, "G" * 20)) and fit.accepts(("AAGG" * 5, "GGAA" * 5))
        assert not fit.accepts(("A" * 20,)) and not fit.accepts(("AG" * 10, "GA" * 10))
        depth_rows.append(row)
    growth = {}
    for topology in ("independent", "pairs", "chain"):
        rows = [measure(synthetic(width, 2_000, topology))[1] for width in widths]
        growth[topology] = rows
        for width, row in zip(widths, rows, strict=True):
            if topology in ("independent", "pairs"):
                assert row["status"] == "bounded_complete" and row["materialized_candidates"] == 2 * width
            elif width >= 8:
                assert row["status"] == "resource_unresolved" and row["materialized_candidates"] is None
    return {"depth": depth_rows, "structure": growth, "oracle": oracle_cases()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.pilot), sort_keys=True, indent=2))
