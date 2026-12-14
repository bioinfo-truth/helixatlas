"""One entry point for bounded, exact fragment-local inference."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

from scripts.dynamic_local_deconvolution import Molecule, discover
from scripts.factorized_local_deconvolution import Constraint, compact_terms
from scripts.fragment_boundary_solver import BoundaryFit, solve_boundary
from scripts.fragment_growth_engine import Growth, GrowthConfig, Layout, grow


@dataclass(frozen=True)
class Scenario:
    layouts: tuple[Layout, ...]
    unresolved: frozenset[str]


@dataclass(frozen=True)
class LocalExplanation:
    scenario: Scenario
    constraints: tuple[Constraint, ...]
    fit: BoundaryFit


@dataclass(frozen=True)
class Inference:
    status: str
    growth: Growth
    explanations: tuple[LocalExplanation, ...] = ()
    minimum_paths: int | None = None

    def accepts_minimum(self, mixture):
        paths = tuple(mixture)
        return any(explanation.fit.minimum_paths == self.minimum_paths
                   and explanation.fit.accepts_minimum(paths) for explanation in self.explanations)


def joint_scenarios(growth, budget):
    """Only admit certificates that can coexist for every physical molecule."""
    alternatives = defaultdict(set)
    for layout, proofs in growth.proofs.items():
        alternatives[layout.molecule].update(proof.layout_choices for proof in proofs)
    front = {Scenario((), frozenset())}
    visits = 0
    for name, molecule in growth.molecules.items():
        successors = set()
        for scenario in sorted(front, key=scenario_key):
            prior = {layout.molecule: layout for layout in scenario.layouts}
            options = sorted(alternatives[name])
            if not options or molecule.symbolic:
                options += [None]
            for choice in options:
                if visits == budget:
                    return None
                visits += 1
                if choice is None:
                    if name not in prior:
                        successors.add(Scenario(scenario.layouts, scenario.unresolved | {name}))
                    continue
                selected = {layout.molecule: layout for layout in choice}
                if not selected.keys().isdisjoint(scenario.unresolved):
                    continue
                if any(key in prior and prior[key] != layout for key, layout in selected.items()):
                    continue
                successors.add(Scenario(tuple(sorted((prior | selected).values())), scenario.unresolved))
        front = successors
    return tuple(sorted(front, key=scenario_key))


def scenario_key(scenario):
    return scenario.layouts, tuple(sorted(scenario.unresolved))


def infer_local(seed, fragments, config=GrowthConfig(), scenario_budget=40_000,
                maximum_paths=4, boundary_budget=200_000):
    result = grow(seed, fragments, config)
    if result.status != "bounded_complete":
        return Inference(result.status, result)
    if not any(footprint.local for footprint in result.molecules.values()):
        return Inference("no_local_evidence", result)
    scenarios = joint_scenarios(result, scenario_budget)
    if scenarios is None:
        return Inference("resource_unresolved", result)
    if not scenarios:
        return Inference("joint_placement_unresolved", result)

    shape = discover(result.molecules)
    domains = dict(shape.sites)
    literal = {Layout(name, p.starts): p for name, row in result.molecules.items() for p in row.local}
    solved = {}
    explanations = []
    for scenario in scenarios:
        owners = defaultdict(list)
        for layout in scenario.layouts:
            terms = compact_terms(Molecule((literal[layout],), ()), domains)
            owners[terms].append(layout.molecule)
        key = tuple(sorted(owners))
        if key not in solved:
            constraints = tuple(Constraint(terms, ()) for terms in key)
            solved[key] = solve_boundary(shape, constraints, maximum_paths, boundary_budget)
        fit, status = solved[key]
        if status == "resource_unresolved":
            return Inference(status, result)
        if fit is not None:
            constraints = tuple(Constraint(terms, tuple(sorted(owners[terms]))) for terms in key)
            explanations.append(LocalExplanation(scenario, constraints, fit))
    if not explanations:
        return Inference("local_universe_conflict", result)
    minimum = min(explanation.fit.minimum_paths for explanation in explanations)
    return Inference("bounded_complete", result, tuple(explanations), minimum)
