"""Exact count queries on independently witnessed local fragment layouts."""

from __future__ import annotations

from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass

from scripts.dynamic_local_deconvolution import Shape
from scripts.factorized_local_deconvolution import Constraint, Term, group_footprints, prepare
from scripts.fragment_boundary_solver import BoundaryFit, solve_boundary
from scripts.fragment_growth_engine import Layout
from scripts.fragment_inference_engine import Inference, LocalExplanation, Scenario


@dataclass(frozen=True)
class OccurrenceCapacity:
    shape: Shape
    fit: BoundaryFit
    terms: dict[str, dict[tuple[int, int], Term]]
    owners: dict[str, tuple[str, ...]]
    constraints: tuple[Constraint, ...]


@dataclass(frozen=True)
class CountDecision:
    status: str
    boundary_transitions: int = 0


def fit_capacity(growth, owners, boundary_budget, *, path_state="columns", boundary_solver=solve_boundary):
    """Fit one path constraint per certified layout group."""
    if not growth.proofs:
        return Inference("no_local_evidence", growth), None
    placed = {name: molecule for name, molecule in growth.molecules.items() if molecule.local}
    shape, constraints = prepare(group_footprints(placed))
    domains = dict(shape.sites)
    terms = {
        name: {layout.starts: tuple(atom for atom in layout.observations if atom[0] in domains)
               for layout in molecule.local}
        for name, molecule in placed.items()
    }
    fit, status = boundary_solver(shape, constraints, budget=boundary_budget, state_mode=path_state)
    if fit is None:
        return Inference(status, growth), None
    fixed = tuple(Layout(name, next(iter(options))) for name, options in terms.items() if len(options) == 1)
    scenario = Scenario(fixed, frozenset(growth.molecules.keys() - terms.keys()))
    local = Inference(status, growth, (LocalExplanation(scenario, constraints, fit),), fit.minimum_paths)
    return local, OccurrenceCapacity(shape, fit, terms, owners, constraints)


def _starts(raw):
    starts = tuple(raw)
    if len(starts) != 2 or any(type(start) is not int for start in starts):
        raise ValueError("layout must have two integer starts")
    return starts


def check_capacity(capacity, *, counts=(), pins=(), paths=None, budget=200_000):
    """Check exact counts for selected group-layout pairs and optional physical placements."""
    if type(budget) is not int or budget < 1:
        raise ValueError("positive count query budget required")
    totals = defaultdict(dict)
    for name, layout, amount in counts:
        starts = _starts(layout)
        if not isinstance(name, str) or type(amount) is not int or amount < 0 or starts in totals[name]:
            raise ValueError("require one nonnegative count per group-layout pair")
        if starts not in capacity.terms.get(name, {}):
            return CountDecision("infeasible")
        totals[name][starts] = amount

    pinned = {}
    pins_by_group = defaultdict(lambda: defaultdict(int))
    for member, layout in pins:
        starts = _starts(layout)
        if not isinstance(member, str):
            raise ValueError("physical molecule ID must be a string")
        if member in pinned:
            if pinned[member] != starts:
                return CountDecision("infeasible")
            continue
        group = None
        for name, members in capacity.owners.items():
            index = bisect_left(members, member)
            if index < len(members) and members[index] == member:
                group = name
                break
        if starts not in capacity.terms.get(group, {}):
            return CountDecision("infeasible")
        pinned[member] = starts
        pins_by_group[group][starts] += 1

    conditions = set()
    for name in totals.keys() | pins_by_group.keys():
        exact = totals[name]
        occupied = pins_by_group[name]
        if any(starts in exact and count > exact[starts] for starts, count in occupied.items()):
            return CountDecision("infeasible")
        assigned = exact | {starts: count for starts, count in occupied.items() if starts not in exact}
        remaining = len(capacity.owners[name]) - sum(assigned.values())
        options = capacity.terms[name]
        flexible = tuple(sorted({term for starts, term in options.items() if starts not in exact}))
        if remaining < 0 or (remaining and not flexible):
            return CountDecision("infeasible")
        conditions.update((options[starts],) for starts, count in assigned.items() if count)
        # Any compatible layout without an exact count can absorb the remaining members.
        if remaining:
            conditions.add(flexible)
    if paths is not None:
        paths = tuple(paths)
        index = {site: column for column, site in enumerate(capacity.fit.sites)}
        feasible = capacity.fit.accepts_minimum(paths) and all(
            any(all(path[index[site]] == base for site, base in term) for path in paths for term in choice)
            for choice in conditions
        )
        return CountDecision("feasible" if feasible else "infeasible")
    if not conditions:
        return CountDecision("feasible")
    constraints = (*capacity.constraints, *(Constraint(choice, ()) for choice in sorted(conditions)))
    fit, status = solve_boundary(capacity.shape, constraints, maximum_paths=capacity.fit.minimum_paths,
                                 budget=budget, hard_path_limit=True)
    if fit is None:
        return CountDecision("infeasible" if status == "local_universe_conflict" else status)
    return CountDecision("feasible", fit.transitions_checked)
