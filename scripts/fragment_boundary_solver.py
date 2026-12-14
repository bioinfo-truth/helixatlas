"""Exact path-cover decisions along the active sites of a local track."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product


@dataclass(frozen=True)
class HistoryLayer:
    site: int
    # An arc stores the pre-boundary state, the added column of a mixture,
    # and the remaining state. Parallel prefixes share states, not evidence.
    arcs: dict[tuple[tuple, tuple[str, ...]], tuple]


@dataclass(frozen=True)
class BoundaryFit:
    sites: tuple[int, ...]
    minimum_paths: int
    layers: tuple[HistoryLayer, ...]
    peak_states: int
    peak_live_sites: int
    transitions_checked: int

    def accepts_minimum(self, mixture):
        paths = tuple(sorted(set(mixture)))
        if len(paths) != self.minimum_paths or any(len(path) != len(self.layers) for path in paths):
            return False
        state = ()
        for index, layer in enumerate(self.layers):
            column = tuple(path[index] for path in paths)
            key = state, column
            if key not in layer.arcs:
                return False
            state = layer.arcs[key]
        return True

    def allele_profiles(self, site):
        """Project complete minimum local explanations to path counts at one site."""
        layer = next((row for row in self.layers if row.site == site), None)
        if layer is None:
            return ()
        return tuple(sorted({tuple(sorted(Counter(column).items())) for _, column in layer.arcs}))

    @property
    def ordered_histories(self):
        histories = {(): 1}
        for layer in self.layers:
            next_counts = defaultdict(int)
            for (earlier, _), later in layer.arcs.items():
                next_counts[later] += histories[earlier]
            histories = next_counts
        return sum(histories.values())


class BoundaryBudget(Exception):
    pass


def _complete(sites, number, layers, states, peak_states, peak_live_sites, visited):
    # Every retained arc must still reach a valid final state.
    valid = states
    trimmed = []
    for layer in reversed(layers):
        arcs = {key: after for key, after in layer.arcs.items() if after in valid}
        trimmed.append(HistoryLayer(layer.site, arcs))
        valid = {before for before, _ in arcs}
    return BoundaryFit(sites, number, tuple(reversed(trimmed)), peak_states, peak_live_sites, visited)


def solve_boundary(shape, constraints, maximum_paths=4, budget=200_000, *, hard_path_limit=False,
                   state_mode="columns"):
    if maximum_paths < 1 or budget < 1:
        raise ValueError("invalid boundary limits")
    if state_mode == "constraints":
        return _solve_constraint_states(shape, constraints, maximum_paths, budget, hard_path_limit)
    if state_mode != "columns":
        raise ValueError("unknown boundary state mode")
    sites = tuple(site for site, _ in shape.sites)
    domains = dict(shape.sites)
    required_at = defaultdict(list)
    last_use = {site: site for site in sites}
    for constraint in constraints:
        if not constraint.alternatives:
            return None, "local_universe_conflict"
        if constraint.sites:
            closing = max(constraint.sites)
            required_at[closing].append(constraint.alternatives)
            for site in constraint.sites:
                last_use[site] = max(last_use[site], closing)

    schedule = []
    active = ()
    for site in sites:
        combined = active + (site,)
        columns = {s: i for i, s in enumerate(combined)}
        staying = tuple(s for s in combined if last_use[s] > site)
        checks = tuple(
            tuple(tuple((columns[s], base) for s, base in term) for term in formula)
            for formula in required_at[site]
        )
        schedule.append((site, tuple(columns[s] for s in staying), checks))
        active = staying

    visited = 0
    try:
        for number in range(1, maximum_paths + 1):
            states = {()}
            peak_states, peak_live_sites = 1, 0
            layers = []
            for site, stay, checks in schedule:
                arcs, next_states = {}, set()
                for earlier in sorted(states):
                    for column in product(domains[site], repeat=number):
                        if visited == budget:
                            raise BoundaryBudget
                        visited += 1
                        material = earlier + (column,)
                        if not all(any(
                            all(material[i][path] == base for i, base in term)
                            for term in formula for path in range(number)
                        ) for formula in checks):
                            continue
                        later = tuple(material[i] for i in stay)
                        arcs[earlier, column] = later
                        next_states.add(later)
                layers.append(HistoryLayer(site, arcs))
                peak_states = max(peak_states, len(next_states))
                peak_live_sites = max(peak_live_sites, len(stay))
                states = next_states
                if not states:
                    break
            if states:
                return _complete(sites, number, layers, states, peak_states, peak_live_sites, visited), "bounded_complete"
    except BoundaryBudget:
        return None, "resource_unresolved"
    return None, "local_universe_conflict" if hard_path_limit else "resource_unresolved"


def _constraint_schedule(sites, formulas):
    seen_at = defaultdict(list)
    closing = {}
    last_use = {site: site for site in sites}
    for index, alternatives in enumerate(formulas):
        positions = {site for term in alternatives for site in term}
        closing[index] = max(positions)
        for site in positions:
            seen_at[site].append(index)
            last_use[site] = max(last_use[site], closing[index])

    schedule = []
    active = ()
    live_sites = ()
    for site in sites:
        combined = tuple(sorted(set(active).union(seen_at[site])))
        previous = {index: slot for slot, index in enumerate(active)}
        prior = tuple(previous.get(index) for index in combined)
        stay = tuple(slot for slot, index in enumerate(combined) if closing[index] > site)
        live_sites = tuple(pos for pos in (*live_sites, site) if last_use[pos] > site)
        schedule.append((site, combined, prior, stay, len(live_sites)))
        active = tuple(combined[slot] for slot in stay)
    return schedule


def _solve_constraint_states(shape, constraints, maximum_paths, budget, hard_path_limit):
    """Merge histories with the same surviving path/placement choices.

    Each active constraint tracks a bit for each (alternative placement,
    path). A base can only remove bits. At its final site the constraint is
    satisfied exactly when at least one bit remains. Keeping the labelled
    history arcs preserves every compatible path mixture after merging.
    """
    sites = tuple(site for site, _ in shape.sites)
    domains = dict(shape.sites)
    formulas = []
    for constraint in constraints:
        if not constraint.alternatives:
            return None, "local_universe_conflict"
        if all(constraint.alternatives):
            formulas.append(tuple(dict(term) for term in constraint.alternatives))
    schedule = _constraint_schedule(sites, formulas)

    visited = 0
    for number in range(1, maximum_paths + 1):
        states = {()}
        peak_states, peak_live_sites = 1, 0
        layers = []
        full = tuple((1 << (number * len(formula))) - 1 for formula in formulas)
        for site, combined, prior, stay, live_count in schedule:
            if len(domains[site]) ** number > budget - visited:
                return None, "resource_unresolved"
            columns = []
            for column in product(domains[site], repeat=number):
                keep = tuple(sum(1 << (alternative * number + path)
                                 for alternative, term in enumerate(formulas[index])
                                 for path, base in enumerate(column) if term.get(site, base) == base)
                             for index in combined)
                columns.append((column, keep))

            arcs, next_states = {}, set()
            for before in sorted(states):
                remaining = tuple(full[index] if position is None else before[position]
                                  for index, position in zip(combined, prior, strict=True))
                for column, keep in columns:
                    if visited == budget:
                        return None, "resource_unresolved"
                    visited += 1
                    surviving = tuple(a & b for a, b in zip(remaining, keep, strict=True))
                    if not all(surviving):
                        continue
                    after = tuple(surviving[slot] for slot in stay)
                    arcs[before, column] = after
                    next_states.add(after)

            layers.append(HistoryLayer(site, arcs))
            peak_states = max(peak_states, len(next_states))
            peak_live_sites = max(peak_live_sites, live_count)
            states = next_states
            if not states:
                break
        if states:
            return _complete(sites, number, layers, states, peak_states, peak_live_sites, visited), "bounded_complete"
    return None, "local_universe_conflict" if hard_path_limit else "resource_unresolved"
