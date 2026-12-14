"""Exact symbolic minimum path covers for fixed paired observation footprints."""

from collections import defaultdict
from dataclasses import dataclass

from scripts.fragment_boundary_solver import solve_boundary


class WorkLimit(Exception):
    pass


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


@dataclass(frozen=True)
class ConflictFit:
    sites: tuple[int, ...]
    domains: tuple[tuple[str, ...], ...]
    minimum_paths: int
    required_footprints: tuple[tuple[tuple[int, str], ...], ...]
    witness_paths: tuple[str, ...]
    clique_lower_bound: int
    transitions_checked: int

    def accepts_minimum(self, mixture):
        paths = tuple(set(mixture))
        if len(paths) != self.minimum_paths or any(len(path) != len(self.sites) for path in paths):
            return False
        if any(base not in allowed for path in paths for base, allowed in zip(path, self.domains, strict=True)):
            return False
        return all(any(all(path[column] == base for column, base in footprint) for path in paths)
                   for footprint in self.required_footprints)


class ConflictGraph:
    def __init__(self, shape, constraints, budget):
        self.sites = tuple(pos for pos, _ in shape.sites)
        self.domains = tuple(bases for _, bases in shape.sites)
        index = {site: i for i, site in enumerate(self.sites)}
        self.terms = tuple(sorted({tuple((index[site], base) for site, base in row.alternatives[0])
                                   for row in constraints if row.alternatives != ((),)}))
        self.visited, self.budget = 0, budget
        self.adjacent = [0] * len(self.terms)
        covering = defaultdict(lambda: defaultdict(int))
        for vertex, term in enumerate(self.terms):
            for site, base in term:
                self.spend()
                covering[site][base] |= 1 << vertex
        for vertex, term in enumerate(self.terms):
            for site, base in term:
                self.spend()
                for other, owners in covering[site].items():
                    if other != base:
                        self.adjacent[vertex] |= owners
        self.full = (1 << len(self.terms)) - 1
        self.order = tuple(sorted(range(len(self.terms)), key=lambda v: (-self.adjacent[v].bit_count(), v)))

    def spend(self):
        if self.visited == self.budget:
            raise WorkLimit
        self.visited += 1

    def clique(self):
        best = ()
        for first in self.order:
            if 1 + self.adjacent[first].bit_count() <= len(best):
                continue
            clique, allowed = [first], self.adjacent[first]
            for vertex in self.order:
                self.spend()
                if allowed & (1 << vertex):
                    clique.append(vertex)
                    allowed &= self.adjacent[vertex]
                    if not allowed:
                        break
            if len(clique) > len(best):
                best = tuple(clique)
        return best

    def choose(self, uncolored, colors):
        def priority(vertex):
            self.spend()
            seen = sum(bool(self.adjacent[vertex] & used) for used in colors)
            return seen, self.adjacent[vertex].bit_count(), -vertex

        return max(vertices(uncolored), key=priority)

    def greedy(self, clique):
        colors = [1 << vertex for vertex in clique]
        uncolored = self.full ^ sum(colors)
        while uncolored:
            vertex = self.choose(uncolored, colors)
            bit = 1 << vertex
            # Existing colors are interchangeable only until their first use.
            for index, members in enumerate(colors):
                self.spend()
                if not self.adjacent[vertex] & members:
                    colors[index] |= bit
                    break
            else:
                colors.append(bit)
            uncolored ^= bit
        return tuple(colors)

    def color(self, limit, clique):
        def recurse(remaining, colors):
            if not remaining:
                return colors
            vertex = self.choose(remaining, colors)
            bit = 1 << vertex
            for index in range(min(limit, len(colors) + 1)):
                self.spend()
                if index == len(colors):
                    next_colors = (*colors, bit)
                elif not self.adjacent[vertex] & colors[index]:
                    next_colors = (*colors[:index], colors[index] | bit, *colors[index + 1:])
                else:
                    continue
                solved = recurse(remaining ^ bit, next_colors)
                if solved is not None:
                    return solved
            return None

        fixed = tuple(1 << vertex for vertex in clique)
        return recurse(self.full ^ sum(fixed), fixed)

    def fit(self, clique):
        upper = self.greedy(clique)
        colors = upper
        for limit in range(len(clique), len(upper)):
            colors = self.color(limit, clique)
            if colors is not None:
                break
        else:
            colors = upper
        witness = []
        for members in colors or (0,):
            assembled = dict(atom for vertex in vertices(members) for atom in self.terms[vertex])
            witness.append("".join(assembled.get(i, bases[0]) for i, bases in enumerate(self.domains)))
        paths = tuple(sorted(witness))
        return ConflictFit(self.sites, self.domains, len(paths), self.terms, paths, len(clique), self.visited)


def is_fixed(constraints):
    return all(len(row.alternatives) == 1 for row in constraints)


def solve_fixed_cover(shape, constraints, budget=200_000):
    """Return an exact membership predicate and one witness for fixed footprints."""
    if not is_fixed(constraints):
        return None, "fixed_footprints_unavailable"
    try:
        graph = ConflictGraph(shape, constraints, budget)
        return graph.fit(graph.clique()), "bounded_complete"
    except (WorkLimit, RecursionError):
        return None, "resource_unresolved"


def solve_stage3_boundary(shape, constraints, maximum_paths=4, budget=200_000, *, hard_path_limit=False,
                          state_mode="constraints"):
    """Prove beyond the labelled enumeration limit only when fixed evidence requires it."""
    if maximum_paths < 1 or budget < 1:
        raise ValueError("invalid boundary limits")
    if not hard_path_limit and len(constraints) > maximum_paths and is_fixed(constraints):
        try:
            graph = ConflictGraph(shape, constraints, budget)
            clique = graph.clique()
            if len(clique) > maximum_paths:
                return graph.fit(clique), "bounded_complete"
            # Keep the graph diagnostic and labelled search within one work envelope.
            budget -= graph.visited
            if budget < 1:
                return None, "resource_unresolved"
        except (WorkLimit, RecursionError):
            return None, "resource_unresolved"
    return solve_boundary(shape, constraints, maximum_paths=maximum_paths, budget=budget,
                          hard_path_limit=hard_path_limit, state_mode=state_mode)
