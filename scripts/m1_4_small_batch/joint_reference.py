"""Independent literal projection and exact conditional support for joint-phase scoring."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, prod


def _literal_tables(reference):
    """Independently project the literal oracle's copy slots across hard-legal candidates."""
    regions = reference["regions"]
    choices = defaultdict(set)
    for key in reference["legal"]:
        row = reference["candidates"][key]
        for fragment, slots in row["pair_slots"].items():
            for path, _, a, b in slots:
                sequence = row["possible_read_edge_coverage"][path]["sequence"]
                if not all(start <= lo and hi <= start + 150
                           for start, (lo, hi) in zip((a, b), regions, strict=True)):
                    choices[fragment].add(None)
                else:
                    cell = tuple(sequence[lo:hi] for lo, hi in regions)
                    choices[fragment].add(((a, b), cell))
    return choices


def _exact_probabilities(counts, odds):
    """Independent rational oracle for the public, small start tables."""
    a, b, c, d = counts
    weights = {
        x: Fraction(comb(a + b, x) * comb(c + d, a + c - x)) * odds**x
        for x in range(max(0, a - d), min(a + b, a + c) + 1)
    }
    return {x: weight / sum(weights.values()) for x, weight in weights.items()}


def _exact_support(tables, odds, bounds):
    observed = sum(counts[0] for counts in tables)
    nominal = prod(_exact_probabilities(counts, odds)[counts[0]] for counts in tables)
    tails = []
    for direction in (-1, 1):
        distributions = [_exact_probabilities(counts, odds * bound**direction)
                         for counts, bound in zip(tables, bounds, strict=True)]
        tails.append(sum(
            prod(weight for _, weight in combination)
            for combination in product(*(dist.items() for dist in distributions))
            if direction * (sum(x for x, _ in combination) - observed) >= 0
        ))
    return nominal, *tails, min(1, 2 * min(tails))
