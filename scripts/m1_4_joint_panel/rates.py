"""Enumerate the frozen deterministic library design with exact arithmetic."""

from fractions import Fraction
from itertools import product
from math import gcd, lcm
from functools import reduce

from .protocol import CONTRACT


def rates(rows, columns, interaction):
    return tuple(Fraction(a) * Fraction(b) * Fraction(c)
                 for (a, b), c in zip(product(rows, columns), interaction, strict=True))


def odds(values):
    a, b, c, d = map(Fraction, values)
    return a * d / (b * c)


def normalise(values):
    return tuple(value / sum(values) for value in values)


def integer_counts(values):
    scale = lcm(*(value.denominator for value in values))
    counts = [int(value * scale) for value in values]
    divisor = reduce(gcd, counts)
    return [count // divisor for count in counts]


def inventory():
    rows = []
    for context, interactions in CONTRACT["contexts"].items():
        for a, b, c, d in product(CONTRACT["factor_grid"], repeat=4):
            for interaction in interactions:
                values = rates((a, b), (c, d), CONTRACT["interactions"][interaction])
                rows.append(dict(context=context, row=[a, b], column=[c, d], interaction=interaction,
                                 cell_rates=list(map(str, values))))
    return rows


def control_counts():
    return {key: integer_counts(tuple(map(Fraction, values)))
            for key, values in CONTRACT["interactions"].items()}
