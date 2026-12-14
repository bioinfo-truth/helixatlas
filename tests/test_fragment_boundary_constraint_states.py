from itertools import combinations, product
from random import Random
import unittest

from scripts.dynamic_local_deconvolution import Shape
from scripts.factorized_local_deconvolution import Constraint
from scripts.fragment_boundary_solver import solve_boundary


class BoundaryConstraintStateTests(unittest.TestCase):
    def test_compact_states_preserve_complete_path_language_with_alternative_placements(self):
        rng = Random(58711)
        sites = (-2, 0, 3, 7)
        shape = Shape(tuple((site, ("A", "G")) for site in sites), ())
        candidates = tuple("".join(row) for row in product("AG", repeat=len(sites)))
        for i in range(24):
            conditions = []
            for j in range(6):
                terms = tuple(tuple((site, rng.choice("AG")) for site in sites if rng.random() < 0.55)
                              for _ in range(1 + j % 3))
                conditions.append(Constraint(terms, (f"fragment_{j}",)))
            with self.subTest(case=i):
                before, status = solve_boundary(shape, conditions)
                after, compressed = solve_boundary(shape, conditions, state_mode="constraints")
                self.assertEqual(compressed, status)
                self.assertIsNotNone(before)
                self.assertEqual(after.minimum_paths, before.minimum_paths)
                self.assertEqual(after.ordered_histories, before.ordered_histories)
                for mixture in combinations(candidates, before.minimum_paths):
                    self.assertEqual(after.accepts_minimum(mixture), before.accepts_minimum(mixture))
                for site in sites:
                    self.assertEqual(after.allele_profiles(site), before.allele_profiles(site))

    def test_long_linked_fragments_fit_at_same_budget_without_retaining_columns(self):
        sites = tuple(range(50))
        shape = Shape(tuple((site, ("A", "G")) for site in sites), ())
        constraints = tuple(Constraint((tuple((site, base) for site in sites),), (base,)) for base in "AG")
        self.assertEqual(solve_boundary(shape, constraints, budget=2000), (None, "resource_unresolved"))
        result, status = solve_boundary(shape, constraints, budget=2000, state_mode="constraints")
        self.assertEqual(status, "bounded_complete")
        self.assertEqual(result.minimum_paths, 2)
        self.assertEqual(result.ordered_histories, 2)
        self.assertTrue(result.accepts_minimum(("A" * len(sites), "G" * len(sites))))
        self.assertLess(result.transitions_checked, 500)

    def test_budget_and_known_conflict_are_distinct(self):
        shape = Shape(((0, ("A", "G")),), ())
        self.assertEqual(solve_boundary(shape, (), budget=1, state_mode="constraints"),
                         (None, "resource_unresolved"))
        conditions = (Constraint((((0, "A"),),), ("first",)), Constraint((((0, "G"),),), ("second",)))
        self.assertEqual(solve_boundary(shape, conditions, maximum_paths=1, hard_path_limit=True,
                                        state_mode="constraints"), (None, "local_universe_conflict"))
        self.assertEqual(solve_boundary(shape, (Constraint((), ("empty",)),), state_mode="constraints"),
                         (None, "local_universe_conflict"))
