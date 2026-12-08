"""Development-only integration checks; fresh blind libraries are never inputs."""
from dataclasses import replace
import random
import unittest
from unittest.mock import patch

from scripts.fragment_registered_family import RegisteredStarts, RegisteredFamily, FamilyUnsupported
from scripts.fragment_shared_extension import PairedStarts
from scripts.fragment_context_end_to_end_synthetic import cases, SEEDS
from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_shared_extension_validation import sparse_window
from scripts.fragment_growth_engine import Anchor, Layout


def science(window):
    keys = ("status", "minimum_paths", "branch_sites_independent_starts", "conditional_quality_paths",
            "conditional_quality_status", "symbolic_covers", "explanations", "allele_support", "supported", "candidates")
    return {k: window[k] for k in keys}


class RegisteredFamilyTests(unittest.TestCase):
    def test_registered_domain_exact_random_intersections(self):
        rng = random.Random(72901)
        for _ in range(300):
            width = rng.randrange(4, 28)
            original = PairedStarts(-8, rng.randrange(1 << width), rng.randrange(1 << width), rng.randrange(1 << width))
            ports = {(m, i-8) for m in (0, 1) for i in range(width) if rng.random() < .2}
            domain = RegisteredStarts(original, ports)
            left, right = rng.randrange(1 << width), rng.randrange(1 << width)
            expected = {s for s in original.starts(left, right, lambda: None) if any((m, p) in ports for m, p in enumerate(s))}
            self.assertEqual(set(domain.starts(left, right, lambda: None)), expected)
            full = {s for s in original.starts(original.left, original.right, lambda: None) if any((m, p) in ports for m, p in enumerate(s))}
            for count in (0, 1, 5):
                self.assertEqual(domain.exceeds(count, lambda: None), len(full) > count)

    def test_sparse_pe150_starts_depth_and_molecule_identity_match_default(self):
        _, seed, observations, *_ = next(c for c in cases(SEEDS[0]) if c[0] == "sparse")
        source, _ = sequence_fixture(SEEDS[0])
        for count in (4, 16, 48):
            positions = [16, 32, 48, 64] + [p for p in range(4, 68, 4) if p % 16] + [p for p in range(1, 68) if p % 4]
            major = [paired(source, f"major_{start}", (start, start+70)) for start in positions[:count]]
            rows = (*major, *observations[4:])
            old, _ = sparse_window(seed, rows, CONFIG)
            new, _ = sparse_window(seed, rows, replace(CONFIG, factor_registered_proofs=True))
            self.assertEqual(science(old), science(new))
            language = new["fragment_evidence"]["registered_proof_language"]
            self.assertEqual(language["status"], "bounded_complete_factored_language")
            self.assertFalse(language["representatives_are_unique_proofs"])
            self.assertEqual({r["pair_id"] for r in language["raw_observations"]}, {seed.pair_id, *(r.pair_id for r in rows)})
            self.assertLessEqual(new["fragment_evidence"]["work"]["paired_proof_operations"], CONFIG.budget)

    def test_rootless_cycles_cannot_support_a_new_layout(self):
        # No root contact: the potential least fixed point is empty.
        original = PairedStarts(0, 1, 1, 1)
        family = RegisteredFamily.__new__(RegisteredFamily)
        family.registered = {"p": {(0, 0)}}
        family.reverse = {"p": False}
        family.config = replace(CONFIG, maximum_hops=2)
        family.allows = lambda *args: True
        owner = Layout("p", (0, 0))
        calls = 0
        def spend():
            nonlocal calls
            calls += 1
        # anchor_options can only return indexed parents; an unrooted cycle
        # therefore has no initial parent and cannot enter the closure.
        indexed = []
        family.proposal = {"paired_proofs": []}
        family.scope = None
        family.seed = paired(sequence_fixture(SEEDS[0])[0], "seed", (0, 70))
        family.observations = {"p": family.seed}
        family.post_records = []
        family.junctions = []
        growth = family.recognize({"p": original}, {"p": ("p",)}, {"p": ("AAA", "AAA")}, {"p": ()},
            {"AAA": 1}, indexed.append, lambda *_: (), spend, lambda: calls, 70, (family.seed,))
        self.assertEqual(growth.proofs, {})
        self.assertEqual(indexed, [])
        self.assertEqual(growth.status, "bounded_complete")

    def test_alternative_root_witness_survives_a_contested_ancestor(self):
        family = RegisteredFamily.__new__(RegisteredFamily)
        family.config = replace(CONFIG, maximum_hops=4)
        family.allows = lambda *args: True
        first, second, child = (Layout(name, (i, i+70)) for name, i in (("a", 0), ("b", 1), ("child", 2)))
        root = Anchor(None, 0, 0, (0, 150))
        left = Anchor(first, 0, 2, (2, 150))
        alternative = Anchor(second, 0, 2, (2, 150))
        graph = {first: ((root,), (root,)), second: ((root,), (root,)),
                 child: ((left, alternative), (left, alternative))}
        raw = family._recover(graph, set(graph), lambda: None)
        clean = family._recover(graph, {second, child}, lambda: None)
        self.assertIn(first, raw[child].layout_choices)
        self.assertNotIn(first, clean[child].layout_choices)
        self.assertIn(second, clean[child].layout_choices)
        self.assertIn(child, clean)
        self.assertEqual(len(graph[child][0]), 2)

    def test_shared_physical_copies_require_identical_single_scope(self):
        source, _ = sequence_fixture(SEEDS[0])
        for case in ("independent_options", "partial_crossing", "different_quality", "partial_scope"):
            family = RegisteredFamily.__new__(RegisteredFamily)
            family.registered = {name: {(0, 0), (1, 70)} for name in ("p", "q")}
            family.reverse = {"p": False, "q": False}
            family.config = replace(CONFIG, maximum_hops=3)
            family.allows = lambda *args: True
            family._crossing = lambda name, *args: case == "partial_crossing" and name == "q"
            family.observations = {n: paired(source, n, (0, 70)) for n in ("p", "q")}
            if case == "different_quality":
                family.observations["q"] = replace(family.observations["q"], q1="!" * 150)
            family.proposal = {"paired_proofs": []}
            if case == "independent_options":
                family.proposal["paired_proofs"] = [
                    {"ids": ["p", "q"], "starts": starts, "reversed": False}
                    for starts in ((0, 70), (1, 71))]
            family.scope = None if case != "partial_scope" else {
                "initial": {}, "proposed": {"p": [((0, 70), False)]}}
            anchor = Anchor(None, 0, 0, (0, 150))
            domain = PairedStarts(0, 1, 1 << 70, 1 << 70)
            with self.assertRaises(FamilyUnsupported, msg=case):
                family.recognize({"p": domain}, {"p": ("p", "q")}, {"p": ("AAA", "AAA")}, {"p": ()},
                    {"AAA": 1 | (1 << 70)}, lambda _: None, lambda *_: (anchor,), lambda: None,
                    lambda: 0, 70, ())

    def test_multiple_potential_placements_never_choose_one(self):
        class Domain:
            def starts(self, *args):
                yield (0, 0)
                yield (1, 1)
        family = RegisteredFamily.__new__(RegisteredFamily)
        family.registered = {"p": {(0, 0), (0, 1)}}
        family.reverse = {"p": False}
        family.config = replace(CONFIG, maximum_hops=2)
        family.allows = lambda *args: True
        anchor = Anchor(None, 0, 0, (0, 150))
        with self.assertRaises(FamilyUnsupported):
            family.recognize({"p": Domain()}, {"p": ("p",)}, {"p": ("AAA", "AAA")}, {"p": ()},
                {"AAA": 3}, lambda _: None, lambda *_: (anchor,), lambda: None, lambda: 0, 70, ())
        self.assertEqual(family.audit["status"], "unsupported_multi_placement_or_frame")


if __name__ == "__main__":
    unittest.main()
