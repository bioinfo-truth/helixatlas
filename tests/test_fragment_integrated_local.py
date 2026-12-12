from dataclasses import replace
import unittest

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.fragment_context_end_to_end_synthetic import cases, PHASES, SEEDS
from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_integrated_local import integrated_window
from scripts.fragment_trunk_links import trunk_patches


def run_window(seed, reads, config=CONFIG):
    by_id = {r.pair_id: r for r in (seed, *reads)}
    first, patch, _ = trunk_patches({seed.pair_id: (seed.r1, seed.r2)}, by_id.values())
    return integrated_window(seed, first[seed.pair_id], patch[seed.pair_id], by_id, config)


def accepts(case, phase):
    paths = [dict(zip(case["sites"], path, strict=True)) for path in phase]
    return case["minimum_paths"] == len(paths) and all(
        any(all(path[site] == base for site, base in term) for term in constraint["alternatives"] for path in paths)
        for constraint in case["constraints"])


class IntegratedLocalTests(unittest.TestCase):
    def test_phase_family_and_sparse_independent_starts(self):
        for n in SEEDS:
            for label, seed, raw, minimum, phases in cases(n):
                if label not in ("sparse", "unknown_phase", "witnessed_phase"):
                    continue
                with self.subTest(seed=n, case=label):
                    reads = raw if label != "sparse" else (*(
                        replace(row, pair_id=f"{row.pair_id}_{copy}") for row in raw[:4] for copy in range(32)), *raw[4:])
                    result = run_window(seed, reads)
                    self.assertEqual(result["status"], "bounded_complete")
                    self.assertEqual(result["minimum_paths"], minimum)
                    self.assertEqual(set(result["fragment_evidence"]["placements"]), {r.pair_id for r in reads})
                    if phases:
                        self.assertEqual(tuple(p for p in PHASES if any(accepts(c, p) for c in result["explanations"])), phases)
                    else:
                        self.assertIn(50, result["branch_sites_independent_starts"])
                        site, = [row for row in result["allele_support"] if row["site"] == 50]
                        self.assertIn([(12, 82), (20, 90)], site["high_quality_paired_starts"].values())

    def test_repeat_has_two_placements_and_one_physical_owner(self):
        template, _ = sequence_fixture(SEEDS[1])
        repeat = template[:40] * 12
        seed = paired(repeat, "seed", (0, 80))
        row = paired(repeat, "neighbor", (40, 120))
        config = replace(CONFIG, minimum_start=0, maximum_start=120, allowed_inserts=(230,))
        result = run_window(seed, (row, row), config)
        self.assertEqual(result["fragment_evidence"]["placements"], {"neighbor": [((0, 80), False), ((40, 120), False)]})
        self.assertEqual(result["status"], "bounded_complete")
        self.assertEqual(result["minimum_paths"], 1)

    def test_short_decoy_stays_provisional(self):
        template, other = sequence_fixture(SEEDS[0])
        seed = paired(template, "seed", (0, 80))
        near = paired(template, "near", (30, 100))
        decoy = PairObservation("decoy", template[:25] + other[:125],
                                reverse_complement(template[160:185] + other[90:215]), "D"*150, "D"*150)
        result = run_window(seed, [decoy, near])
        self.assertIn("decoy", {n for g in result["candidates"] for n in g["ids"]})
        self.assertEqual(result["fragment_evidence"]["placements"], {"near": [((30, 100), False)]})
