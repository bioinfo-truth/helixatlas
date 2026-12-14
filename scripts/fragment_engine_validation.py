"""Frozen exact-read controls for multi-parent growth and boundary inference."""

from __future__ import annotations

import argparse
from dataclasses import replace
from itertools import combinations, product
import json
from random import Random

from helixatlas_path.solver import PairObservation
from pilot import reverse_complement
from scripts.factorized_local_deconvolution import group_footprints, prepare, synthetic
from scripts.fragment_boundary_solver import solve_boundary
from scripts.fragment_growth_engine import GrowthConfig, Layout, grow
from scripts.fragment_inference_engine import infer_local
from scripts.two_hop_local_deconvolution import fixture, repeat_fixture

SEEDS = (10001, 10002, 10003, 10004, 10005, 10006, 10007, 10008)


def exact_minima(domains, constraints):
    candidates = tuple("".join(path) for path in product(*(alleles for _, alleles in domains)))
    maps = {path: dict(zip((site for site, _ in domains), path)) for path in candidates}
    for size in range(1, len(candidates) + 1):
        feasible = set()
        for mixture in combinations(candidates, size):
            if all(any(
                all(maps[path][site] == allele for site, allele in layout)
                for path in mixture for layout in factor.alternatives
            ) for factor in constraints):
                feasible.add(mixture)
        if feasible:
            return feasible
    return set()


def proof_audit(result, seed, config):
    """Audit the coordinates, rooted provenance, and complete options of each reported proof."""
    pairs = {row.pair_id: (row.r1, reverse_complement(row.r2)) for row in result.observations}
    for layout, alternatives in result.proofs.items():
        for option in alternatives:
            ids = [placement.molecule for placement in option.layout_choices]
            assert len(ids) == len(set(ids)) and layout in option.layout_choices
            for mate, anchor in enumerate(option.anchors):
                if anchor.parent is None:
                    parent_read, position = seed.r1, 0
                else:
                    assert anchor.parent in option.layout_choices
                    parent_read = pairs[anchor.parent.molecule][anchor.mate]
                    position = anchor.parent.starts[anchor.mate]
                raw = pairs[layout.molecule][mate]
                start = layout.starts[mate]
                begin, end = anchor.overlap
                assert (begin, end) == (max(position, start), min(position + len(parent_read), start + len(raw)))
                assert end - begin >= config.overlap
                assert all(raw[i - start] == parent_read[i - position] for i in range(begin, end))
            if option.depth == 1:
                assert all(anchor.parent is None for anchor in option.anchors)
            else:
                assert all(any(parent.depth < option.depth and parent.layout_choices == ancestry
                               for parent in result.proofs[placement])
                           for placement, ancestry in option.parents)


def compare_minima(local):
    if not local.explanations:
        return 0
    shape, _ = prepare(group_footprints(local.growth.molecules))
    expected = set().union(*(exact_minima(shape.sites, row.constraints) for row in local.explanations))
    k = min(map(len, expected))
    decisions = {tuple(sorted(pathset)) for pathset in expected if len(pathset) == k}
    actual_paths = tuple("".join(path) for path in product(*(bases for _, bases in shape.sites)))
    recovered = {tuple(sorted(pathset)) for pathset in combinations(actual_paths, k)
                 if local.accepts_minimum(pathset)}
    assert recovered == decisions and k == local.minimum_paths
    return len(decisions)


def nested_fixture(seed_number):
    source = "".join(Random(seed_number).choices("ACGT", k=470))

    def paired(name, left, right):
        return PairObservation(name, source[150 + left:190 + left],
                               reverse_complement(source[150 + right:190 + right]))

    seed = PairObservation("seed", source[150:230], reverse_complement(source[370:410]))
    return seed, tuple(paired(chr(65 + i), -24 - 21 * i, 64 + 21 * i) for i in range(4))


def raw_case(number):
    config = GrowthConfig()
    seed, anchor, marginals, child, gap = fixture(number)
    left = PairObservation("left_parent", anchor.r1, reverse_complement(seed.r1[8:48]))
    right = PairObservation("right_parent", seed.r1[20:60], anchor.r2)
    roots = (left, right)
    without = infer_local(seed, roots + marginals, config)
    with_child = infer_local(seed, (*roots, *marginals, child), config)
    replay = infer_local(seed, (child, left, *reversed(marginals), right, child), config)
    assert without.status == with_child.status == "bounded_complete"
    assert proof_layouts(with_child.growth, "B") == [(-46, 86)]
    proof = with_child.growth.proofs[Layout("B", (-46, 86))]
    assert {tuple(a.parent.molecule for a in p.anchors) for p in proof} == {("left_parent", "right_parent")}
    assert compare_minima(without) == 2 and compare_minima(with_child) == 1
    assert with_child.accepts_minimum(("AC", "GA")) and not with_child.accepts_minimum(("AA", "GC"))
    assert replay == with_child
    first = infer_local(seed, (child,), config)
    assert first.status == "no_local_evidence"
    for case in (without, with_child):
        proof_audit(case.growth, seed, config)

    no_bridge = grow(seed, (*roots, gap), config)
    assert not proof_layouts(no_bridge, "gap") and no_bridge.partial["gap"] == ((1, 86),)

    repeated_seed, a, b = repeat_fixture(number)
    repeated_config = replace(config, allowed_inserts=(118, 152, 162, 172))
    repeated = infer_local(repeated_seed, (b, a), repeated_config)
    proof_audit(repeated.growth, repeated_seed, repeated_config)
    assert proof_layouts(repeated.growth, "B") == [(-46, 76), (-36, 86)]
    assert len(repeated.explanations) == 2

    deep_seed, chain = nested_fixture(number)
    deep_config = replace(config, maximum_insert=300)
    deep = infer_local(deep_seed, reversed(chain), deep_config)
    proof_audit(deep.growth, deep_seed, deep_config)
    assert deep.status == "bounded_complete"
    assert not grow(deep_seed, (chain[0], chain[2]), deep_config).molecules["C"].local
    depths = {name: min(p.depth for layout, options in deep.growth.proofs.items() if layout.molecule == name
                       for p in options) for name in "ABCD"}
    assert tuple(depths.values()) == (1, 2, 3, 4)
    limited = infer_local(deep_seed, chain, replace(deep_config, maximum_hops=2))
    assert limited.status == "resource_unresolved" and not limited.explanations and not limited.growth.proofs
    return {"B_starts": proof_layouts(with_child.growth, "B"), "parents": [
        [a.parent.molecule for a in p.anchors] for p in proof
    ], "minimum_explanations": (2, 1), "repeat_starts": proof_layouts(repeated.growth, "B"),
        "gap_partial": no_bridge.partial["gap"], "chain_depths": depths, "cutoff": limited.status}


def proof_layouts(layouts, name):
    return sorted(layout.starts for layout in layouts.proofs if layout.molecule == name)


def boundary_cases():
    checks = {}
    for topology in ("independent", "pairs", "chain"):
        for width in (2, 3, 4):
            shape, constraints = prepare(group_footprints(synthetic(width, 24, topology)))
            fit, status = solve_boundary(shape, constraints)
            assert status == "bounded_complete"
            expected = exact_minima(shape.sites, constraints)
            paths = tuple("".join(p) for p in product(*(domain for _, domain in shape.sites)))
            assert {p for p in combinations(paths, fit.minimum_paths) if fit.accepts_minimum(p)} == expected
            checks[f"{topology}_{width}"] = len(expected)
    growth = []
    for width in (8, 20, 100):
        shape, constraints = prepare(group_footprints(synthetic(width, 2_000, "chain")))
        fit, status = solve_boundary(shape, constraints)
        assert status == "bounded_complete"
        assert fit.peak_states == 2 and fit.peak_live_sites == 1 and fit.transitions_checked == 8 * width - 2
        assert fit.accepts_minimum(("A" * width, "G" * width))
        growth.append({"sites": width, "states": fit.peak_states, "live_sites": fit.peak_live_sites,
                       "transitions": fit.transitions_checked})
    # A long-range use of the first site widens the boundary only until its other end.
    from scripts.factorized_local_deconvolution import footprint
    molecules = synthetic(20, 2_000, "chain") | {"remote": footprint({0: "A", 10: "A"})}
    shape, constraints = prepare(group_footprints(molecules))
    fit, status = solve_boundary(shape, constraints)
    assert status == "bounded_complete" and fit.peak_live_sites == 2
    assert [len({after for after in layer.arcs.values()}) for layer in fit.layers[10:-1]] == [2] * 9
    cutoff, status = solve_boundary(shape, constraints, budget=1)
    assert cutoff is None and status == "resource_unresolved"
    return {"exact_minima": checks, "long_chain": growth, "remote_live_sites": fit.peak_live_sites}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    selected = (9991,) if args.pilot else SEEDS
    print(json.dumps({"raw": {str(seed): raw_case(seed) for seed in selected},
                      "boundary": boundary_cases()}, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
