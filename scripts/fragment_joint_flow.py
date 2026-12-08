"""Bounded genome/copy alternatives under explicit, calibrated ideal flow."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations, product

from pilot import reverse_complement
from scripts.fragment_inference_engine import infer_local


@dataclass(frozen=True)
class Block:
    seed_id: str
    options: tuple[str, ...]
    flow: tuple[int, ...]
    # Each anchor labels all local path alternatives compatible with that raw arm.
    arms: dict[str, tuple[str, ...]]
    owners: tuple[str, ...]
    capacity: int


@dataclass(frozen=True, order=True)
class Genome:
    copies: tuple[tuple[int, ...], ...]
    weight: int


@dataclass(frozen=True)
class JointFit:
    status: str
    minimum_genomes: int | None = None
    equivalent: tuple[tuple[Genome, ...], ...] = ()
    unresolved_molecules: tuple[str, ...] = ()


def measure_block(seed, rows, capacity, inference=None, owner_groups=None):
    """Count exact placed full-span observations on a calibrated local panel."""
    rows = tuple(rows)
    inferred = inference if inference is not None else infer_local(seed, rows)
    if inferred.status != "bounded_complete" or len(inferred.explanations) != 1:
        return None, inferred.status if inferred.status != "bounded_complete" else "local_placement_unresolved"
    sites = inferred.explanations[0].fit.sites
    counts = Counter()
    anchors = defaultdict(set)
    observations = {row.pair_id: row for row in inferred.growth.observations}
    measured = []
    if not sites:
        return None, "no_variant_flow"
    if not isinstance(capacity, int) or capacity < 1:
        raise ValueError("positive copy capacity required")
    for layout in inferred.explanations[0].scenario.layouts:
        molecule = inferred.growth.molecules[layout.molecule]
        placement = next(p for p in molecule.local if p.starts == layout.starts)
        bases = dict(placement.observations)
        if not all(site in bases for site in sites):
            # A partial read cannot calibrate complete state flow.
            return None, "incomplete_flow"
        path = "".join(bases[site] for site in sites)
        names = owner_groups[layout.molecule] if owner_groups is not None else (layout.molecule,)
        counts[path] += len(names)
        measured.extend(names)
        row = observations[layout.molecule]
        anchors[row.r1].add(path)
        anchors[reverse_complement(row.r2)].add(path)
    if set(measured) != {row.pair_id for row in rows if row.pair_id != seed.pair_id}:
        # Each calibrated panel is supplied as an exact count, without missing molecules.
        return None, "incomplete_flow"
    options = tuple(sorted(counts))
    return Block(seed.pair_id, options, tuple(counts[state] for state in options),
                 {raw: tuple(sorted(paths)) for raw, paths in anchors.items()},
                 tuple(sorted(measured)), capacity), "bounded_complete"


def bridge_options(pair, blocks):
    left, right = pair.r1, reverse_complement(pair.r2)
    related = set()
    for a, b in product(range(len(blocks)), repeat=2):
        if a >= b:
            continue
        for l, r in product(blocks[a].arms.get(left, ()), blocks[b].arms.get(right, ())):
            related.add(((a, blocks[a].options.index(l)), (b, blocks[b].options.index(r))))
    return tuple(sorted(related))


def solve_joint(blocks, marker_flow, links=(), budget=100_000):
    """Enumerate equivalent finite mixtures and report their smallest genome count.

    The caller supplies calibrated unit flows and supported copy capacities.
    Blocks must be distinct, in mutually known direction/order. A link joins
    physical molecules on the same candidate genome and adds no sequence bridge.
    """
    if not blocks or not isinstance(marker_flow, int) or marker_flow < 1 or budget < 1:
        raise ValueError("nonempty blocks and positive integer marker flow required")
    all_owners = [name for block in blocks for name in block.owners]
    owners = set(all_owners)
    if len(all_owners) != len(owners) or len(blocks) != len({b.seed_id for b in blocks}):
        return JointFit("shared_flow_ownership_unresolved")
    unique_links = {}
    for row in links:
        if row.pair_id in owners or unique_links.setdefault(row.pair_id, row) != row:
            return JointFit("shared_flow_ownership_unresolved")
    ordered_links = sorted(unique_links.items())
    link_options = [bridge_options(pair, blocks) for _, pair in ordered_links]
    unresolved = tuple(name for (name, _), options in zip(ordered_links, link_options, strict=True) if not options)
    factors = tuple(options for options in link_options if options)
    generated = []
    visited = 0

    def spend():
        nonlocal visited
        visited += 1
        if visited > budget:
            raise OverflowError

    try:
        region_options = []
        for block in blocks:
            options = []
            for counts in product(range(block.capacity + 1), repeat=len(block.options)):
                spend()
                if 1 <= sum(counts) <= block.capacity and all(c <= f for c, f in zip(counts, block.flow)):
                    options.append(counts)
            region_options.append(options)
        for genome in product(*region_options):
            spend()
            for weight in range(1, marker_flow + 1):
                spend()
                if all(weight * copy <= total for block, copies in zip(blocks, genome)
                       for copy, total in zip(copies, block.flow)):
                    generated.append(Genome(genome, weight))
        feasible = set()
        for count in range(1, marker_flow + 1):
            for mixture in combinations(generated, count):
                spend()
                if len({g.copies for g in mixture}) != count or sum(g.weight for g in mixture) != marker_flow:
                    continue
                if any(sum(g.weight * g.copies[i][j] for g in mixture) != target
                       for i, block in enumerate(blocks) for j, target in enumerate(block.flow)):
                    continue
                if all(any(all(genome.copies[block][allele] for block, allele in term)
                           for genome in mixture for term in factor) for factor in factors):
                    feasible.add(tuple(sorted(mixture)))
    except OverflowError:
        return JointFit("resource_unresolved")
    if not feasible:
        return JointFit("local_universe_conflict", unresolved_molecules=unresolved)
    alternatives = tuple(sorted(feasible, key=lambda mixture: (len(mixture), mixture)))
    return JointFit("bounded_complete", len(alternatives[0]), alternatives, unresolved)
